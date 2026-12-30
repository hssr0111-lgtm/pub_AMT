#pragma once
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	装置		:	AMeDAS気温データ解析
//	ファイル名	:	HourlyStatNetCDF.h
//	目的		:	時別統計 3ファイルの NetCDF 出力クラス定義
//					CThrStatHourNC  : threshold_stat_hourly.nc （カスタム実装）
//					CTempStatHourNC : temp_stat_hourly.nc       （CLogNetCDF派生）
//					CTempHistHourNC : temp_hist_hourly.nc       （カスタム実装、3D）
//	作成		:	2026/05/02	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#include <vector>
#include <string>
#include <cstring>
#include <cstdint>
#include <ctime>
#include <mutex>
#include <system_error>
#include <thread>

extern "C" {
#include <netcdf.h>
}

#include "LogStDatNetCDF.h"
#include "AMTCore.h"

//---------------------------------------------------------------------------------------------------------------------
// [機能]	CThrStatHourNC クラス — threshold_stat_hourly.nc 出力
//			エンティティ: 全域 + 設定エリア別
//			変数: ratio_c{N} (NC_FLOAT, 比率[%]), cnt_c{N} (NC_INT, ピクセル数)
// [出力レイヤ設計思想 5-B-5/8-10対応、VER.0.4.6.171]
//	* 本クラスは source of truth（完全情報保持）として hourly レベルの閾値別エリア集計を保存。
//	* 同期点（3者）:
//		① OutputThrStatHour の TXT 出力（カラム順序・名・書式）
//		② 本クラスのスキーマ（変数名 ratio_c{N}/cnt_c{N} の順序・型）
//		③ tools/cnv_thrstat_nc2tsv.py（--mode hourly/monthly）
//	* TXT/Python 出力との「同じ集計式・同じ入力→同じ数値」が利用者要件。
//	* 派生統計（比率 ratio_c{N}）追加は cnt から事後計算可能なため、新規カラム追加禁止。
//---------------------------------------------------------------------------------------------------------------------
class CThrStatHourNC : public CNetCDFWriteStatus
{
public:
	CThrStatHourNC()
		: ncid_(-1), nEntities_(0), nBits_(0), nThrCntFg_(0), nThrNumDec_(2),
		  buffered_times_(0), file_time_offset_(0), file_initialized_(false),
		  buffer_capacity_(HOURLY_BUF_MAX),
		  var_time_(-1), var_entity_id_(-1), var_entity_name_(-1), var_land_pixels_(-1)
	{}

	~CThrStatHourNC()	{	Flush();	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	状態リセット（複数cfg連続実行時の再初期化用）
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	void Reset()
	{
		Flush();
		CloseNcFile(ncid_);

		filename_.clear();
		ncid_				= -1;
		nEntities_			= 0;
		nBits_				= 0;
		nThrCntFg_			= 0;
		nThrNumDec_			= 2;
		buffered_times_		= 0;
		file_time_offset_	= 0;
		file_initialized_	= false;
		buffer_capacity_	= HOURLY_BUF_MAX;
		area_ids_.clear();
		area_names_.clear();
		land_pixels_.clear();
		thresholds_.clear();
		times_.clear();
		ratio_buf_.clear();
		cnt_buf_.clear();
		var_time_			= -1;
		var_entity_id_		= -1;
		var_entity_name_	= -1;
		var_land_pixels_	= -1;
		var_ratio_.clear();
		var_cnt_.clear();
		ResetWriteStatus();
	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	初期化（InitHourlyStatNC から呼ぶ）
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	void Init(const ConfigCore& CFG, const ConfigRun& RCFG, const DataAnal& AN, const char* filename)
	{
		Reset();
		filename_ = filename ? filename : "";
		if (filename_.empty())		{	return;	}

		nBits_      = CFG.threshold.nCntThresholds;
		nThrCntFg_  = CFG.thrOut.nThrCntFg;
		nThrNumDec_ = CFG.thrOut.nThrNumDec;
		nEntities_  = 1 + CFG.area.nAreas;

		// 全域エンティティ登録=====================================================================
		{
			area_ids_.push_back(AREA_DEF_MAX);
			land_pixels_.push_back((int32_t)AN.area.nAreaLandPx[AREA_DEF_MAX]);
			char buf[64] = {};
			std::strncpy(buf, "全域", 63);
			area_names_.insert(area_names_.end(), buf, buf + 64);
		}

		// エリアエンティティ登録===================================================================
		for (int ai = 0; ai < CFG.area.nAreas; ai++)
		{
			area_ids_.push_back(ai);
			land_pixels_.push_back((int32_t)AN.area.nAreaLandPx[ai]);
			char buf[64] = {};
			std::strncpy(buf, CFG.area.areaDefs[ai].szName, 63);
			area_names_.insert(area_names_.end(), buf, buf + 64);
		}

		// 閾値リスト [℃]==========================================================================
		thresholds_.assign(CFG.threshold.nvThresholds, CFG.threshold.nvThresholds + nBits_);

		// varid配列確保
		var_ratio_.assign(nBits_, -1);
		ratio_buf_.resize(nBits_);
		var_cnt_.assign(nBits_, -1);
		cnt_buf_.resize(nBits_);
	}
	const char* GetFileName() const
	{
		return filename_.c_str();
	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	pHourlyBuf 1行分を書き込む（OutputThrStatHour 内ループから呼ぶ）
	// [引数]	row         : pHourlyBuf の1行ポインタ（datetime + px counts）
	//			nAreas      : エリア数
	//			nAreaLandPx : AN.area.nAreaLandPx
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	void WriteStep(const uint32_t* row, int nAreas, const uint32_t* nAreaLandPx)
	{
		if (HasWriteError())	{	return;	}
		if (filename_.empty())	{	return;	}

		times_.push_back(ToUnixTime(row[0], row[1], row[2], row[3]));
		const size_t slot = buffered_times_;

		for (int c = 0; c < nBits_; c++)
		{
			ratio_buf_[c].resize((slot + 1) * nEntities_, -9999.0f);
			cnt_buf_[c].resize((slot + 1) * nEntities_, -1);
		}

		int col = 4;
		for (int c = 0; c < nBits_; c++)
		{
			float*   rdst = ratio_buf_[c].data() + slot * nEntities_;
			int32_t* cdst = cnt_buf_[c].data() + slot * nEntities_;

			const uint32_t pxAll   = row[col++];
			const uint32_t landAll = nAreaLandPx[AREA_DEF_MAX];
			rdst[0] = (landAll > 0) ? (float)pxAll / (float)landAll * 100.0f : 0.0f;
			cdst[0] = (int32_t)pxAll;

			for (int ai = 0; ai < nAreas; ai++)
			{
				const uint32_t pxAi   = row[col++];
				const uint32_t landAi = nAreaLandPx[ai];
				rdst[ai + 1] = (landAi > 0) ? (float)pxAi / (float)landAi * 100.0f : 0.0f;
				cdst[ai + 1] = (int32_t)pxAi;
			}
		}

		buffered_times_++;
		if (buffered_times_ >= buffer_capacity_)
		{
			Flush();
		}
	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	バッファをファイルへ書き出し（FlushAllTextOut から毎月呼ぶ）
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	bool Flush()
	{
		if (HasWriteError())	{	return false;	}
		if (filename_.empty() || buffered_times_ == 0)	{	return true;	}

		std::lock_guard<std::mutex>	lock(s_mtxNetCDF);
		if (!file_initialized_)
		{
			ncid_ = -1;
			if (!CheckNcResult(nc_create(filename_.c_str(), NC_NETCDF4 | NC_CLOBBER, &ncid_), "nc_create"))
			{
				ncid_ = -1;
				return false;
			}
			if (!DefineFile())
			{
				CloseNcFile(ncid_);
				return false;
			}
			file_initialized_  = true;
			file_time_offset_  = 0;
		}
		else
		{
			ncid_ = -1;
			if (!CheckNcResult(nc_open(filename_.c_str(), NC_WRITE, &ncid_), "nc_open"))
			{
				ncid_ = -1;
				return false;
			}
		}

		// time 書込================================================================================
		{
			size_t start[1] = { file_time_offset_ };
			size_t count[1] = { buffered_times_ };
			if (!CheckNcResult(nc_put_vara_longlong(ncid_, var_time_, start, count, (const long long*)times_.data()), "nc_put_vara_longlong(time)"))
			{
				CloseNcFile(ncid_);
				return false;
			}
		}

		// ratio 変数書込===========================================================================
		for (int c = 0; c < nBits_; c++)
		{
			size_t start[2] = { file_time_offset_, 0 };
			size_t count[2] = { buffered_times_, (size_t)nEntities_ };
			char operation[64];
			std::snprintf(operation, sizeof(operation), "nc_put_vara_float(ratio_c%d)", c);
			if (!CheckNcResult(nc_put_vara_float(ncid_, var_ratio_[c], start, count, ratio_buf_[c].data()), operation))
			{
				CloseNcFile(ncid_);
				return false;
			}
		}

		// cnt 変数書込（NetCDFではFG_CNTによらず常時保存）=======================================
		for (int c = 0; c < nBits_; c++)
		{
			size_t start[2] = { file_time_offset_, 0 };
			size_t count[2] = { buffered_times_, (size_t)nEntities_ };
			char operation[64];
			std::snprintf(operation, sizeof(operation), "nc_put_vara_int(cnt_c%d)", c);
			if (!CheckNcResult(nc_put_vara_int(ncid_, var_cnt_[c], start, count, cnt_buf_[c].data()), operation))
			{
				CloseNcFile(ncid_);
				return false;
			}
		}

		if (!CloseNcFile(ncid_))
		{
			return false;
		}

		file_time_offset_ += buffered_times_;
		buffered_times_   = 0;
		times_.clear();
		for (auto& v : ratio_buf_)	{	v.clear();	}
		for (auto& v : cnt_buf_)	{	v.clear();	}

		return true;
	}

private:
	bool DefineFile()
	{
		int dim_time, dim_entity, dim_name;
		if (!CheckNcResult(nc_def_dim(ncid_, "time", NC_UNLIMITED, &dim_time), "nc_def_dim(time)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_dim(ncid_, "entity", (size_t)nEntities_, &dim_entity), "nc_def_dim(entity)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_dim(ncid_, "name_strlen", 64, &dim_name), "nc_def_dim(name_strlen)"))
		{
			return false;
		}

		// time========================================================================================
		if (!CheckNcResult(nc_def_var(ncid_, "time", NC_INT64, 1, &dim_time, &var_time_), "nc_def_var(time)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_text(ncid_, var_time_, "units", std::strlen("seconds since 1970-01-01 00:00:00"), "seconds since 1970-01-01 00:00:00"), "nc_put_att_text(time.units)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_text(ncid_, var_time_, "calendar", std::strlen("standard"), "standard"), "nc_put_att_text(time.calendar)"))
		{
			return false;
		}

		// entity_id / entity_name / land_pixels========================================================================================
		if (!CheckNcResult(nc_def_var(ncid_, "entity_id", NC_INT, 1, &dim_entity, &var_entity_id_), "nc_def_var(entity_id)"))
		{
			return false;
		}
		int dims_name[2] = { dim_entity, dim_name };
		if (!CheckNcResult(nc_def_var(ncid_, "entity_name", NC_CHAR, 2, dims_name, &var_entity_name_), "nc_def_var(entity_name)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var(ncid_, "land_pixels", NC_INT, 1, &dim_entity, &var_land_pixels_), "nc_def_var(land_pixels)"))
		{
			return false;
		}

		// ratio 変数（NC_FLOAT, 2D: time × entity）========================================================================================
		int dims2[2] = { dim_time, dim_entity };
		float fill_f = -9999.0f;
		for (int c = 0; c < nBits_; c++)
		{
			char name[32];
			std::snprintf(name, sizeof(name), "ratio_c%d", c);
			char operation[96];
			std::snprintf(operation, sizeof(operation), "nc_def_var(%s)", name);
			if (!CheckNcResult(nc_def_var(ncid_, name, NC_FLOAT, 2, dims2, &var_ratio_[c]), operation))
			{
				return false;
			}
			size_t chunks[2] = { buffer_capacity_, (size_t)nEntities_ };
			std::snprintf(operation, sizeof(operation), "nc_def_var_chunking(%s)", name);
			if (!CheckNcResult(nc_def_var_chunking(ncid_, var_ratio_[c], NC_CHUNKED, chunks), operation))
			{
				return false;
			}
			std::snprintf(operation, sizeof(operation), "nc_def_var_deflate(%s)", name);
			if (!CheckNcResult(nc_def_var_deflate(ncid_, var_ratio_[c], 1, 1, 4), operation))
			{
				return false;
			}
			std::snprintf(operation, sizeof(operation), "nc_put_att_float(%s._FillValue)", name);
			if (!CheckNcResult(nc_put_att_float(ncid_, var_ratio_[c], "_FillValue", NC_FLOAT, 1, &fill_f), operation))
			{
				return false;
			}
			std::snprintf(operation, sizeof(operation), "nc_put_att_text(%s.units)", name);
			if (!CheckNcResult(nc_put_att_text(ncid_, var_ratio_[c], "units", std::strlen("percent"), "percent"), operation))
			{
				return false;
			}
		}

		// cnt 変数（NC_INT, 2D: time × entity、NetCDFでは常時保存）===============================
		int fill_i = -1;
		for (int c = 0; c < nBits_; c++)
		{
			char name[32];
			std::snprintf(name, sizeof(name), "cnt_c%d", c);
			char operation[96];
			std::snprintf(operation, sizeof(operation), "nc_def_var(%s)", name);
			if (!CheckNcResult(nc_def_var(ncid_, name, NC_INT, 2, dims2, &var_cnt_[c]), operation))
			{
				return false;
			}
			size_t chunks[2] = { buffer_capacity_, (size_t)nEntities_ };
			std::snprintf(operation, sizeof(operation), "nc_def_var_chunking(%s)", name);
			if (!CheckNcResult(nc_def_var_chunking(ncid_, var_cnt_[c], NC_CHUNKED, chunks), operation))
			{
				return false;
			}
			std::snprintf(operation, sizeof(operation), "nc_def_var_deflate(%s)", name);
			if (!CheckNcResult(nc_def_var_deflate(ncid_, var_cnt_[c], 1, 1, 4), operation))
			{
				return false;
			}
			std::snprintf(operation, sizeof(operation), "nc_put_att_int(%s._FillValue)", name);
			if (!CheckNcResult(nc_put_att_int(ncid_, var_cnt_[c], "_FillValue", NC_INT, 1, &fill_i), operation))
			{
				return false;
			}
			std::snprintf(operation, sizeof(operation), "nc_put_att_text(%s.units)", name);
			if (!CheckNcResult(nc_put_att_text(ncid_, var_cnt_[c], "units", std::strlen("pixels"), "pixels"), operation))
			{
				return false;
			}
		}

		// グローバル属性: 閾値 [℃]=================================================================
		if (!thresholds_.empty())
		{
			std::vector<int> thrDegC(thresholds_.size());
			for (size_t i = 0; i < thresholds_.size(); i++)
			{
				thrDegC[i] = (int)thresholds_[i];
			}
			if (!CheckNcResult(nc_put_att_int(ncid_, NC_GLOBAL, "threshold_degC", NC_INT,
					(int)thrDegC.size(), thrDegC.data()), "nc_put_att_int(global.threshold_degC)"))
			{
				return false;
			}
		}
		// グローバル属性: 比率小数点桁数===========================================================
		if (!CheckNcResult(nc_put_att_int(ncid_, NC_GLOBAL, "num_decimals", NC_INT, 1, &nThrNumDec_), "nc_put_att_int(global.num_decimals)"))
		{
			return false;
		}

		if (!CheckNcResult(nc_enddef(ncid_), "nc_enddef"))
		{
			return false;
		}

		// 静的データ書込========================================================================================
		if (!CheckNcResult(nc_put_var_int(ncid_, var_entity_id_, area_ids_.data()), "nc_put_var_int(entity_id)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_var_text(ncid_, var_entity_name_, area_names_.data()), "nc_put_var_text(entity_name)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_var_int(ncid_, var_land_pixels_, land_pixels_.data()), "nc_put_var_int(land_pixels)"))
		{
			return false;
		}

		return true;
	}

	static int64_t ToUnixTime(int y, int m, int d, int h)
	{
		struct tm t = {};
		t.tm_year  = y - 1900;
		t.tm_mon   = m - 1;
		t.tm_mday  = d;
		t.tm_hour  = h;
		t.tm_isdst = 0;
#if defined(_WIN32)
		return (int64_t)_mkgmtime(&t);
#else
		return (int64_t)timegm(&t);
#endif
	}

	std::string                       filename_;
	int                               ncid_;
	int                               nEntities_;
	int                               nBits_;
	int                               nThrCntFg_;
	int                               nThrNumDec_;
	size_t                            buffered_times_;
	size_t                            file_time_offset_;
	bool                              file_initialized_;
	size_t                            buffer_capacity_;

	std::vector<int32_t>              area_ids_;
	std::vector<char>                 area_names_;
	std::vector<int32_t>              land_pixels_;
	std::vector<int16_t>              thresholds_;
	std::vector<int64_t>              times_;
	std::vector<std::vector<float>>   ratio_buf_;  // [nBits][buffered_times × nEntities]
	std::vector<std::vector<int32_t>> cnt_buf_;    // [nBits][buffered_times × nEntities]

	int                               var_time_;
	int                               var_entity_id_;
	int                               var_entity_name_;
	int                               var_land_pixels_;
	std::vector<int>                  var_ratio_;  // varid [nBits]
	std::vector<int>                  var_cnt_;    // varid [nBits]
};

//--------------------------------------------------------------------------------------------------
// [機能]	CTempStatHourNC クラス — temp_stat_hourly.nc 出力（CLogNetCDF 派生）
//			エンティティ: 全域 + 設定エリア別
//			変数: avg(0), temp_min(1), temp_max(2), median(3) — いずれも NC_FLOAT
// [出力レイヤ設計思想 5-B-5/8-10対応、VER.0.4.6.171]
//	* hourly レベル source of truth。完全情報を保持し、daily/monthly/total は本データから集約導出。
//	* 同期点（3者）:
//		① OutputTempStatHour の TXT 出力（カラム順序）
//		② 本クラスの変数ID順序（avg=0, min=1, max=2, med=3）
//		③ tools/cnv_tstat_nc2tsv.py の --mode hourly/daily/monthly/total
//	* 派生統計（P5/P95等）は NC から事後計算可能なため、変数追加禁止。
//	* TXT と Python --mode hourly は「同じ集計式・同じ入力→同じ数値」必須。
//--------------------------------------------------------------------------------------------------
class CTempStatHourNC : public CLogNetCDF
{
public:
	CTempStatHourNC() : nNumDec_(1) {}

	//++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	初期化（InitHourlyStatNC から呼ぶ）
	//++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	void Init(const ConfigCore& CFG, const ConfigRun& RCFG, const DataAnal& AN, const char* filename)
	{
		Reset();
		SetFilename(filename);
		SetBufferSize(HOURLY_BUF_MAX);

		nNumDec_ = CFG.tempStat.nTempStatNumDec;		// 出力小数点以下桁数

		// エンティティ登録（全域 → エリア順）
		AddEntity(AREA_DEF_MAX, "全域");
		land_pixels_.push_back((int32_t)AN.area.nAreaLandPx[AREA_DEF_MAX]);
		for (int ai = 0; ai < CFG.area.nAreas; ai++)
		{
			AddEntity(ai, CFG.area.areaDefs[ai].szName);
			land_pixels_.push_back((int32_t)AN.area.nAreaLandPx[ai]);
		}

		// 変数登録（インデックス固定: 0=avg, 1=temp_min, 2=temp_max, 3=median）
		AddVariable("avg");
		AddVariable("temp_min");
		AddVariable("temp_max");
		AddVariable("median");
	}

protected:
	void ClearEntityAttrs() override
	{
		land_pixels_.clear();
		var_land_pixels_	= -1;
		nNumDec_			= 1;
	}

	bool DefineEntityAttrs(int ncid, int dim_entity) override
	{
		if (!CheckNcResult(nc_def_var(ncid, "land_pixels", NC_INT, 1, &dim_entity, &var_land_pixels_), "nc_def_var(land_pixels)"))
		{
			return false;
		}
		// グローバル属性: 出力小数点以下桁数（nc_to_tsv.py での復元用）
		if (!CheckNcResult(nc_put_att_int(ncid, NC_GLOBAL, "num_decimals", NC_INT, 1, &nNumDec_), "nc_put_att_int(global.num_decimals)"))
		{
			return false;
		}
		return true;
	}

	bool WriteEntityAttrs(int ncid, size_t nStart, size_t nCount) override
	{
		if (!CheckNcResult(nc_put_vara_int(ncid, var_land_pixels_, &nStart, &nCount, land_pixels_.data() + nStart), "nc_put_vara_int(land_pixels)"))
		{
			return false;
		}
		return true;
	}

private:
	std::vector<int32_t>	land_pixels_;
	int						var_land_pixels_ = -1;
	int						nNumDec_;
};

//---------------------------------------------------------------------------------------------------------------------
// [機能]	CBoundCentroidNC クラス — bound_centroid.nc 出力
//			対象: 全域 + POI
//			変数: 重心緯度経度、重心px座標、境界点数、外接矩形、valid_flag
//---------------------------------------------------------------------------------------------------------------------
class CBoundCentroidNC : public CNetCDFWriteStatus
{
public:
	CBoundCentroidNC()
		: ncid_(-1), nThresholds_(0), nTargets_(0), buffered_times_(0),
		  file_time_offset_(0), file_initialized_(false), buffer_capacity_(HOURLY_BUF_MAX),
		  var_time_(-1), var_threshold_(-1), var_target_id_(-1), var_target_type_(-1),
		  var_target_name_(-1), var_target_lat_(-1), var_target_lon_(-1),
		  var_target_x_px_(-1), var_target_y_px_(-1), var_centroid_lat_(-1),
		  var_centroid_lon_(-1), var_centroid_x_px_(-1), var_centroid_y_px_(-1),
		  var_pixel_count_(-1), var_min_x_px_(-1), var_max_x_px_(-1),
		  var_min_y_px_(-1), var_max_y_px_(-1), var_width_px_(-1),
		  var_height_px_(-1), var_valid_flag_(-1)
	{}

	~CBoundCentroidNC()	{	Flush();	}

	void Reset()
	{
		Flush();
		CloseNcFile(ncid_);

		filename_.clear();
		ncid_					= -1;
		nThresholds_			= 0;
		nTargets_				= 0;
		buffered_times_			= 0;
		file_time_offset_		= 0;
		file_initialized_		= false;
		buffer_capacity_		= HOURLY_BUF_MAX;
		times_.clear();
		thresholds_.clear();
		target_id_.clear();
		target_type_.clear();
		target_name_.clear();
		target_lat_.clear();
		target_lon_.clear();
		target_x_px_.clear();
		target_y_px_.clear();
		centroid_lat_.clear();
		centroid_lon_.clear();
		centroid_x_px_.clear();
		centroid_y_px_.clear();
		pixel_count_.clear();
		min_x_px_.clear();
		max_x_px_.clear();
		min_y_px_.clear();
		max_y_px_.clear();
		width_px_.clear();
		height_px_.clear();
		valid_flag_.clear();
		var_time_				= -1;
		var_threshold_			= -1;
		var_target_id_			= -1;
		var_target_type_		= -1;
		var_target_name_		= -1;
		var_target_lat_			= -1;
		var_target_lon_			= -1;
		var_target_x_px_		= -1;
		var_target_y_px_		= -1;
		var_centroid_lat_		= -1;
		var_centroid_lon_		= -1;
		var_centroid_x_px_		= -1;
		var_centroid_y_px_		= -1;
		var_pixel_count_		= -1;
		var_min_x_px_			= -1;
		var_max_x_px_			= -1;
		var_min_y_px_			= -1;
		var_max_y_px_			= -1;
		var_width_px_			= -1;
		var_height_px_			= -1;
		var_valid_flag_			= -1;
		ResetWriteStatus();
	}

	void Init(const ConfigCore& CFG, const ConfigRun& RCFG, const DataAnal& AN, const char* filename)
	{
		Reset();
		filename_ = filename ? filename : "";
		if (filename_.empty())			{	return;	}
		if (CFG.anal.nAnalCentroid <= 0)		{	filename_.clear(); return;	}
		if (CFG.threshold.nCntThresholds <= 0)		{	filename_.clear(); return;	}

		nThresholds_	= CFG.threshold.nCntThresholds;
		nTargets_		= 1 + AN.area.nPOIs;	// 画素座標が解決済みの定義を使う（CFG側は未解決）
		thresholds_.assign(CFG.threshold.nvThresholds, CFG.threshold.nvThresholds + nThresholds_);
		target_id_.resize(nTargets_);
		target_type_.resize(nTargets_);
		target_name_.assign((size_t)nTargets_ * 64, 0);
		target_lat_.assign(nTargets_, -9999.0f);
		target_lon_.assign(nTargets_, -9999.0f);
		target_x_px_.assign(nTargets_, 65535);
		target_y_px_.assign(nTargets_, 65535);

		target_id_[0]	= 0;
		target_type_[0]	= 0;
		std::strncpy(target_name_.data(), "全域", 63);
		for (int p = 0; p < AN.area.nPOIs; p++)
		{
			const int ti		= p + 1;
			target_id_[ti]		= (uint16_t)ti;
			target_type_[ti]	= 2;
			std::strncpy(target_name_.data() + (size_t)ti * 64, AN.area.poiDefs[p].szName, 63);
			target_lat_[ti]		= (float)AN.area.poiDefs[p].dLat;
			target_lon_[ti]		= (float)AN.area.poiDefs[p].dLon;
			if (AN.area.poiDefs[p].nPx >= 0 && AN.area.poiDefs[p].nPx <= 65534)	{	target_x_px_[ti] = (uint16_t)AN.area.poiDefs[p].nPx;	}
			if (AN.area.poiDefs[p].nPy >= 0 && AN.area.poiDefs[p].nPy <= 65534)	{	target_y_px_[ti] = (uint16_t)AN.area.poiDefs[p].nPy;	}
		}
	}

	const char* GetFileName() const
	{
		return filename_.c_str();
	}

	void AddStep(int y, int m, int d, int h,
				 const float* centroidLat, const float* centroidLon,
				 const float* centroidX, const float* centroidY,
				 const uint32_t* pixelCount,
				 const uint16_t* minX, const uint16_t* maxX,
				 const uint16_t* minY, const uint16_t* maxY,
				 const uint16_t* width, const uint16_t* height,
				 const uint8_t* valid)
	{
		if (HasWriteError())	{	return;	}
		if (filename_.empty())	{	return;	}

		const size_t n = (size_t)nThresholds_ * nTargets_;
		times_.push_back(ToUnixTime(y, m, d, h));
		centroid_lat_.insert(centroid_lat_.end(), centroidLat, centroidLat + n);
		centroid_lon_.insert(centroid_lon_.end(), centroidLon, centroidLon + n);
		centroid_x_px_.insert(centroid_x_px_.end(), centroidX, centroidX + n);
		centroid_y_px_.insert(centroid_y_px_.end(), centroidY, centroidY + n);
		pixel_count_.insert(pixel_count_.end(), pixelCount, pixelCount + n);
		min_x_px_.insert(min_x_px_.end(), minX, minX + n);
		max_x_px_.insert(max_x_px_.end(), maxX, maxX + n);
		min_y_px_.insert(min_y_px_.end(), minY, minY + n);
		max_y_px_.insert(max_y_px_.end(), maxY, maxY + n);
		width_px_.insert(width_px_.end(), width, width + n);
		height_px_.insert(height_px_.end(), height, height + n);
		valid_flag_.insert(valid_flag_.end(), valid, valid + n);

		buffered_times_++;
		if (buffered_times_ >= buffer_capacity_)	{	Flush();	}
	}

	bool Flush()
	{
		if (HasWriteError())	{	return false;	}
		if (filename_.empty() || buffered_times_ == 0)	{	return true;	}

		std::lock_guard<std::mutex>	lock(s_mtxNetCDF);
		if (!file_initialized_)
		{
			ncid_ = -1;
			if (!CheckNcResult(nc_create(filename_.c_str(), NC_NETCDF4 | NC_CLOBBER, &ncid_), "nc_create"))
			{
				ncid_ = -1;
				return false;
			}
			if (!DefineFile())
			{
				CloseNcFile(ncid_);
				return false;
			}
			file_initialized_ = true;
			file_time_offset_ = 0;
		}
		else
		{
			ncid_ = -1;
			if (!CheckNcResult(nc_open(filename_.c_str(), NC_WRITE, &ncid_), "nc_open"))
			{
				ncid_ = -1;
				return false;
			}
		}

		size_t start1[1] = { file_time_offset_ };
		size_t count1[1] = { buffered_times_ };
		if (!CheckNcResult(nc_put_vara_longlong(ncid_, var_time_, start1, count1, (const long long*)times_.data()), "nc_put_vara_longlong(time)"))
		{
			CloseNcFile(ncid_);
			return false;
		}

		size_t start3[3] = { file_time_offset_, 0, 0 };
		size_t count3[3] = { buffered_times_, (size_t)nThresholds_, (size_t)nTargets_ };
		if (!CheckNcResult(nc_put_vara_float(ncid_, var_centroid_lat_, start3, count3, centroid_lat_.data()), "nc_put_vara_float(centroid_lat)"))
		{
			CloseNcFile(ncid_);
			return false;
		}
		if (!CheckNcResult(nc_put_vara_float(ncid_, var_centroid_lon_, start3, count3, centroid_lon_.data()), "nc_put_vara_float(centroid_lon)"))
		{
			CloseNcFile(ncid_);
			return false;
		}
		if (!CheckNcResult(nc_put_vara_float(ncid_, var_centroid_x_px_, start3, count3, centroid_x_px_.data()), "nc_put_vara_float(centroid_x_px)"))
		{
			CloseNcFile(ncid_);
			return false;
		}
		if (!CheckNcResult(nc_put_vara_float(ncid_, var_centroid_y_px_, start3, count3, centroid_y_px_.data()), "nc_put_vara_float(centroid_y_px)"))
		{
			CloseNcFile(ncid_);
			return false;
		}
		if (!CheckNcResult(nc_put_vara_uint(ncid_, var_pixel_count_, start3, count3, pixel_count_.data()), "nc_put_vara_uint(pixel_count)"))
		{
			CloseNcFile(ncid_);
			return false;
		}
		if (!CheckNcResult(nc_put_vara_ushort(ncid_, var_min_x_px_, start3, count3, min_x_px_.data()), "nc_put_vara_ushort(min_x_px)"))
		{
			CloseNcFile(ncid_);
			return false;
		}
		if (!CheckNcResult(nc_put_vara_ushort(ncid_, var_max_x_px_, start3, count3, max_x_px_.data()), "nc_put_vara_ushort(max_x_px)"))
		{
			CloseNcFile(ncid_);
			return false;
		}
		if (!CheckNcResult(nc_put_vara_ushort(ncid_, var_min_y_px_, start3, count3, min_y_px_.data()), "nc_put_vara_ushort(min_y_px)"))
		{
			CloseNcFile(ncid_);
			return false;
		}
		if (!CheckNcResult(nc_put_vara_ushort(ncid_, var_max_y_px_, start3, count3, max_y_px_.data()), "nc_put_vara_ushort(max_y_px)"))
		{
			CloseNcFile(ncid_);
			return false;
		}
		if (!CheckNcResult(nc_put_vara_ushort(ncid_, var_width_px_, start3, count3, width_px_.data()), "nc_put_vara_ushort(width_px)"))
		{
			CloseNcFile(ncid_);
			return false;
		}
		if (!CheckNcResult(nc_put_vara_ushort(ncid_, var_height_px_, start3, count3, height_px_.data()), "nc_put_vara_ushort(height_px)"))
		{
			CloseNcFile(ncid_);
			return false;
		}
		if (!CheckNcResult(nc_put_vara_uchar(ncid_, var_valid_flag_, start3, count3, valid_flag_.data()), "nc_put_vara_uchar(valid_flag)"))
		{
			CloseNcFile(ncid_);
			return false;
		}

		if (!CloseNcFile(ncid_))
		{
			return false;
		}
		file_time_offset_ += buffered_times_;
		buffered_times_ = 0;
		times_.clear();
		centroid_lat_.clear();
		centroid_lon_.clear();
		centroid_x_px_.clear();
		centroid_y_px_.clear();
		pixel_count_.clear();
		min_x_px_.clear();
		max_x_px_.clear();
		min_y_px_.clear();
		max_y_px_.clear();
		width_px_.clear();
		height_px_.clear();
		valid_flag_.clear();
		return true;
	}

private:
	bool DefineFile()
	{
		int dim_time, dim_thr, dim_target, dim_name;
		if (!CheckNcResult(nc_def_dim(ncid_, "time", NC_UNLIMITED, &dim_time), "nc_def_dim(time)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_dim(ncid_, "threshold", (size_t)nThresholds_, &dim_thr), "nc_def_dim(threshold)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_dim(ncid_, "target", (size_t)nTargets_, &dim_target), "nc_def_dim(target)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_dim(ncid_, "name_strlen", 64, &dim_name), "nc_def_dim(name_strlen)"))
		{
			return false;
		}

		if (!CheckNcResult(nc_def_var(ncid_, "time", NC_INT64, 1, &dim_time, &var_time_), "nc_def_var(time)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_text(ncid_, var_time_, "units", std::strlen("seconds since 1970-01-01 00:00:00"), "seconds since 1970-01-01 00:00:00"), "nc_put_att_text(time.units)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_text(ncid_, var_time_, "calendar", std::strlen("standard"), "standard"), "nc_put_att_text(time.calendar)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var(ncid_, "threshold", NC_SHORT, 1, &dim_thr, &var_threshold_), "nc_def_var(threshold)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_text(ncid_, var_threshold_, "units", std::strlen("deg_C"), "deg_C"), "nc_put_att_text(threshold.units)"))
		{
			return false;
		}

		if (!CheckNcResult(nc_def_var(ncid_, "target_id", NC_USHORT, 1, &dim_target, &var_target_id_), "nc_def_var(target_id)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var(ncid_, "target_type", NC_UBYTE, 1, &dim_target, &var_target_type_), "nc_def_var(target_type)"))
		{
			return false;
		}
		int dims_name[2] = { dim_target, dim_name };
		if (!CheckNcResult(nc_def_var(ncid_, "target_name", NC_CHAR, 2, dims_name, &var_target_name_), "nc_def_var(target_name)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var(ncid_, "target_lat", NC_FLOAT, 1, &dim_target, &var_target_lat_), "nc_def_var(target_lat)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var(ncid_, "target_lon", NC_FLOAT, 1, &dim_target, &var_target_lon_), "nc_def_var(target_lon)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var(ncid_, "target_x_px", NC_USHORT, 1, &dim_target, &var_target_x_px_), "nc_def_var(target_x_px)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var(ncid_, "target_y_px", NC_USHORT, 1, &dim_target, &var_target_y_px_), "nc_def_var(target_y_px)"))
		{
			return false;
		}
		float target_fill_f = -9999.0f;
		uint16_t target_fill_u16 = 65535;
		if (!CheckNcResult(nc_put_att_float(ncid_, var_target_lat_, "_FillValue", NC_FLOAT, 1, &target_fill_f), "nc_put_att_float(target_lat._FillValue)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_float(ncid_, var_target_lon_, "_FillValue", NC_FLOAT, 1, &target_fill_f), "nc_put_att_float(target_lon._FillValue)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_ushort(ncid_, var_target_x_px_, "_FillValue", NC_USHORT, 1, &target_fill_u16), "nc_put_att_ushort(target_x_px._FillValue)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_ushort(ncid_, var_target_y_px_, "_FillValue", NC_USHORT, 1, &target_fill_u16), "nc_put_att_ushort(target_y_px._FillValue)"))
		{
			return false;
		}

		int dims3[3] = { dim_time, dim_thr, dim_target };
		if (!CheckNcResult(nc_def_var(ncid_, "centroid_lat", NC_FLOAT, 3, dims3, &var_centroid_lat_), "nc_def_var(centroid_lat)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var(ncid_, "centroid_lon", NC_FLOAT, 3, dims3, &var_centroid_lon_), "nc_def_var(centroid_lon)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var(ncid_, "centroid_x_px", NC_FLOAT, 3, dims3, &var_centroid_x_px_), "nc_def_var(centroid_x_px)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var(ncid_, "centroid_y_px", NC_FLOAT, 3, dims3, &var_centroid_y_px_), "nc_def_var(centroid_y_px)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var(ncid_, "pixel_count", NC_UINT, 3, dims3, &var_pixel_count_), "nc_def_var(pixel_count)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var(ncid_, "min_x_px", NC_USHORT, 3, dims3, &var_min_x_px_), "nc_def_var(min_x_px)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var(ncid_, "max_x_px", NC_USHORT, 3, dims3, &var_max_x_px_), "nc_def_var(max_x_px)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var(ncid_, "min_y_px", NC_USHORT, 3, dims3, &var_min_y_px_), "nc_def_var(min_y_px)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var(ncid_, "max_y_px", NC_USHORT, 3, dims3, &var_max_y_px_), "nc_def_var(max_y_px)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var(ncid_, "width_px", NC_USHORT, 3, dims3, &var_width_px_), "nc_def_var(width_px)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var(ncid_, "height_px", NC_USHORT, 3, dims3, &var_height_px_), "nc_def_var(height_px)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var(ncid_, "valid_flag", NC_UBYTE, 3, dims3, &var_valid_flag_), "nc_def_var(valid_flag)"))
		{
			return false;
		}

		float fill_f = -9999.0f;
		uint16_t fill_u16 = 65535;
		unsigned char fill_u8 = 0;
		if (!CheckNcResult(nc_put_att_float(ncid_, var_centroid_lat_, "_FillValue", NC_FLOAT, 1, &fill_f), "nc_put_att_float(centroid_lat._FillValue)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_float(ncid_, var_centroid_lon_, "_FillValue", NC_FLOAT, 1, &fill_f), "nc_put_att_float(centroid_lon._FillValue)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_float(ncid_, var_centroid_x_px_, "_FillValue", NC_FLOAT, 1, &fill_f), "nc_put_att_float(centroid_x_px._FillValue)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_float(ncid_, var_centroid_y_px_, "_FillValue", NC_FLOAT, 1, &fill_f), "nc_put_att_float(centroid_y_px._FillValue)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_ushort(ncid_, var_min_x_px_, "_FillValue", NC_USHORT, 1, &fill_u16), "nc_put_att_ushort(min_x_px._FillValue)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_ushort(ncid_, var_max_x_px_, "_FillValue", NC_USHORT, 1, &fill_u16), "nc_put_att_ushort(max_x_px._FillValue)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_ushort(ncid_, var_min_y_px_, "_FillValue", NC_USHORT, 1, &fill_u16), "nc_put_att_ushort(min_y_px._FillValue)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_ushort(ncid_, var_max_y_px_, "_FillValue", NC_USHORT, 1, &fill_u16), "nc_put_att_ushort(max_y_px._FillValue)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_ushort(ncid_, var_width_px_, "_FillValue", NC_USHORT, 1, &fill_u16), "nc_put_att_ushort(width_px._FillValue)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_ushort(ncid_, var_height_px_, "_FillValue", NC_USHORT, 1, &fill_u16), "nc_put_att_ushort(height_px._FillValue)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_uchar(ncid_, var_valid_flag_, "_FillValue", NC_UBYTE, 1, &fill_u8), "nc_put_att_uchar(valid_flag._FillValue)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_text(ncid_, var_centroid_lat_, "units", std::strlen("degree_north"), "degree_north"), "nc_put_att_text(centroid_lat.units)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_text(ncid_, var_centroid_lon_, "units", std::strlen("degree_east"), "degree_east"), "nc_put_att_text(centroid_lon.units)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_text(ncid_, var_centroid_x_px_, "units", std::strlen("pixel"), "pixel"), "nc_put_att_text(centroid_x_px.units)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_text(ncid_, var_centroid_y_px_, "units", std::strlen("pixel"), "pixel"), "nc_put_att_text(centroid_y_px.units)"))
		{
			return false;
		}

		size_t chunks[3] = { buffer_capacity_, (size_t)nThresholds_, (size_t)nTargets_ };
		int vars[] = {
			var_centroid_lat_, var_centroid_lon_, var_centroid_x_px_, var_centroid_y_px_,
			var_pixel_count_, var_min_x_px_, var_max_x_px_, var_min_y_px_, var_max_y_px_,
			var_width_px_, var_height_px_, var_valid_flag_
		};
		const char* var_names[] = {
			"centroid_lat", "centroid_lon", "centroid_x_px", "centroid_y_px",
			"pixel_count", "min_x_px", "max_x_px", "min_y_px", "max_y_px",
			"width_px", "height_px", "valid_flag"
		};
		for (size_t i = 0; i < sizeof(vars) / sizeof(vars[0]); i++)
		{
			std::string operation = std::string("nc_def_var_chunking(") + var_names[i] + ")";
			if (!CheckNcResult(nc_def_var_chunking(ncid_, vars[i], NC_CHUNKED, chunks), operation.c_str()))
			{
				return false;
			}
			operation = std::string("nc_def_var_deflate(") + var_names[i] + ")";
			if (!CheckNcResult(nc_def_var_deflate(ncid_, vars[i], 1, 1, 4), operation.c_str()))
			{
				return false;
			}
		}

		if (!CheckNcResult(nc_enddef(ncid_), "nc_enddef"))
		{
			return false;
		}

		if (!CheckNcResult(nc_put_var_short(ncid_, var_threshold_, thresholds_.data()), "nc_put_var_short(threshold)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_var_ushort(ncid_, var_target_id_, target_id_.data()), "nc_put_var_ushort(target_id)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_var_uchar(ncid_, var_target_type_, target_type_.data()), "nc_put_var_uchar(target_type)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_var_text(ncid_, var_target_name_, target_name_.data()), "nc_put_var_text(target_name)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_var_float(ncid_, var_target_lat_, target_lat_.data()), "nc_put_var_float(target_lat)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_var_float(ncid_, var_target_lon_, target_lon_.data()), "nc_put_var_float(target_lon)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_var_ushort(ncid_, var_target_x_px_, target_x_px_.data()), "nc_put_var_ushort(target_x_px)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_var_ushort(ncid_, var_target_y_px_, target_y_px_.data()), "nc_put_var_ushort(target_y_px)"))
		{
			return false;
		}
		return true;
	}

	static int64_t ToUnixTime(int y, int m, int d, int h)
	{
		struct tm t = {};
		t.tm_year  = y - 1900;
		t.tm_mon   = m - 1;
		t.tm_mday  = d;
		t.tm_hour  = h;
		t.tm_isdst = 0;
#if defined(_WIN32)
		return (int64_t)_mkgmtime(&t);
#else
		return (int64_t)timegm(&t);
#endif
	}

	std::string					filename_;
	int							ncid_;
	int							nThresholds_;
	int							nTargets_;
	size_t						buffered_times_;
	size_t						file_time_offset_;
	bool						file_initialized_;
	size_t						buffer_capacity_;
	std::vector<int64_t>		times_;
	std::vector<int16_t>		thresholds_;
	std::vector<uint16_t>		target_id_;
	std::vector<unsigned char>	target_type_;
	std::vector<char>			target_name_;
	std::vector<float>			target_lat_;
	std::vector<float>			target_lon_;
	std::vector<uint16_t>		target_x_px_;
	std::vector<uint16_t>		target_y_px_;
	std::vector<float>			centroid_lat_;
	std::vector<float>			centroid_lon_;
	std::vector<float>			centroid_x_px_;
	std::vector<float>			centroid_y_px_;
	std::vector<uint32_t>		pixel_count_;
	std::vector<uint16_t>		min_x_px_;
	std::vector<uint16_t>		max_x_px_;
	std::vector<uint16_t>		min_y_px_;
	std::vector<uint16_t>		max_y_px_;
	std::vector<uint16_t>		width_px_;
	std::vector<uint16_t>		height_px_;
	std::vector<unsigned char>	valid_flag_;
	int var_time_;
	int var_threshold_;
	int var_target_id_;
	int var_target_type_;
	int var_target_name_;
	int var_target_lat_;
	int var_target_lon_;
	int var_target_x_px_;
	int var_target_y_px_;
	int var_centroid_lat_;
	int var_centroid_lon_;
	int var_centroid_x_px_;
	int var_centroid_y_px_;
	int var_pixel_count_;
	int var_min_x_px_;
	int var_max_x_px_;
	int var_min_y_px_;
	int var_max_y_px_;
	int var_width_px_;
	int var_height_px_;
	int var_valid_flag_;
};

//--------------------------------------------------------------------------------------------------
// [機能]	CTempHistHourNC クラス — temp_hist_hourly.nc 出力（カスタム実装）
//			構造: time × area × bin の 3D NetCDF
//			変数: count (NC_UINT, 3D), bin_center (NC_FLOAT, 1D)
//			binはTEMP_HIST_BINS=1000（0.1℃刻み、-49.95～+49.95℃）
// [出力レイヤ設計思想 5-B-5/8-10対応、VER.0.4.6.171]
//	* hourly レベル source of truth。生ヒストグラム保持により daily/monthly/total を集約導出可能。
//	* 同期点（3者）:
//		① OutputTempHistHour の TXT 出力（ビン×エリアのカウント、THIST_BINS=200×0.5℃刻みで集約）
//		② 本クラスの NC スキーマ（内部は TEMP_HIST_BINS=1000、0.1℃刻み）
//		③ tools/cnv_thist_nc2tsv.py の --mode hourly/daily/monthly/total
//	* ビン定義定数（AMTCore.h の TEMP_HIST_MIN/MAX/RES/BINS, THIST_BINS/RES, RAW_PER_THIST）は
//	  cnv_thist_nc2tsv.py 冒頭の同名定数と厳密一致必須。変更時は3者連動更新。
//	* TXT と Python --mode hourly は「同じ集計式・同じ入力→同じ数値」必須。
//--------------------------------------------------------------------------------------------------
class CTempHistHourNC : public CNetCDFWriteStatus
{
public:
	CTempHistHourNC()
		: ncid_(-1), nAreas_(0), nBins_(TEMP_HIST_BINS), buffered_times_(0),
		  file_time_offset_(0), file_initialized_(false),
		  buffer_capacity_(HOURLY_BUF_MAX),
		  nTempHistMin_(-50), nTempHistMax_(50), nTempHistBin_(1),
		  nTempHistCntFg_(0), nTempHistNumDec_(2),
		  var_time_(-1), var_area_id_(-1), var_area_name_(-1),
		  var_land_pixels_(-1), var_bin_center_(-1), var_count_(-1)
	{}

	~CTempHistHourNC()	{	Flush();	}

	//++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	状態リセット（複数cfg連続実行時の再初期化用）
	//++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	void Reset()
	{
		Flush();
		CloseNcFile(ncid_);

		filename_.clear();
		ncid_				= -1;
		nAreas_				= 0;
		nBins_				= TEMP_HIST_BINS;
		nTempHistMin_		= -50;
		nTempHistMax_		= 50;
		nTempHistBin_		= 1;
		nTempHistCntFg_		= 0;
		nTempHistNumDec_	= 2;
		buffered_times_		= 0;
		file_time_offset_	= 0;
		file_initialized_	= false;
		buffer_capacity_	= HOURLY_BUF_MAX;
		area_ids_.clear();
		area_names_.clear();
		land_pixels_.clear();
		bin_centers_.clear();
		times_.clear();
		count_buffer_.clear();
		var_time_			= -1;
		var_area_id_		= -1;
		var_area_name_		= -1;
		var_land_pixels_	= -1;
		var_bin_center_		= -1;
		var_count_			= -1;
		ResetWriteStatus();
	}

	//++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	初期化（InitHourlyStatNC から呼ぶ）
	//++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	void Init(const ConfigCore& CFG, const ConfigRun& RCFG, const DataAnal& AN, const char* filename)
	{
		Reset();
		filename_ = filename ? filename : "";
		if (filename_.empty())	{	return;	}

		nBins_          = TEMP_HIST_BINS;
		nAreas_         = 1 + CFG.area.nAreas;
		nTempHistMin_   = CFG.tempHist.nTempHistMin;
		nTempHistMax_   = CFG.tempHist.nTempHistMax;
		nTempHistBin_   = CFG.tempHist.nTempHistBin;
		nTempHistCntFg_ = CFG.tempHist.nTempHistCntFg;
		nTempHistNumDec_= CFG.tempHist.nTempHistNumDec;

		// 全域エンティティ登録
		{
			area_ids_.push_back(AREA_DEF_MAX);
			land_pixels_.push_back((int32_t)AN.area.nAreaLandPx[AREA_DEF_MAX]);
			char buf[64] = {};
			std::strncpy(buf, "全域", 63);
			area_names_.insert(area_names_.end(), buf, buf + 64);
		}

		// エリアエンティティ登録
		for (int ai = 0; ai < CFG.area.nAreas; ai++)
		{
			area_ids_.push_back(ai);
			land_pixels_.push_back((int32_t)AN.area.nAreaLandPx[ai]);
			char buf[64] = {};
			std::strncpy(buf, CFG.area.areaDefs[ai].szName, 63);
			area_names_.insert(area_names_.end(), buf, buf + 64);
		}

		// bin中心値（-49.95, -49.85, ..., +49.95℃）
		bin_centers_.resize(nBins_);
		for (int b = 0; b < nBins_; b++)
		{
			bin_centers_[b] = TEMP_HIST_MIN + (b + 0.5f) * TEMP_HIST_RES;
		}
	}
	const char* GetFileName() const
	{
		return filename_.c_str();
	}

	//++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	1ステップ分のヒストグラムを追加（OutputTempHistHour から呼ぶ）
	// [引数]	pHistHourSrc : pTempHistBuf または pMultiTempHistPool の1ステップ分
	//						   レイアウト [OBTAIN_AREA × TEMP_HIST_BINS]
	//			nUserAreas   : エリア数
	// [備考]	FinalizeTempStatStepによる時別ヒストグラムのクリアより前に呼ぶこと。
	//			RunOneMonthOutputCommonStepではOutputTempHistHourから本関数を呼んだ後、末尾でFinalizeTempStatStepを1回呼ぶ
	//++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	void AddStep(int y, int m, int d, int h, const uint32_t* pHistHourSrc, int nUserAreas)
	{
		// 別スレッドで書出し中はエラー状態を読まない（結果は次のWaitAsync後に分かる）
		if (!thrWrite_.joinable() && HasWriteError())	{	return;	}
		if (filename_.empty())							{	return;	}
		// 満杯なら、追加する前に書き出す（ちょうど1か月分で満杯になった時は、月末の書出しに任せる）
		if (buffered_times_ >= buffer_capacity_ && !Flush())
		{
			return;
		}

		times_.push_back(ToUnixTime(y, m, d, h));
		const size_t base = buffered_times_ * (size_t)nAreas_ * nBins_;
		count_buffer_.resize(base + (size_t)nAreas_ * nBins_);

		// 全域コピー（AREA_DEF_MAX = 32 インデックス）
		{
			const uint32_t* src = pHistHourSrc + (size_t)AREA_DEF_MAX * TEMP_HIST_BINS;
			uint32_t*       dst = count_buffer_.data() + base;
			for (int b = 0; b < nBins_; b++)	{	dst[b] = src[b];	}
		}

		// エリア別コピー
		for (int ai = 0; ai < nUserAreas; ai++)
		{
			const uint32_t* src = pHistHourSrc + (size_t)ai * TEMP_HIST_BINS;
			uint32_t*       dst = count_buffer_.data() + base + (size_t)(ai + 1) * nBins_;
			for (int b = 0; b < nBins_; b++)	{	dst[b] = src[b];	}
		}

		buffered_times_++;
	}

	//++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	別スレッドの書出しが終わるまで待つ（書出し中でなければすぐ戻る）
	// [備考]	エラー状態（HasWriteError等）は、本関数の後で読むこと
	//++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	void WaitAsync()
	{
		if (thrWrite_.joinable())	{	thrWrite_.join();	}
	}

	//++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	バッファをファイルへ書き出し、終わるまで待つ
	// [戻値]	true:成功または書くものがない、false:失敗
	//++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	bool Flush()
	{
		if (!TakeBuffer())	{	return !HasWriteError();	}
		return WriteBuffer();
	}

	//++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	バッファをファイルへ書き出す処理を別スレッドで始め、すぐ戻る
	// [備考]	次にWaitAsync／Flush／Resetを呼ぶと、終わるまで待つ。スレッドを作れない時はその場で書く
	//++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	void FlushAsync()
	{
		if (!TakeBuffer())	{	return;	}
		try
		{
			thrWrite_ = std::thread([this]() { WriteBuffer(); });
		}
		catch (const std::system_error&)
		{
			WriteBuffer();
		}
	}

private:
	//++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	追加用のバッファを書出し用のバッファへ移す（前回の書出しが終わるまで待つ）
	// [戻値]	true:書くものがある、false:書くものがないか、書込みエラーがある
	//++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	bool TakeBuffer()
	{
		WaitAsync();
		if (HasWriteError())								{	return false;	}
		if (filename_.empty() || buffered_times_ == 0)		{	return false;	}
		write_times_.swap(times_);
		write_count_.swap(count_buffer_);
		write_steps_	= buffered_times_;
		buffered_times_	= 0;
		times_.clear();
		count_buffer_.clear();
		return true;
	}

	//++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	書出し用のバッファをファイルへ書く（TakeBufferの後に呼ぶ）
	// [戻値]	true:成功、false:失敗
	//++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	bool WriteBuffer()
	{
		std::lock_guard<std::mutex>	lock(s_mtxNetCDF);
		if (!file_initialized_)
		{
			ncid_ = -1;
			if (!CheckNcResult(nc_create(filename_.c_str(), NC_NETCDF4 | NC_CLOBBER, &ncid_), "nc_create"))
			{
				ncid_ = -1;
				return false;
			}
			if (!DefineFile())
			{
				CloseNcFile(ncid_);
				return false;
			}
			file_initialized_  = true;
			file_time_offset_  = 0;
		}
		else
		{
			ncid_ = -1;
			if (!CheckNcResult(nc_open(filename_.c_str(), NC_WRITE, &ncid_), "nc_open"))
			{
				ncid_ = -1;
				return false;
			}
		}

		// time 書込================================================================================
		{
			size_t start[1] = { file_time_offset_ };
			size_t count[1] = { write_steps_ };
			if (!CheckNcResult(nc_put_vara_longlong(ncid_, var_time_, start, count, (const long long*)write_times_.data()), "nc_put_vara_longlong(time)"))
			{
				CloseNcFile(ncid_);
				return false;
			}
		}

		// count 書込 [time × area × bin]=========================================================
		{
			size_t start[3] = { file_time_offset_, 0, 0 };
			size_t count[3] = { write_steps_, (size_t)nAreas_, (size_t)nBins_ };
			if (!CheckNcResult(nc_put_vara_uint(ncid_, var_count_, start, count, write_count_.data()), "nc_put_vara_uint(count)"))
			{
				CloseNcFile(ncid_);
				return false;
			}
		}

		if (!CloseNcFile(ncid_))
		{
			return false;
		}

		file_time_offset_ += write_steps_;

		return true;
	}

	bool DefineFile()
	{
		int dim_time, dim_area, dim_bin, dim_name;
		if (!CheckNcResult(nc_def_dim(ncid_, "time", NC_UNLIMITED, &dim_time), "nc_def_dim(time)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_dim(ncid_, "area", (size_t)nAreas_, &dim_area), "nc_def_dim(area)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_dim(ncid_, "bin", (size_t)nBins_, &dim_bin), "nc_def_dim(bin)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_dim(ncid_, "name_strlen", 64, &dim_name), "nc_def_dim(name_strlen)"))
		{
			return false;
		}

		// time=====================================================================================
		if (!CheckNcResult(nc_def_var(ncid_, "time", NC_INT64, 1, &dim_time, &var_time_), "nc_def_var(time)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_text(ncid_, var_time_, "units", std::strlen("seconds since 1970-01-01 00:00:00"), "seconds since 1970-01-01 00:00:00"), "nc_put_att_text(time.units)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_text(ncid_, var_time_, "calendar", std::strlen("standard"), "standard"), "nc_put_att_text(time.calendar)"))
		{
			return false;
		}

		// area_id / area_name / land_pixels========================================================
		if (!CheckNcResult(nc_def_var(ncid_, "area_id", NC_INT, 1, &dim_area, &var_area_id_), "nc_def_var(area_id)"))
		{
			return false;
		}
		int dims_name[2] = { dim_area, dim_name };
		if (!CheckNcResult(nc_def_var(ncid_, "area_name", NC_CHAR, 2, dims_name, &var_area_name_), "nc_def_var(area_name)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var(ncid_, "land_pixels", NC_INT, 1, &dim_area, &var_land_pixels_), "nc_def_var(land_pixels)"))
		{
			return false;
		}

		// bin_center（静的 1D）====================================================================
		if (!CheckNcResult(nc_def_var(ncid_, "bin_center", NC_FLOAT, 1, &dim_bin, &var_bin_center_), "nc_def_var(bin_center)"))
		{
			return false;
		}
		float bin_res = TEMP_HIST_RES;
		if (!CheckNcResult(nc_put_att_text(ncid_, var_bin_center_, "units", std::strlen("deg_C"), "deg_C"), "nc_put_att_text(bin_center.units)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_float(ncid_, var_bin_center_, "resolution", NC_FLOAT, 1, &bin_res), "nc_put_att_float(bin_center.resolution)"))
		{
			return false;
		}

		// count [time × area × bin]==============================================================
		int dims3[3] = { dim_time, dim_area, dim_bin };
		if (!CheckNcResult(nc_def_var(ncid_, "count", NC_UINT, 3, dims3, &var_count_), "nc_def_var(count)"))
		{
			return false;
		}
		size_t chunks[3] = { buffer_capacity_, (size_t)nAreas_, (size_t)nBins_ };
		if (!CheckNcResult(nc_def_var_chunking(ncid_, var_count_, NC_CHUNKED, chunks), "nc_def_var_chunking(count)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var_deflate(ncid_, var_count_, 1, 1, 4), "nc_def_var_deflate(count)"))
		{
			return false;
		}
		uint32_t fill_u = 0xFFFFFFFFu;
		if (!CheckNcResult(nc_put_att_uint(ncid_, var_count_, "_FillValue", NC_UINT, 1, &fill_u), "nc_put_att_uint(count._FillValue)"))
		{
			return false;
		}

		// グローバル属性: binパラメータ（nc_to_tsv.py での復元用）=================================
		int raw_bin_min = (int)TEMP_HIST_MIN;
		int raw_bin_max = 50;
		if (!CheckNcResult(nc_put_att_int(ncid_, NC_GLOBAL, "raw_bin_min", NC_INT, 1, &raw_bin_min), "nc_put_att_int(global.raw_bin_min)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_int(ncid_, NC_GLOBAL, "raw_bin_max", NC_INT, 1, &raw_bin_max), "nc_put_att_int(global.raw_bin_max)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_float(ncid_, NC_GLOBAL, "raw_bin_width", NC_FLOAT, 1, &bin_res), "nc_put_att_float(global.raw_bin_width)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_int(ncid_, NC_GLOBAL, "output_bin_min", NC_INT, 1, &nTempHistMin_), "nc_put_att_int(global.output_bin_min)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_int(ncid_, NC_GLOBAL, "output_bin_max", NC_INT, 1, &nTempHistMax_), "nc_put_att_int(global.output_bin_max)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_int(ncid_, NC_GLOBAL, "output_bin_width", NC_INT, 1, &nTempHistBin_), "nc_put_att_int(global.output_bin_width)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_int(ncid_, NC_GLOBAL, "count_flag", NC_INT, 1, &nTempHistCntFg_), "nc_put_att_int(global.count_flag)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_att_int(ncid_, NC_GLOBAL, "num_decimals", NC_INT, 1, &nTempHistNumDec_), "nc_put_att_int(global.num_decimals)"))
		{
			return false;
		}

		if (!CheckNcResult(nc_enddef(ncid_), "nc_enddef"))
		{
			return false;
		}

		// 静的データ書込===========================================================================
		if (!CheckNcResult(nc_put_var_int(ncid_, var_area_id_, area_ids_.data()), "nc_put_var_int(area_id)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_var_text(ncid_, var_area_name_, area_names_.data()), "nc_put_var_text(area_name)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_var_int(ncid_, var_land_pixels_, land_pixels_.data()), "nc_put_var_int(land_pixels)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_var_float(ncid_, var_bin_center_, bin_centers_.data()), "nc_put_var_float(bin_center)"))
		{
			return false;
		}

		return true;
	}

	static int64_t ToUnixTime(int y, int m, int d, int h)
	{
		struct tm t = {};
		t.tm_year  = y - 1900;
		t.tm_mon   = m - 1;
		t.tm_mday  = d;
		t.tm_hour  = h;
		t.tm_isdst = 0;
#if defined(_WIN32)
		return (int64_t)_mkgmtime(&t);
#else
		return (int64_t)timegm(&t);
#endif
	}

	std::string             filename_;
	int                     ncid_;
	int                     nAreas_;
	int                     nBins_;
	int                     nTempHistMin_;
	int                     nTempHistMax_;
	int                     nTempHistBin_;
	int                     nTempHistCntFg_;
	int                     nTempHistNumDec_;
	size_t                  buffered_times_;
	size_t                  file_time_offset_;
	bool                    file_initialized_;
	size_t                  buffer_capacity_;
	// 別スレッドでの書出し用（書出し中は、書出しスレッドだけが触る）
	std::vector<int64_t>    write_times_;
	std::vector<uint32_t>   write_count_;
	size_t                  write_steps_ = 0;
	std::thread             thrWrite_;

	std::vector<int32_t>    area_ids_;
	std::vector<char>       area_names_;
	std::vector<int32_t>    land_pixels_;
	std::vector<float>      bin_centers_;
	std::vector<int64_t>    times_;
	std::vector<uint32_t>   count_buffer_;  // [buffered_times × nAreas × nBins]

	int     var_time_;
	int     var_area_id_;
	int     var_area_name_;
	int     var_land_pixels_;
	int     var_bin_center_;
	int     var_count_;
};
