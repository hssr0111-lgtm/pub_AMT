#pragma once
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	装置		:	AMT(Advanced Mesh Temperature）解析システム
//	ファイル名	:	LogStDatNetCDF.h
//	目的		:	CLogNetCDF / CLogStDatNetCDF クラスの定義
//					time × entity の2D NetCDF保存基底クラスと、観測点特化の派生クラス
//	作成		:	2026/04/30	渡辺　裕朗
//	修正		:	2026/05/01	渡辺　裕朗
//	備考		:	バッファリングしながら保存する
//					デフォルトでは毎月の処理後にFlushを想定
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#include <mutex>
#include <vector>
#include <string>
#include <unordered_map>
#include <cstring>
#include <cstdint>
#include <ctime>

extern "C" {
#include <netcdf.h>
}

//---------------------------------------------------------------------------------------------------------------------
// [機能]	NetCDF書込み状態クラス — 最初のエラーと診断済み状態を一元管理する
//			解析計算データには組み込まず、NetCDF出力クラスだけが使用する
//---------------------------------------------------------------------------------------------------------------------
class CNetCDFWriteStatus
{
public:
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [関数]	HasWriteError
	// [機能]	NetCDF書込みエラーの有無を返す
	// [引数]	なし
	// [戻値]	true:エラーあり、false:エラーなし
	// [備考]	状態は変更しない
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	bool HasWriteError() const
	{
		return write_error_;
	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [関数]	GetWriteErrorCode
	// [機能]	最初に発生したNetCDFエラーコードを返す
	// [引数]	なし
	// [戻値]	NetCDFエラーコード。エラーなしの場合はNC_NOERR
	// [備考]	状態は変更しない
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	int GetWriteErrorCode() const
	{
		return error_code_;
	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [関数]	GetWriteErrorOperation
	// [機能]	最初に失敗したNetCDF操作名を返す
	// [引数]	なし
	// [戻値]	操作名文字列。エラーなしの場合は空文字列
	// [備考]	返却ポインタは次の状態リセットまで有効
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	const char* GetWriteErrorOperation() const
	{
		return error_operation_.c_str();
	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [関数]	TakeWriteErrorReport
	// [機能]	未報告の書込みエラーを報告済みに変更する
	// [引数]	なし
	// [戻値]	true:今回が最初の報告、false:エラーなしまたは報告済み
	// [備考]	同一エラーの診断重複を抑止する
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	bool TakeWriteErrorReport()
	{
		if (!write_error_ || error_reported_)
		{
			return false;
		}
		error_reported_ = true;
		return true;
	}

protected:
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [関数]	ResetWriteStatus
	// [機能]	NetCDF書込み状態を初期状態へ戻す
	// [引数]	なし
	// [戻値]	なし
	// [備考]	各出力クラスの明示的Reset末尾からだけ呼ぶ
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	void ResetWriteStatus()
	{
		write_error_		= false;
		error_code_			= NC_NOERR;
		error_operation_.clear();
		error_reported_		= false;
	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [関数]	CheckNcResult
	// [機能]	NetCDF API結果を検査し、最初のエラーだけを保存する
	// [引数]	code		: NetCDF API戻値
	//			operation	: API名と対象変数名
	// [戻値]	true:成功、false:失敗
	// [備考]	既存エラーは後続エラーで上書きしない
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	bool CheckNcResult(int code, const char* operation)
	{
		if (code == NC_NOERR)
		{
			return true;
		}
		if (!write_error_)
		{
			write_error_		= true;
			error_code_			= code;
			error_operation_	= operation ? operation : "";
		}
		return false;
	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [関数]	CloseNcFile
	// [機能]	NetCDFファイルを最大1回closeし、ファイルIDを無効化する
	// [引数]	ncid	: close対象のNetCDFファイルID。呼出後は-1
	// [戻値]	true:既存エラーなしでclose成功、false:既存エラーありまたはclose失敗
	// [備考]	先行エラーはclose結果で上書きしない
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	bool CloseNcFile(int& ncid)
	{
		if (ncid < 0)
		{
			return !write_error_;
		}
		const int closeNcid = ncid;
		ncid = -1;
		CheckNcResult(nc_close(closeNcid), "nc_close");
		return !write_error_;
	}

	// netCDF（HDF5）は同時に1つのスレッドしか使えないので、書出しの間はこのロックを持つ
	static inline std::mutex	s_mtxNetCDF;

private:
	bool		write_error_		= false;
	int			error_code_			= NC_NOERR;
	std::string	error_operation_;
	bool			error_reported_		= false;
};

//---------------------------------------------------------------------------------------------------------------------
// [機能]	CLogNetCDF クラス — time × entity の汎用2D NetCDF保存基底クラス
//			filename_ が空のまま（SetFilenameを呼ばない）場合は全操作が無害にスキップされる
//---------------------------------------------------------------------------------------------------------------------
class CLogNetCDF : public CNetCDFWriteStatus
{
public:
	CLogNetCDF()
		: ncid_(-1),
		  entity_count_(0),
		  buffer_capacity_(744),
		  buffered_times_(0),
		  entity_written_(0),
		  file_time_offset_(0),
		  file_initialized_(false),
		  current_time_index_(-1),
		  fill_value_(-9999.0f),
		  var_time_(-1),
		  var_entity_id_(-1),
		  var_entity_name_(-1)
	{}

	virtual ~CLogNetCDF()	{	Flush();	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	 状態リセット（複数cfg連続実行時の再初期化用）
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	virtual void Reset()
	{
		Flush();
		CloseNcFile(ncid_);

		size_t			old_capacity	= buffer_capacity_;
		float			old_fill		= fill_value_;

		filename_.clear();
		ncid_					= -1;
		entity_count_			= 0;
		entity_written_			= 0;
		buffer_capacity_		= old_capacity;
		buffered_times_			= 0;
		file_time_offset_		= 0;
		file_initialized_		= false;
		current_time_index_		= -1;
		fill_value_				= old_fill;
		times_.clear();
		id_map_.clear();
		ids_.clear();
		names_.clear();
		vars_.clear();
		var_time_				= -1;
		var_entity_id_			= -1;
		var_entity_name_		= -1;
		ClearEntityAttrs();
		ResetWriteStatus();
	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	 現在の出力先ファイル名と一致するか確認
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	bool IsSameFilename(const char* filename) const
	{
		const char* p = filename ? filename : "";
		return filename_ == p;
	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	 保存ファイル名設定（この呼び出しが初期化の起点）
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	void SetFilename(const char* filename)
	{
		const char* p = filename ? filename : "";
		if (!filename_.empty() && filename_ != p)
		{
			Reset();
		}
		filename_ = p;
	}
	const char* GetFileName() const
	{
		return filename_.c_str();
	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	 バッファサイズ設定（時刻スロット数）
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	void SetBufferSize(size_t n)
	{
		buffer_capacity_ = (n > 0) ? n : 1;
	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	 無効値設定
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	void SetFillValue(float v)
	{
		fill_value_ = v;
	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	 エンティティ登録済み判定
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	bool HasEntity(int32_t id) const	{	return id_map_.find(id) != id_map_.end();	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	 エンティティ追加
	// [備考]	IsEntityExtendable()がtrueのクラスは期間途中の追加（観測点の新設）にも対応する。1時刻分の要素数が変わるため、
	//			追加前にバッファ済みデータを書き出す。追加前の時刻は_FillValueとなる
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	bool AddEntity(int32_t id, const char* name)
	{
		if (file_initialized_ && !IsEntityExtendable())	{	return false;	}
		if (buffered_times_ > 0 && !Flush())			{	return false;	}

		ids_.push_back(id);

		char buf[64] = {};
		if (name)
		{
			std::strncpy(buf, name, 63);
		}
		names_.insert(names_.end(), buf, buf + 64);

		id_map_[id]		= ids_.size() - 1;
		entity_count_	= ids_.size();
		return true;
	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	 変数登録（file_initialized_前のみ有効）
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	int AddVariable(const char* name)
	{
		if (file_initialized_)		{	return -1;	}

		Var v;
		v.name	= name;
		v.varid	= -1;
		vars_.push_back(v);
		return (int)vars_.size() - 1;
	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	 変数名からインデックス取得（-1=見つからない）
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	int GetVarIndex(const char* name) const
	{
		for (int i = 0; i < (int)vars_.size(); i++)
		{
			if (vars_[i].name == name)	{	return i;	}
		}
		return -1;
	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	 登録済みエンティティ数を取得
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	int CountEntities() const	{	return (int)entity_count_;	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	 データ書き込み開始、日時情報を設定する
	// [戻値]	バッファ内のタイムインデックス（失敗時 -1）
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	int BeginTime(int y, int m, int d, int h)
	{
		if (HasWriteError())							{	return -1;	}
		if (filename_.empty())								{	return -1;	}
		if (entity_count_ == 0)								{	return -1;	}

		if (buffered_times_ >= buffer_capacity_)
		{
			if (!Flush())	{	return -1;	}
		}

		int64_t t = ToUnixTime(y, m, d, h);
		if (t <= 0)											{	return -1;	}
		if (!times_.empty() && t <= times_.back())			{	return -1;	}

		times_.push_back(t);
		int ret_idx			= (int)buffered_times_;			// Flush後のリセットより前に退避
		current_time_index_	= ret_idx;
		buffered_times_++;

		for (auto& v : vars_)
		{
			v.buffer.insert(v.buffer.end(), entity_count_, fill_value_);
		}

		return ret_idx;
	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	 データ値設定（エンティティインデックス指定）
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	bool SetValue(int varIdx, size_t entityIdx, float value)
	{
		if (HasWriteError())							{	return false;	}
		if (filename_.empty())								{	return true;	}
		if (varIdx < 0 || varIdx >= (int)vars_.size())		{	return false;	}
		if (entityIdx >= entity_count_)						{	return false;	}
		if (current_time_index_ < 0)						{	return false;	}

		size_t idx = (size_t)current_time_index_ * entity_count_ + entityIdx;
		if (idx >= vars_[varIdx].buffer.size())				{	return false;	}

		vars_[varIdx].buffer[idx] = value;
		return true;
	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	 データ値設定（エンティティID指定）
	// [備考]	存在しないIDはfill_valueのまま無視する（月による観測点出現/消滅に対応）
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	bool SetValueById(int varIdx, int32_t id, float value)
	{
		if (HasWriteError())		{	return false;	}
		if (filename_.empty())		{	return true;	}
		auto it = id_map_.find(id);
		if (it == id_map_.end())	{	return true;	}	// 未登録IDは無視（エラーではない）
		return SetValue(varIdx, it->second, value);
	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	 バッファをファイルへ書き出し
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	bool Flush()
	{
		if (HasWriteError())		{	return false;	}
		if (filename_.empty())		{	return true;	}
		if (buffered_times_ == 0)	{	return true;	}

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

			file_initialized_	= true;
			file_time_offset_	= 0;
		}
		else
		{
			ncid_ = -1;
			if (!CheckNcResult(nc_open(filename_.c_str(), NC_WRITE, &ncid_), "nc_open"))
			{
				ncid_ = -1;
				return false;
			}
			// 前回書込み以降に追加されたエンティティの属性を追記-----------------------------------
			if (!WriteEntityStatic())
			{
				CloseNcFile(ncid_);
				return false;
			}
		}

		// time書き込み ==========================================================================
		{
			size_t start[1] = { file_time_offset_ };
			size_t count[1] = { buffered_times_ };
			if (!CheckNcResult(nc_put_vara_longlong(ncid_, var_time_, start, count, (const long long*)times_.data()), "nc_put_vara_longlong(time)"))
			{
				CloseNcFile(ncid_);
				return false;
			}
		}

		// 各変数書き込み ========================================================================
		for (auto& v : vars_)
		{
			size_t start[2] = { file_time_offset_, 0 };
			size_t count[2] = { buffered_times_, entity_count_ };
			std::string operation = "nc_put_vara_float(" + v.name + ")";
			if (!CheckNcResult(nc_put_vara_float(ncid_, v.varid, start, count, v.buffer.data()), operation.c_str()))
			{
				CloseNcFile(ncid_);
				return false;
			}
		}

		if (!CloseNcFile(ncid_))
		{
			return false;
		}

		file_time_offset_	+= buffered_times_;
		buffered_times_		= 0;
		current_time_index_	= -1;
		times_.clear();
		for (auto& v : vars_)
		{
			v.buffer.clear();
		}

		return true;
	}

protected:
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	 派生クラスがエンティティ固有属性のNetCDF変数を定義する（nc_enddef前）
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	virtual bool DefineEntityAttrs(int ncid, int dim_entity)	{	return true;	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	 派生クラスがエンティティ固有属性の値を書き込む（nc_enddef後）
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	virtual bool WriteEntityAttrs(int ncid, size_t nStart, size_t nCount)	{	return true;	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	 ファイル作成後のエンティティ追加を許可するか（trueでentity次元を可変長にする）
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	virtual bool IsEntityExtendable() const						{	return false;	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	 派生クラスが保持する属性バッファをクリアする
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	virtual void ClearEntityAttrs()								{}

	std::vector<int32_t>						ids_;			// エンティティID列
	std::vector<char>							names_;			// エンティティ名 [entity × 64]
	size_t										entity_count_;

	struct Var
	{
		std::string					name;
		std::vector<float>			buffer;
		int							varid;
	};
	std::vector<Var>							vars_;

private:
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	 NetCDFファイル定義（初回Flush時に呼ばれる）
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	bool DefineFile()
	{
		int dim_time, dim_entity, dim_name_len;
		if (!CheckNcResult(nc_def_dim(ncid_, "time", NC_UNLIMITED, &dim_time), "nc_def_dim(time)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_dim(ncid_, "entity", IsEntityExtendable() ? NC_UNLIMITED : entity_count_, &dim_entity), "nc_def_dim(entity)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_dim(ncid_, "name_strlen", 64, &dim_name_len), "nc_def_dim(name_strlen)"))
		{
			return false;
		}

		// time ===================================================================================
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

		// entity 共通 ===========================================================================
		if (!CheckNcResult(nc_def_var(ncid_, "entity_id", NC_INT, 1, &dim_entity, &var_entity_id_), "nc_def_var(entity_id)"))
		{
			return false;
		}
		int dims_name[2] = { dim_entity, dim_name_len };
		if (!CheckNcResult(nc_def_var(ncid_, "entity_name", NC_CHAR, 2, dims_name, &var_entity_name_), "nc_def_var(entity_name)"))
		{
			return false;
		}

		// 派生クラスのエンティティ固有属性定義 =================================================
		if (!DefineEntityAttrs(ncid_, dim_entity))	{	return false;	}

		// data vars ==============================================================================
		int dims[2] = { dim_time, dim_entity };
		for (auto& v : vars_)
		{
			std::string operation = "nc_def_var(" + v.name + ")";
			if (!CheckNcResult(nc_def_var(ncid_, v.name.c_str(), NC_FLOAT, 2, dims, &v.varid), operation.c_str()))
			{
				return false;
			}

			size_t chunks[2] = { buffer_capacity_, entity_count_ };
			operation = "nc_def_var_chunking(" + v.name + ")";
			if (!CheckNcResult(nc_def_var_chunking(ncid_, v.varid, NC_CHUNKED, chunks), operation.c_str()))
			{
				return false;
			}
			operation = "nc_def_var_deflate(" + v.name + ")";
			if (!CheckNcResult(nc_def_var_deflate(ncid_, v.varid, 1, 1, 4), operation.c_str()))
			{
				return false;
			}
			operation = "nc_put_att_float(" + v.name + "._FillValue)";
			if (!CheckNcResult(nc_put_att_float(ncid_, v.varid, "_FillValue", NC_FLOAT, 1, &fill_value_), operation.c_str()))
			{
				return false;
			}
		}

		if (!CheckNcResult(nc_enddef(ncid_), "nc_enddef"))
		{
			return false;
		}

		// entity 静的データ書き込み =============================================================
		entity_written_	= 0;
		return WriteEntityStatic();
	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	 未書込みエンティティの静的データ（ID・名称・固有属性）を書き込む
	// [戻値]	true:成功（対象なしを含む）、false:失敗
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	bool WriteEntityStatic()
	{
		if (entity_written_ >= entity_count_)	{	return true;	}

		const size_t	nStart		= entity_written_;
		const size_t	nCount		= entity_count_ - entity_written_;
		const size_t	start[2]	= { nStart, 0 };
		const size_t	count[2]	= { nCount, 64 };
		if (!CheckNcResult(nc_put_vara_int(ncid_, var_entity_id_, start, count, ids_.data() + nStart), "nc_put_vara_int(entity_id)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_vara_text(ncid_, var_entity_name_, start, count, names_.data() + nStart * 64), "nc_put_vara_text(entity_name)"))
		{
			return false;
		}
		// 派生クラスのエンティティ固有属性書き込み ---------------------------------------------
		if (!WriteEntityAttrs(ncid_, nStart, nCount))	{	return false;	}

		entity_written_	= entity_count_;
		return true;
	}

	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	 UNIX時間変換（UTC）
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	static int64_t ToUnixTime(int y, int m, int d, int h)
	{
		struct tm t{};
		t.tm_year	= y - 1900;
		t.tm_mon	= m - 1;
		t.tm_mday	= d;
		t.tm_hour	= h;
		t.tm_isdst	= 0;
#if defined(_WIN32)
		return (int64_t)_mkgmtime(&t);
#else
		return (int64_t)timegm(&t);
#endif
	}

	std::string									filename_;
	int											ncid_;
	size_t										buffer_capacity_;
	size_t										buffered_times_;
	size_t										entity_written_;
	size_t										file_time_offset_;
	bool										file_initialized_;
	int											current_time_index_;
	float										fill_value_;
	std::vector<int64_t>						times_;
	std::unordered_map<int32_t, size_t>			id_map_;
	int											var_time_;
	int											var_entity_id_;
	int											var_entity_name_;
};

//---------------------------------------------------------------------------------------------------------------------
// [機能]	CLogStDatNetCDF クラス — 観測点（station）特化の派生クラス
//---------------------------------------------------------------------------------------------------------------------
class CLogStDatNetCDF : public CLogNetCDF
{
public:
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	// [機能]	 観測点追加（AddEntityのラッパ＋座標属性を保持）
	//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	bool AddStation(
		int32_t		stidx,
		const char*	name,
		float		lat,
		float		lon,
		float		alt,
		int32_t		mesh_x,
		int32_t		mesh_y,
		float		alt_mesh)
	{
		if (!AddEntity(stidx, name))	{	return false;	}
		lat_.push_back(lat);
		lon_.push_back(lon);
		alt_.push_back(alt);
		mesh_x_.push_back(mesh_x);
		mesh_y_.push_back(mesh_y);
		alt_mesh_.push_back(alt_mesh);
		return true;
	}

protected:
	bool IsEntityExtendable() const override	{	return true;	}	// 月替わりの観測点新設に対応

	void ClearEntityAttrs() override
	{
		lat_.clear();
		lon_.clear();
		alt_.clear();
		mesh_x_.clear();
		mesh_y_.clear();
		alt_mesh_.clear();
		var_lat_		= -1;
		var_lon_		= -1;
		var_alt_		= -1;
		var_mesh_x_		= -1;
		var_mesh_y_		= -1;
		var_alt_mesh_	= -1;
	}

	bool DefineEntityAttrs(int ncid, int dim_entity) override
	{
		if (!CheckNcResult(nc_def_var(ncid, "lat", NC_FLOAT, 1, &dim_entity, &var_lat_), "nc_def_var(lat)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var(ncid, "lon", NC_FLOAT, 1, &dim_entity, &var_lon_), "nc_def_var(lon)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var(ncid, "alt", NC_FLOAT, 1, &dim_entity, &var_alt_), "nc_def_var(alt)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var(ncid, "mesh_x", NC_INT, 1, &dim_entity, &var_mesh_x_), "nc_def_var(mesh_x)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var(ncid, "mesh_y", NC_INT, 1, &dim_entity, &var_mesh_y_), "nc_def_var(mesh_y)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_def_var(ncid, "alt_mesh", NC_FLOAT, 1, &dim_entity, &var_alt_mesh_), "nc_def_var(alt_mesh)"))
		{
			return false;
		}
		return true;
	}

	bool WriteEntityAttrs(int ncid, size_t nStart, size_t nCount) override
	{
		if (!CheckNcResult(nc_put_vara_float(ncid, var_lat_, &nStart, &nCount, lat_.data() + nStart), "nc_put_vara_float(lat)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_vara_float(ncid, var_lon_, &nStart, &nCount, lon_.data() + nStart), "nc_put_vara_float(lon)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_vara_float(ncid, var_alt_, &nStart, &nCount, alt_.data() + nStart), "nc_put_vara_float(alt)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_vara_int(ncid, var_mesh_x_, &nStart, &nCount, mesh_x_.data() + nStart), "nc_put_vara_int(mesh_x)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_vara_int(ncid, var_mesh_y_, &nStart, &nCount, mesh_y_.data() + nStart), "nc_put_vara_int(mesh_y)"))
		{
			return false;
		}
		if (!CheckNcResult(nc_put_vara_float(ncid, var_alt_mesh_, &nStart, &nCount, alt_mesh_.data() + nStart), "nc_put_vara_float(alt_mesh)"))
		{
			return false;
		}
		return true;
	}

private:
	std::vector<float>		lat_;
	std::vector<float>		lon_;
	std::vector<float>		alt_;
	std::vector<int32_t>	mesh_x_;
	std::vector<int32_t>	mesh_y_;
	std::vector<float>		alt_mesh_;
	int						var_lat_		= -1;
	int						var_lon_		= -1;
	int						var_alt_		= -1;
	int						var_mesh_x_		= -1;
	int						var_mesh_y_		= -1;
	int						var_alt_mesh_	= -1;
};
