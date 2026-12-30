//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	装置		:	AMT(Advanced Mesh Temperature）解析システム
//	ファイル名	:	amt.cpp
//	目的		:	AMT実行制御部分
//	作成		:	2026/03/19	渡辺　裕朗
//=====================================================================================================================
//	謝辞		:	一緒に開発してくれたClaude AI Agentに多大の感謝を
//					年単位のブランクのあるロートルプログラマに短期間で最新技術の指南
//					データ構造／実装方法など意見をぶつけ合うこともありましたが
//					これまで一緒に開発したパートナで最良の相棒です
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#include <immintrin.h> // AVX-512
#include <gdal_priv.h>
#include <ogrsf_frmts.h> // OGR vector output用
#include <cpl_conv.h>
#include <cpl_string.h>
#include <ogr_srs_api.h>	// OSRSetPROJSearchPaths
#ifndef _WIN32
#include <unistd.h>	// readlink
#endif

#pragma warning(disable : 4996) // fopen warning停止
#pragma clang diagnostic ignored "-Wunused-value"

#include "HsCommon.h"	  // 共通クラス関連
#include "AMTCore.h"	  // AMT共通構造体・定数・関数宣言（TOUT_PROV_*定義含む）
#include "WriteGeoTIFF.h" // GeoTIFF出力関連
#include "WriteGRD.h"	  // AMeDAS分析における独自バイナリフォーマット
#include "TMD.h"		  // 時間ログ記録用ライブラリ

// nAnalOptFlow==3（3点中心差分フロー）の有効化スイッチ（散在していた「&& false」を集約、P3-5、レビュー5-B-4）
// 評価上2点法が優勢のため現在は 0（無効）。有効化する場合は 1 にし、
// nShtTempSlots>=3（PARALLEL_SLICES>=2）を保証したうえで step>=2 から適用されることに注意
#define ENABLE_3POINT_FLOW	0

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitAppConfig
// [機能]	現在のdefine値と同等のデフォルト値をセット
// [引数]	CFG	: 格納先（ConfigCore/ConfigRun を各 Init で初期化）
// [戻値]	なし
// [備考]	なし
// [作成]	2026/03/22	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void InitAppConfig(AppConfig& CFG)
{
	// ConfigCore/ConfigRun の既定値は各 Init 関数に一元化（GRDタグ既定は InitConfigCore へ移設、3-3）
	memset(&CFG, 0, sizeof(AppConfig));
	InitConfigCore(CFG.C);
	InitConfigRun(CFG.R);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	PrintCFG
// [機能]	AppConfigの内容を出力
// [引数]	CFG	: 対象
// [戻値]	なし
// [備考]	なし
// [作成]	2026/03/22	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void PrintCFG(const AppConfig& CFG)
{
	if (CFG.C.log.nOutLog_Comment > 0)
	{
		PRINTF("szDemPath\t:%s\n",			CFG.C.path.szDemPath);
		PRINTF("szTerrainDemPath\t:%s\n",	CFG.C.path.szTerrainDemPath);
		PRINTF("szResultPath\t:%s\n",		CFG.C.path.szResultPath);
		PRINTF("szFileKey\t:%s\n",			CFG.C.path.szFileKey);
		PRINTF("szStatFileKey\t:%s\n",		CFG.C.path.szStatFileKey);
		PRINTF("szAMeDASPath\t:%s\n",		CFG.C.path.szAMeDASPath);
		// [RUN] 実行範囲制御設定
		PRINTF("nRunMode\t:%d\n",			CFG.R.nRunMode);			// RunMode enum（mode3=旧COMPARE欠番）
		PRINTF("nStartYear\t:%d\n",			CFG.R.nStartYear);
		PRINTF("nStartMonth\t:%d\n",		CFG.R.nStartMonth);
		PRINTF("nStartDay\t:%d\n",			CFG.R.nStartDay);
		PRINTF("nStartHour\t:%d\n",			CFG.R.nStartHour);
		PRINTF("nRunCount\t:%d\n",		CFG.R.nRunCount);
		PRINTF("nRunDays\t:%d\n",			CFG.R.nRunDays);
		PRINTF("nYearStart\t:%d\n",			CFG.R.nYearStart);
		PRINTF("nYearEnd\t:%d\n",			CFG.R.nYearEnd);
		PRINTF("nTargetMonths\t:%d\n",		CFG.R.nTargetMonths);
		if (CFG.R.nTargetMonths > 0)
		{
			PRINTF("nTargetMonthList(%d)\t:[", CFG.R.nTargetMonths);
			for (int i = 0; i < CFG.R.nTargetMonths; i++)
			{
				PRINTF("%d%s", CFG.R.nTargetMonthList[i], i < CFG.R.nTargetMonths - 1 ? "," : "]\n");
			}
		}
		if (CFG.R.nTargetDays > 0)
		{
			PRINTF("nTargetDayList(%d)\t:[", CFG.R.nTargetDays);
			for (int i = 0; i < CFG.R.nTargetDays; i++)
			{
				PRINTF("%d%s", CFG.R.nTargetDayList[i], i < CFG.R.nTargetDays - 1 ? "," : "]\n");
			}
		}
		if (CFG.R.nTargetHours > 0)
		{
			PRINTF("nTargetHourList(%d)\t:[", CFG.R.nTargetHours);
			for (int i = 0; i < CFG.R.nTargetHours; i++)
			{
				PRINTF("%d%s", CFG.R.nTargetHourList[i], i < CFG.R.nTargetHours - 1 ? "," : "]\n");
			}
		}
		PRINTF("nParallelSlices\t:%d\n",	CFG.C.exec.nParallelSlices);		// 複数時刻同時計算のスライス数（0または1で無効、2以上で有効）
		PRINTF("nNbrFloatMode\t:%d\n",		CFG.C.exec.nNbrFloatMode); 		// 近傍点関連をfloatで処理するモード（0:すべて整数、1:SRCのみfloat、2:Wのみfloat、3：全てfloat）
		PRINTF("nAltWCache\t:%d\n",			CFG.C.exec.nAltWCache);			// pNbrAltW/pNbrAltWF時刻帯キャッシュ（0:無効、1:有効）
		// [AREA_CONFIG] エリア依存補正
		PRINTF("nTerrainCorr\t:%d\n",		CFG.C.terrain.nTerrainCorr);		// 地形補正（0:無効、1:値補正、2:重み補正）
		PRINTF("fTerrainCorrClip\t:%.3f\n",	CFG.C.terrain.fTerrainCorrClip);	// 地形補正項クリップ幅[℃]（0以下で無効）
		PRINTF("fTerrainCorrCoastMin\t:%.1f\n", CFG.C.terrain.fTerrainCorrCoastMin);	// 地形補正適用最小海岸距離[m]（0以下で無効）
		PRINTF("terrain 季節境界: 春=%d月 夏=%d月 秋=%d月\n",
			   CFG.C.terrain.terrain_spring_month, CFG.C.terrain.terrain_summer_month, CFG.C.terrain.terrain_autumn_month);
		if (CFG.C.terrain.terrain_n_bands > 1)
		{
			PRINTF("terrain 時刻帯: %d帯 (閾値: %d/%d/%d/%d時)\n",
				   CFG.C.terrain.terrain_n_bands,
				   CFG.C.terrain.terrain_hour_th[0], CFG.C.terrain.terrain_hour_th[1],
				   CFG.C.terrain.terrain_hour_th[2], CFG.C.terrain.terrain_hour_th[3]);
		}
		for (int t = 0; t < CFG.C.terrain.terrain_n_bands; t++)
		{
			PRINTF("terrain_corr[時間帯%d]: 冬=%+.5f 春=%+.5f 夏=%+.5f 秋=%+.5f\n",
				   t,
				   CFG.C.terrain.terrain_corr_table[0][t], CFG.C.terrain.terrain_corr_table[1][t],
				   CFG.C.terrain.terrain_corr_table[2][t], CFG.C.terrain.terrain_corr_table[3][t]);
		}
		// [EXT_ANAL] 解析内容設定
		PRINTF("nAnalAreaStat\t:%d\n",		CFG.C.anal.nAnalAreaStat); 		// エリア統計分析、0:無効、1:有効
		PRINTF("nAnalAreaHist\t:%d\n",		CFG.C.anal.nAnalAreaHist); 		// エリアヒストグラム分析、0:無効、1:有効
		PRINTF("nAnalProb\t:%d\n",			CFG.C.anal.nAnalProb); 			// 閾値気温確率分析、0:無効、1:閾値以下、2:閾値以上、3:両方
		PRINTF("nAnalCentroid\t:%d\n",		CFG.C.anal.nAnalCentroid); 		// 気温境界面重心分析、0:無効、1:有効
		PRINTF("nAnalOptFlow\t:%d\n",		CFG.C.anal.nAnalOptFlow); 		// オプティカルフロー、0:なし、1：勾配法ベクトル解、2:Horn-Schunck法
		// [INTERP]
		PRINTF("nInterpMethod\t:%d\n",	CFG.C.interp.nInterpMethod);	// 気温補間方法
		PRINTF("fCoastL\t:%f\n",			CFG.C.interp.fCoastL);
		PRINTF("fIdwPower\t:%f\n",			CFG.C.interp.fIdwPower);
		PRINTF("fRbfSigma\t:%f\n",			CFG.C.interp.fRbfSigma);
		PRINTF("fBarnesKappaFac\t:%f\n",	CFG.C.interp.fBarnesKappaFac);
		PRINTF("fBarnesGamma\t:%f\n",		CFG.C.interp.fBarnesGamma);
		// [OUTPUT]
		PRINTF("nOutLog_Debug\t:%d\n", 			CFG.C.log.nOutLog_Debug);				// デバッグレベルの出力
		PRINTF("nOutLog_Comment\t:%d\n",			CFG.C.log.nOutLog_Comment);			// コメントレベルの出力
		PRINTF("nOutLog_Time\t:%d\n",		CFG.C.log.nOutLog_Time);		// 実行時間表示
		PRINTF("nOutLog_KeyTime\t:%d\n",		CFG.C.log.nOutLog_KeyTime);		// 数値評価結果表示
		PRINTF("nOutLog_StDat\t:%d\n",		CFG.C.log.nOutLog_StDat);		// 観測点別気温ログNetCDF出力（0:無効、1:有効）
		// [OUTPUT_VECTOR] ベクトル解析設定
		PRINTF("nOutGPKG_Flow\t:%d\n",	CFG.C.gpkg.nOutGPKG_Flow);		// フロー解析結果（Vector）出力（0:無効、1:有効）
		PRINTF("nCfgGPKG_Thinning\t:%d\n",		CFG.C.gpkg.nCfgGPKG_Thinning);		// GPKG時間間引き率
		PRINTF("nCfgGPKG_ThinningXY\t:%d\n",		CFG.C.gpkg.nCfgGPKG_ThinningXY);		// GPKG空間間引き率（GeoTIFF空間間引きは[OUTPUT_GEOTIFF]で表示）
		// [OUTPUT_GEOTIFF]	GeoTIFF出力設定
		PRINTF("nOutGeoTIFF_Base\t:%d\n",	CFG.C.geotiff.nOutGeoTIFF_Base);		// 陸マスクなど確認用
		PRINTF("nOutGeoTIFF_Temp\t:%d\n",	CFG.C.geotiff.nOutGeoTIFF_Temp);	// 気温解析結果GeoTIFF（0:無効、1:有効）
		PRINTF("nOutGeoTIFF_Flow\t:%d\n",	CFG.C.geotiff.nOutGeoTIFF_Flow);	// フロー解析結果GeoTIFF（0:無効、1:有効）
		PRINTF("nOutGeoTIFF_Prob\t:%d\n",	CFG.C.geotiff.nOutGeoTIFF_Prob);		// 気温閾値確率分析結果GeoTIFF出力
		PRINTF("nOutGeoTIFF_Cont\t:%d\n",	CFG.C.geotiff.nOutGeoTIFF_Cont);		// 気温境界面マスクGeoTIFF出力
		PRINTF("nCfgGeoTIFF_Thinning\t:%d\n",	CFG.C.geotiff.nCfgGeoTIFF_Thinning);	// GeoTIFF時間間引きステップ
		PRINTF("nCfgGeoTIFF_ThinningXY\t:%d\n",		CFG.C.geotiff.nCfgGeoTIFF_ThinningXY);		// GeoTIFF空間間引き率
		// [OUTPUT_PNG]	PNG出力設定
		PRINTF("nOutPNG_Temp\t:%d\n",		CFG.C.png.nOutPNG_Temp);			// 気温分布PNG出力（0:無効、1:有効）
		PRINTF("nCfgPNG_TempMin\t:%+d\n",		CFG.C.png.nCfgPNG_TempMin);		// 気温PNG画像最低気温
		PRINTF("nCfgPNG_TempMax\t:%+d\n",		CFG.C.png.nCfgPNG_TempMax);		// 気温PNG画像最高気温
		PRINTF("nOutPNG_Prob\t:%d\n",		CFG.C.png.nOutPNG_Prob);			// 気温閾値確率分析結果画像出力
		PRINTF("nOutPNG_Cont\t:%d\n",		CFG.C.png.nOutPNG_Cont);			// 気温境界面等高線PNG出力
		PRINTF("nCfgPNG_Engine\t:%d\n",		CFG.C.png.nCfgPNG_Engine);		// PNG出力エンジン（0:libpng、1:並列zlib）
		// [OUTPUT_GRD] バイナリファイル出力関連設定
		PRINTF("nOutGRD\t:%d\n",			CFG.C.grd.nOutGRD);			// GRDバイナリ出力
		PRINTF("nCfgGRD_Thinning\t:%d\n",		CFG.C.grd.nCfgGRD_Thinning);		// GRD時間間引き率
		PRINTF("nGrdChNum\t:%d\n", CFG.C.grd.nGrdChNum);
		for (int i = 0; i < CFG.C.grd.nGrdChNum; i++)
		{
			PRINTF("szGrdChTags[%d]\t:%s\n", i, CFG.C.grd.szGrdChTags[i]);
		}
		// [TEMP_STAT] 気温統計情報出力設定
		PRINTF("nTempStatOutHour\t:%d\n",	CFG.C.tempStat.nTempStatOutHour);	// hourly出力（0=無効、1=有効）
		PRINTF("nTempStatOutDay\t:%d\n",	CFG.C.tempStat.nTempStatOutDay);		// daily出力（0=無効、1=有効）
		PRINTF("nTempStatOutMth\t:%d\n",	CFG.C.tempStat.nTempStatOutMth);		// monthly出力（0=無効、1=有効）
		PRINTF("nTempStatOutAll\t:%d\n",	CFG.C.tempStat.nTempStatOutAll);		// total出力（0=無効、1=有効）	// [THRESHOLD]
		PRINTF("nTempStatNumDec\t:%d\n",	CFG.C.tempStat.nTempStatNumDec);		// 小数点以下桁数

		// [TEMP_HIST] 気温ヒストグラム出力設定
		PRINTF("nTempHistMin\t:%d\n",		CFG.C.tempHist.nTempHistMin);		// 出力BIN最低気温[℃]
		PRINTF("nTempHistMax\t:%d\n",		CFG.C.tempHist.nTempHistMax);		// 出力BIN最高気温[℃]
		PRINTF("nTempHistBin\t:%d\n",		CFG.C.tempHist.nTempHistBin);		// 出力BIN幅[℃]
		PRINTF("nTempHistOutHour\t:%d\n",	CFG.C.tempHist.nTempHistOutHour);	// hourly出力有効
		PRINTF("nTempHistOutDay\t:%d\n",	CFG.C.tempHist.nTempHistOutDay);		// daily出力有効
		PRINTF("nTempHistOutMth\t:%d\n",	CFG.C.tempHist.nTempHistOutMth);		// monthly出力有効
		PRINTF("nTempHistOutAll\t:%d\n",	CFG.C.tempHist.nTempHistOutAll);		// total出力有効
		PRINTF("nTempHistNumDec\t:%d\n",	CFG.C.tempHist.nTempHistNumDec);		// 小数点以下桁数
		PRINTF("nTempHistCntFg\t:%d\n",		CFG.C.tempHist.nTempHistCntFg);		// ピクセルカウント出力有効

		// [THRESHOLD_HIST] 気温閾値ヒストグラム出力設定
		PRINTF("nThrCntFg\t:%d\n",			CFG.C.thrOut.nThrCntFg);			// ピクセル数ブロック出力（0=無効、1=有効）
		PRINTF("nThrNumDec\t:%d\n",			CFG.C.thrOut.nThrNumDec);			// 率小数点以下桁数（1 or 2）
		PRINTF("nThrHourOut\t:%d\n",		CFG.C.thrOut.nThrHourOut);			// 時別出力（0=無効、1=有効）
		PRINTF("nThrLoOut\t:%d\n",			CFG.C.thrOut.nThrLoOut);			// 月別T<閾値出力（0=無効、1=有効）
		PRINTF("nThrHiOut\t:%d\n",			CFG.C.thrOut.nThrHiOut);			// 月別T≥閾値出力（0=無効、1=有効）

		// [THRESHOLD] 気温境界閾値情報
		PRINTF("nCntThresholds\t:%d\n",		CFG.C.threshold.nCntThresholds);
		for (int i = 0; i < CFG.C.threshold.nCntThresholds; i++)
		{
			PRINTF("nvThresholds[%d]\t:%d\n", i, CFG.C.threshold.nvThresholds[i]);
		}

		// [AREA] エリア別統計集計
		PRINTF("nAreas\t:%d\n", CFG.C.area.nAreas);
		for (int i = 0; i < CFG.C.area.nAreas; i++)
		{
			if (CFG.C.area.areaDefs[i].nType == 0)
			{
				PRINTF("area[%d]\t:%s (%.2f-%.2f N, %.2f-%.2f E)\n",
						i, CFG.C.area.areaDefs[i].szName,
						CFG.C.area.areaDefs[i].lat_s, CFG.C.area.areaDefs[i].lat_n,
						CFG.C.area.areaDefs[i].lon_w, CFG.C.area.areaDefs[i].lon_e);
			}
			else
			{
				PRINTF("area[%d]\t:%s(%s,%s,%s)\n",
						i, CFG.C.area.areaDefs[i].szName,
						CFG.C.area.areaDefs[i].szShpPath, CFG.C.area.areaDefs[i].szFieldName,
						CFG.C.area.areaDefs[i].szFieldValue
				);
			}
		}

		// [POI_CENTROID] POI別境界面重心追跡
		PRINTF("nPOIs\t:%d\n", CFG.C.poi.nPOIs);
		PRINTF("nPoiSearchR\t:%d\n", CFG.C.poi.nPoiSearchR);
		for (int i = 0; i < CFG.C.poi.nPOIs; i++)
		{
			PRINTF("POI[%d]\t:%s (%.2f N, %.2f E)\n",
				i, CFG.C.poi.poiDefs[i].szName,
				CFG.C.poi.poiDefs[i].dLat, CFG.C.poi.poiDefs[i].dLon);
		}

		// [LAPSE] 高度補正テーブル [緯度帯5][季節4]
		PRINTF("lapse 季節境界: 春=%d月 夏=%d月 秋=%d月\n",
				CFG.C.lapse.lapse_spring_month, CFG.C.lapse.lapse_summer_month, CFG.C.lapse.lapse_autumn_month);
		PRINTF("lapse EST_MODE: %d (0=TABLE,1=MONTH,2=HOUR)\n", CFG.C.lapse.nLapseEstMode);
		PRINTF("lapse 緯度境界: %.1f / %.1f / %.1f / %.1f\n",
				CFG.C.lapse.lapse_lat_zone[0], CFG.C.lapse.lapse_lat_zone[1],
				CFG.C.lapse.lapse_lat_zone[2], CFG.C.lapse.lapse_lat_zone[3]);
		if (CFG.C.lapse.lapse_n_bands > 1)
		{
			PRINTF("lapse 時刻帯: %d帯 (閾値: %d/%d/%d/%d時)\n",
					CFG.C.lapse.lapse_n_bands,
					CFG.C.lapse.lapse_hour_th[0], CFG.C.lapse.lapse_hour_th[1],
					CFG.C.lapse.lapse_hour_th[2], CFG.C.lapse.lapse_hour_th[3]);
		}
		PRINTF("lapse_rate_table[zone][season][band] (band=0表示):\n");
		for (int lb = 0; lb < 5; lb++)
		{
			float	lo	= (lb == 0) ? -99.0f : CFG.C.lapse.lapse_lat_zone[lb - 1];
			float	hi	= (lb < 4) ? CFG.C.lapse.lapse_lat_zone[lb] : 999.0f;
			if (lo >= 900.0f)
			{
				break; // 無効ゾーンはスキップ
			}
			for (int t=0; t<CFG.C.lapse.lapse_n_bands; t++)
			{
				PRINTF("  ゾーン%d(%.1f-%.1f°N),時間帯%d: 冬=%+.4f 春=%+.4f 夏=%+.4f 秋=%+.4f\n",
						lb + 1, lo, hi, t,
						CFG.C.lapse.lapse_rate_table[lb][0][t], CFG.C.lapse.lapse_rate_table[lb][1][t],
						CFG.C.lapse.lapse_rate_table[lb][2][t], CFG.C.lapse.lapse_rate_table[lb][3][t]);
			}
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	SetStNbrEvalFixedConfig
// [機能]	ST_NBR_EVAL用に出力・並列設定を固定する
// [引数]	CFG		: 動作定義
// [戻値]	なし
// [備考]	ST_NBR_DUMPのみを主出力とするため、cfgの出力指定に依存させない
// [作成]	2026/05/05	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void SetStNbrEvalFixedConfig(AppConfig& CFG)
{
	if (CFG.R.nRunMode != RUN_MODE_ST_NBR_EVAL)		{	return;	}

	CFG.C.exec.nParallelSlices		= 1;
	CFG.C.anal.nAnalProb			= 0;
	CFG.C.anal.nAnalCentroid			= 0;
	CFG.C.anal.nAnalAreaStat			= 0;
	CFG.C.anal.nAnalAreaHist			= 0;
	CFG.C.anal.nAnalOptFlow			= 0;
	CFG.C.anal.nProbAnnual			= 0;
	CFG.C.threshold.nCntThresholds		= 0;
	CFG.C.area.nAreas				= 0;
	CFG.C.log.nOutLog_Time			= 0;
	CFG.C.log.nOutLog_KeyTime			= 0;
	CFG.C.log.nOutLog_StDat			= 0;
	CFG.C.gpkg.nOutGPKG_Flow		= 0;
	CFG.C.geotiff.nOutGeoTIFF_Base		= 0;
	CFG.C.geotiff.nOutGeoTIFF_Temp	= 0;
	CFG.C.geotiff.nOutGeoTIFF_Flow	= 0;
	CFG.C.geotiff.nOutGeoTIFF_Prob		= 0;
	CFG.C.geotiff.nOutGeoTIFF_Cont		= 0;
	CFG.C.png.nOutPNG_Temp			= 0;
	CFG.C.png.nOutPNG_Prob			= 0;
	CFG.C.png.nOutPNG_Cont			= 0;
	CFG.C.grd.nOutGRD			= 0;
	CFG.C.tempStat.nTempStatOutHour		= 0;
	CFG.C.tempStat.nTempStatOutDay		= 0;
	CFG.C.tempStat.nTempStatOutMth		= 0;
	CFG.C.tempStat.nTempStatOutAll		= 0;
	CFG.C.tempHist.nTempHistOutHour		= 0;
	CFG.C.tempHist.nTempHistOutDay		= 0;
	CFG.C.tempHist.nTempHistOutMth		= 0;
	CFG.C.tempHist.nTempHistOutAll		= 0;
	CFG.C.thrOut.nThrHourOut			= 0;
	CFG.C.thrOut.nThrLoOut				= 0;
	CFG.C.thrOut.nThrHiOut				= 0;
	CFG.C.log.nStNbrDumpCount		= 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	ApplyRunModeFixedConfig
// [機能]	RunMode別の固定設定を適用（設定確定の単一窓口）。補助モードの解析/出力抑止、
//			CONTINUOUSのMONTH_OUT無効化、ST_NBR_EVAL固定を行う
// [引数]	CFG	: 実行設定（AppConfig、確定値を上書き）
// [戻値]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void ApplyRunModeFixedConfig(AppConfig& CFG)
{
	// 補助モード（ValueSurvey/EvalInterp/OptimParams/AreaChar/StNbrEval）:
	// 解析系機能を無効化（時間ループ系の解析・出力を行わない）
	// ※ mode3（COMPARE）は VER.0.4.6.413 で廃止（EVAL_INTERP/OPTIM_PARAMS に統合）
	if (IsAuxiliaryRunMode(CFG.R.nRunMode))
	{
		CFG.C.anal.nAnalProb		= 0;	// 閾値気温確率分析
		CFG.C.anal.nAnalCentroid		= 0;	// 気温境界面重心分析
		CFG.C.anal.nAnalAreaStat		= 0;	// エリア統計分析
		CFG.C.anal.nAnalAreaHist		= 0;	// エリアヒストグラム分析
		CFG.C.anal.nAnalOptFlow		= 0;	// オプティカルフロー
		CFG.C.threshold.nCntThresholds	= 0;	// 有効なnvThresholds数
		CFG.C.area.nAreas			= 0;	// エリア数
		CFG.C.exec.nParallelSlices	= 1;	// 補間並列時刻数（1=逐次、SetStNbrEvalと統一）
	}
	// CONTINUOUS: 月別統計は廃止し期間統計（TOTAL_OUT）に一本化（VER.0.4.6.177、Phase7-C）。
	// CONTINUOUSは月別動作ではなく期間動作のため、月別flush（MONTH_OUT）を行わない。
	// 月をまたぐ場合も pTHistAllBuf に累積して期間末に TOTAL として出力する。
	if (CFG.R.nRunMode == RUN_MODE_CONTINUOUS)
	{
		if (CFG.C.tempStat.nTempStatOutMth > 0 || CFG.C.tempHist.nTempHistOutMth > 0)
		{
			PRINTF("WARNING: CONTINUOUSモードでは月別統計(MONTH_OUT)は廃止されました。"
				   "期間統計は TOTAL_OUT を使用してください（MONTH_OUT を無効化して継続）\n");
		}
		CFG.C.tempStat.nTempStatOutMth	= 0;	// 月別気温統計（CONTINUOUSでは期間統計=TOTAL_OUTを使用）
		CFG.C.tempHist.nTempHistOutMth	= 0;	// 月別気温ヒストグラム
	}
	// StNbrEval（8）専用の出力・並列固定
	SetStNbrEvalFixedConfig(CFG);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	LoadConfig
// [引数]	pszPath		: 読込設定ファイル
//			pCfg		: 格納先設定情報
// [機能]	設定ファイルを読み込んでAppConfigに格納
//			未記載項目はデフォルト値を維持。末尾でRunMode別固定値を適用（設定確定の単一窓口）
// [戻値]	true:正常、false:失敗
// [備考]	なし
// [作成]	2026/03/22	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
bool LoadConfig(const char *pszPath, AppConfig& CFG)
{
	// ConfigCore（[INTERP]/[OUTPUT_GRD]含む）と ConfigRun の読込は各 LoadConfig* に一元化（3-3）。
	// 本関数は両者を束ね、type 検証と RunMode 別固定値適用（設定確定の単一窓口）のみを担う。
	// CHsIniFile は単一インスタンスを Core/Run で共有し、末尾で未参照キーをWARNING表示する（P2-5）。
	CHsIniFile ReadINI(pszPath);
	if (LoadConfigCore(ReadINI, CFG.C) < 0)
	{
		return false;
	}
	// AMT専用設定の読み込みを確認------------------------------------------------------------------
	if (strcmp(CFG.C.meta.szType, "main") != 0)
	{
		PRINTF("szType : %s\n", CFG.C.meta.szType);
		return false;
	}
	// 必須項目の存在確認---------------------------------------------------------------------------
	if (strlen(CFG.C.path.szDemPath) == 0)
	{
		PRINTF("DEM path is not specified.\n");
		return false;
	}
	if (strlen(CFG.C.path.szAMeDASPath) == 0)
	{
		PRINTF("AMeDAS Data Path path is not specified.\n");
		return false;
	}
	if (strlen(CFG.C.path.szResultPath) == 0)
	{
		PRINTF("ResultPath path is not specified.\n");
		return false;
	}
	if (strlen(CFG.C.path.szFileKey) == 0)
	{
		PRINTF("FileKey is not specified.\n");
		return false;
	}
	if (strlen(CFG.C.path.szStatFileKey) == 0)
	{
		PRINTF("FileKey is not specified.\n");
		return false;
	}
	// ConfigRunの読込==============================================================================
	if (LoadConfigRun(ReadINI, CFG.R) < 0)
	{
		return false;
	}
	// float重みが必須の手法（KRIGING_OK/IDW/Shepard）を評価する場合。OPTIM_PARAMSは常にIDW/Shepardを評価する
	if (CFG.R.nRunMode == RUN_MODE_OPTIM_PARAMS)
	{
		CFG.C.exec.nNbrFloatMode |= NBR_MODE_W_FLOAT;
	}
	for (int i = 0; i < CFG.R.nEvalMethodCount; i++)
	{
		if (CFG.R.nEvalMethods[i] == InterpMethodToInt(INTERP_KRIGING_OK) ||
			CFG.R.nEvalMethods[i] == InterpMethodToInt(INTERP_IDW) ||
			CFG.R.nEvalMethods[i] == InterpMethodToInt(INTERP_SHEPARD))
		{
			CFG.C.exec.nNbrFloatMode |= NBR_MODE_W_FLOAT;
			break;
		}
	}
	// cfg記載キーのうちコードから参照されなかったものをWARNING表示（P2-5）。
	// キー名・セクション名の綴り誤り、廃止キーの残存、NUM不整合（AREA_n等の余剰定義）を検出する。
	// 設定が静かに無視されるのを防ぐ目的のため、警告のみで実行は継続する。
	{
		std::vector<std::string> vUnused;
		ReadINI.GetUnusedKeys(vUnused);
		for (size_t i = 0; i < vUnused.size(); i++)
		{
			PRINTF("WARNING: cfgに未参照のキーがあります（綴り・セクション誤りや廃止キーの可能性）: %s\n",
				   vUnused[i].c_str());
		}
	}
	// RunMode別の固定値を適用（設定確定の単一窓口、VER.0.4.6.175、Phase7-A）
	ApplyRunModeFixedConfig(CFG);
	return true;
}

//---------------------------------------------------------------------------------------------------------------------
//	目的:	RunOneMonth 分割ヘルパ
//---------------------------------------------------------------------------------------------------------------------
enum RunOneMonthResult
{
	RUN_ONE_MONTH_COMPLETE			= 0,
	RUN_ONE_MONTH_LOAD_FAILED	= -1,
	RUN_ONE_MONTH_OUTPUT_FAILED	= -2,
};

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	ResolveStandardRunStatus
// [機能]	標準Runの要求数、処理数、入力失敗数、出力失敗数からプロセス終了状態を決定する
// [引数]	nRequested		: 要求時刻数または要求月数
//			nProcessed		: 処理完了時刻数または処理完了月数
//			nInputFailures	: 入力失敗数
//			nOutputFailures	: 出力失敗数。0または1
// [戻値]	AMT_EXIT_COMPLETE、AMT_EXIT_FAILED、AMT_EXIT_PARTIALのいずれか
// [備考]	副作用はない。CONTINUOUSは時刻数、MULTI_YEARは月数に単位を統一して渡す
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int ResolveStandardRunStatus(int nRequested, int nProcessed, int nInputFailures, int nOutputFailures)
{
	if (nInputFailures == 0 && nOutputFailures == 0 && nProcessed == nRequested)
	{
		return AMT_EXIT_COMPLETE;
	}
	if (nProcessed == 0)
	{
		return AMT_EXIT_FAILED;
	}
	return AMT_EXIT_PARTIAL;
}

typedef struct {
	const DataDEM&		DEM;
	DataAnal&			AN;
	DataFlow&			FL;
	DataAMeDAS&			AMD;
	const AppConfig&	CFG;
	const RunChunkConfig&	CHUNK_CFG;
} RunStepRefs;

typedef struct {
	DateTime&			dtCurDT;
	DateTime&			dtPrev;
	const DateTime&		loadedYM;
	int					s;
	int					step;
	CHsCrono&			crST;
} RunStepState;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	RunOneMonthPrepareStep
// [機能]	月内1ステップの前処理
// [引数]	REF		: 月内ステップ処理の不変参照群
//			ST		: 月内ステップ処理の可変状態
// [戻値]	なし
// [備考]	補間前の日別出力、時刻帯設定までを担当する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void RunOneMonthPrepareStep(const RunStepRefs& REF, RunStepState& ST)
{
	RotateTimeSlice(&REF.AN);

	// 解析日時を時間計測に記録---------------------------------------------------------------------
	g_TML.SetData(PROC_TM_AnalyzeDateTime, GetDateTime(ST.dtCurDT));

	// 日別気温統計・ヒストグラムの出力とリセット（0時ステップ＝前日分）--------------------------
	// 補間前に実行することでpTHistDayBufに当日分が混入しないようにする
	// 月またぎ（day==1）の場合は月末flush側で処理するためここではスキップ
	if (ST.dtCurDT.hour == 0 && ST.dtCurDT.day > 1)
	{
		DateTime	dtPrevDay	= ST.dtCurDT;
		DateTimeRetreatDay(&dtPrevDay);
		FlushTempStatDay(REF.AN, REF.CFG.C, dtPrevDay);
	}

	// 時刻帯インデックスを設定（GetLapseRate / BuildWeightTable で参照）
	REF.AN.lapse.nCurHour			= HsClip(ST.dtCurDT.hour, 0, 23);
	REF.AN.lapse.nCurTimeBand		= GetTimeBand(REF.CFG.C, ST.dtCurDT.hour);
	REF.AN.lapse.nCurTerrainBand	= GetTerrainBand(REF.CFG.C, ST.dtCurDT.hour);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	RunOneMonthInterpolateStep
// [機能]	月内1ステップの気温補間・境界マスク処理
// [引数]	REF		: 月内ステップ処理の不変参照群
//			ST		: 月内ステップ処理の可変状態
// [戻値]	なし
// [備考]	逐次処理と複数時刻並列処理の分岐を担当する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void RunOneMonthInterpolateStep(const RunStepRefs& REF, RunStepState& ST)
{
	const bool	bNeedStepAggregation	= NeedStepAggregation(REF.CFG.C);

	// 気温補間計算---------------------------------------------------------------------------------
	if (REF.AN.ring.nParallelSlices <= 1)
	{
		// 逐次処理（既存パス）
		TemperatureInterpolation(REF.DEM, REF.AMD, REF.AN, REF.CFG.C, ST.dtCurDT);
		// 補間内で面積/ヒストグラム/確率は集計済み。境界系出力用にマスクだけ更新する。
		if (NeedBoundaryMaskGeneration(REF.CFG.C))
		{
			CalcBoundaryMaskOnly(REF.DEM, REF.AN, REF.CFG.C);
		}
	}
	else
	{
		// 複数時刻並列処理パス
		// バッチ分割制約は IsMultiBatchBoundary() に集約（VER.0.4.6.167、8-12対応）。
		// 制約のまとめ:
		//   ・月境界（loadedYMと不一致）       → 再ロード必須
		//   ・日境界（日別直接出力有効時）     → Day/Mth/All累積が前日に混入するのを防止
		//   ・lapse 時刻帯境界                 → pNbrAltW を全スライスで共有するため帯混在不可
		//   ・terrain_corr 時刻帯境界           → 同上
		//   ・SHTEMP_SLOTS_MAX-1 を上限とするバッチ長
		// 確率マップ (pCountsM/A) は日境界依存ではないため、日境界分割は確率マップに影響しない。
		// バッチ判定は月ローカル s を使用（step はグローバルのため月跨ぎで nBatchNext と不一致になる）
		if (ST.s == REF.AN.multi.nBatchNext)
		{
			// バッチ先頭: N時刻分を事前ロードして並列補間
			REF.AN.multi.nBatchN	= 0;
			DateTime	bDT		= ST.dtCurDT;
			const bool	bNeedDailyBoundary =
				(REF.CFG.C.tempStat.nTempStatOutDay > 0 || REF.CFG.C.tempHist.nTempHistOutDay > 0);
			for (int b = 0; b < REF.AN.ring.nParallelSlices; b++)
			{
				if (ST.s + b >= REF.CHUNK_CFG.nSteps)
				{
					break;
				}
				if (IsMultiBatchBoundary(b, REF.AN, REF.CFG.C, bDT, ST.dtCurDT, ST.loadedYM, bNeedDailyBoundary))
				{
					break;
				}
				// b回後のRotateTimeSlice後のidx_order[0]を計算
				// 現時点でRotateTimeSlice済み(b=0はidx_order[0]が確定)
				// b回追加rotateするとpos=(nShtTempSlots-b%nShtTempSlots)%nShtTempSlots
				int pos = (REF.AN.ring.nShtTempSlots - b % REF.AN.ring.nShtTempSlots) % REF.AN.ring.nShtTempSlots;
				REF.AN.multi.batchSlots[b] = REF.AN.ring.idx_order[pos];
				SetCalcTempToSlot(REF.AMD, bDT, b);
				DateTimeAdvance(&bDT);
				REF.AN.multi.nBatchN++;
			}
			TemperatureInterpolationMulti(REF.DEM, REF.AMD, REF.AN, REF.CFG.C, REF.AN.multi.batchSlots, REF.AN.multi.nBatchN);
			REF.AN.multi.nBatchNext	= ST.s + REF.AN.multi.nBatchN;
			REF.AN.multi.nBatchPos	= 0;
			// CalcBoundaryMaskAndCollectMultiは「N ステップの近傍参照が L3 に乗り切らない」ため遅い
			// L3キャッシュのサイズによっては効果がある可能性があるのでコードは残す
			// バッチ先頭: Multi版で N ステップ分一括処理（集計または境界マスク生成が必要な場合）
			if (USE_CalcBoundaryMaskAndCollectMulti > 0 && bNeedStepAggregation)
			{
				CalcBoundaryMaskAndCollectMulti(REF.DEM, REF.AN, REF.CFG.C, REF.AN.multi.batchSlots, REF.AN.multi.nBatchN);
				// AN.multi.Activate() は CalcBoundaryMaskAndCollectMulti 内でセット済み
			}
			else
			{
				REF.AN.multi.Deactivate();
			}
		}
		else
		{
			// バッチ内の 2 ステップ目以降: プール参照のみ、再計算不要
			REF.AN.multi.nBatchPos++;
			if (REF.AN.multi.IsActive())
			{
				REF.AN.multi.Advance();
			}
		}
		// USE_CalcBoundaryMaskAndCollectMulti=0 時: 毎ステップ CalcBoundaryMaskAndCollect
		if (USE_CalcBoundaryMaskAndCollectMulti == 0 && bNeedStepAggregation)
		{
			CalcBoundaryMaskAndCollect(REF.DEM, REF.AN, REF.CFG.C);
		}
	}

	// 並列処理時: バッチ先頭以外でDT.fTempsがバッチ先頭時刻のままになるため現在ステップに復元
	// （TemperatureInterpolationMultiは各スロットのpfTempsArr[b]を使うが、fTemps=pfTempsArr[0]は非更新）
	if (REF.AN.ring.nParallelSlices > 1)
	{
		SetCalcTempToSlot(REF.AMD, ST.dtCurDT, 0);
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	RunOneMonthOutputCommonStep
// [機能]	月内1ステップの通常統計・画像出力と気温統計のステップ終了処理
// [引数]	REF		: 月内ステップ処理の不変参照群
//			ST		: 月内ステップ処理の可変状態
// [戻値]	なし
// [備考]	フロー有無に依存しない。末尾でFinalizeTempStatStepを1回呼ぶ
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void RunOneMonthOutputCommonStep(const RunStepRefs& REF, RunStepState& ST)
{
	// 観測点別気温ログ書き込み（毎ステップ、未初期化時は何もしない）-------------------------------
	OutputStDatHour(REF.DEM, REF.AMD, REF.AN, REF.CFG.C, ST.dtCurDT);
	// 時間別ヒストグラム出力（TXT間引き判定は関数内で実施、Phase7-B）------------------------------
	// 時別ヒストグラムと統計は、共通出力末尾のFinalizeTempStatStepより前に出力する
	OutputTempHistHour(REF.AN, REF.CFG.C, ST.dtCurDT, ST.step);
	// 時間別気温統計出力（TXT間引き判定は関数内で実施、Phase7-B）----------------------------------
	OutputTempStatHour(REF.AN, REF.CFG.C, ST.dtCurDT, ST.step);
	// PNG出力（毎ステップ、実行判断は各関数先頭で行う）--------------------------------------------
	OutputTempDistPNG(REF.DEM, REF.AN, REF.CFG.C, ST.dtCurDT);
	OutputBoundContourPNG(REF.DEM, REF.AN, REF.CFG.C, ST.dtCurDT);
	OutputMergedTempContourPNG(REF.DEM, REF.AN, REF.CFG.C, ST.dtCurDT);
	// エリア別統計集計（毎ステップ）---------------------------------------------------------------
	CalcAreaStat(REF.DEM, REF.AN, ST.dtCurDT, REF.CFG.C);
	// 気温境界面重心出力（毎ステップ、全域＋POI統合）
	OutputBoundCentroid(REF.DEM, REF.AN, REF.CFG.C, ST.dtCurDT);
	// 気温境界面マスクGeoTIFF出力（出力有無は関数先頭で判定、時間間引きは気温GeoTIFFと同じ位相）---
	if (ST.step % REF.CFG.C.geotiff.nCfgGeoTIFF_Thinning == 0)
	{
		OutputBoundMaskGeoTIFF(REF.DEM, REF.AN, REF.CFG.C, ST.dtCurDT);
	}
	FinalizeTempStatStep(REF.AN, REF.CFG.C);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	RunOneMonthOutputFlowStep
// [機能]	月内1ステップのフロー計算・フロー系出力
// [引数]	REF		: 月内ステップ処理の不変参照群
//			ST		: 月内ステップ処理の可変状態
// [戻値]	なし
// [備考]	雨量相関評価はフロー計算結果に依存するためここで扱う
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void RunOneMonthOutputFlowStep(const RunStepRefs& REF, RunStepState& ST)
{
	// フロー計算・評価-----------------------------------------------------------------------------
	// nAnalOptFlow==3（3点中心差分）の有効/無効は ENABLE_3POINT_FLOW（ファイル冒頭）で集約管理
	if (!(REF.CFG.C.anal.nAnalOptFlow > 0 && ST.step >= ((REF.CFG.C.anal.nAnalOptFlow==3 && ENABLE_3POINT_FLOW) ? 2 : 1)))
	{
		return;
	}

	// フロー計算本体部分---------------------------------------------------------------------------
	ST.crST.Reset();
	if (REF.CFG.C.anal.nAnalOptFlow == 2)
	{
		CalcHornSchunckFlow(REF.DEM, REF.AN, REF.FL, HS_ALPHA_SQ, HS_ITER);
	}
	else if (REF.CFG.C.anal.nAnalOptFlow == 3 && ENABLE_3POINT_FLOW)
	{
		Calc3PointGradientFlow(REF.DEM, REF.AN, REF.FL, 0.1f);
	}
	else
	{
		CalcGradientFlow(REF.DEM, REF.AN, REF.FL, 0.1f);
	}
	g_TML.SetData(PROC_TM_AnayzeFlow, ST.crST.msec());

	// 気温／フロー解析結果のファイル出力（GeoTIFF）------------------------------------------------
	if ((ST.step - 1) % REF.CFG.C.geotiff.nCfgGeoTIFF_Thinning == 0)
	{
		OutputTempGeoTIFF(REF.DEM, REF.AN, REF.CFG.C, ST.dtPrev, GetPrevTempSlot(REF.AN));	// t0時刻・short気温
		OutputFlowGeoTIFF(REF.DEM, REF.AN, REF.FL, REF.CFG.C, ST.dtPrev);					// t0時刻・フロー
	}
	// ベクトル解析結果のファイル出力（GPKG形式）---------------------------------------------------
	if ((ST.step - 1) % REF.CFG.C.gpkg.nCfgGPKG_Thinning == 0)
	{
		OutputFlowGPKG(REF.DEM, REF.AN, REF.FL, REF.CFG.C, ST.dtPrev);		// t0時刻・フロー
	}
	// 解析結果のファイル出力（バイナリ形式）-------------------------------------------------------
	if ((ST.step - 1) % REF.CFG.C.grd.nCfgGRD_Thinning == 0)
	{
		OutputAnalyzeBinary(REF.DEM, REF.AN, REF.FL, REF.CFG.C, ST.dtPrev); // t0時刻・short気温＋フロー
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	RunOneMonthOutputNoFlowStep
// [機能]	月内1ステップの非フロー時出力
// [引数]	REF		: 月内ステップ処理の不変参照群
//			ST		: 月内ステップ処理の可変状態
// [戻値]	なし
// [備考]	気温GeoTIFF/GRDは現在時刻・現在スロット基準
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void RunOneMonthOutputNoFlowStep(const RunStepRefs& REF, RunStepState& ST)
{
	if (REF.CFG.C.anal.nAnalOptFlow >= 1)
	{
		return;
	}

	// 非フロー時の気温GeoTIFF出力: PNGと同じ現在時刻・現在スロットを出力---------------------------
	if (ST.step % REF.CFG.C.geotiff.nCfgGeoTIFF_Thinning == 0)
	{
		OutputTempGeoTIFF(REF.DEM, REF.AN, REF.CFG.C, ST.dtCurDT, GetCurrentTempSlot(REF.AN));
	}

	// 解析結果のファイル出力（バイナリ形式）-------------------------------------------------------
	// 非フローGRDは温度データのため温度位相 step%N（step 0, N, 2N, ...）で出力する（8-1）。
	// 上の気温GeoTIFF（step%N）と同一位相＝同条件で温度GeoTIFFとGRDの出力時刻が一致（温度仕様 0:00起点に統一）。
	// ※フロー時のGRDは OPT_FLOW 経路で (step-1)%N（t0基準、1,N+1,...）を維持（RunOneMonthOutputFlowStep）
	if (ST.step % REF.CFG.C.grd.nCfgGRD_Thinning == 0)
	{
		OutputAnalyzeBinary(REF.DEM, REF.AN, REF.FL, REF.CFG.C, ST.dtCurDT); // 現在時刻
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	RunOneMonthOutputStep
// [機能]	月内1ステップの統計・画像・解析結果出力
// [引数]	REF		: 月内ステップ処理の不変参照群
//			ST		: 月内ステップ処理の可変状態
// [戻値]	なし
// [備考]	通常出力、フロー出力、非フロー出力の順序を管理する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void RunOneMonthOutputStep(const RunStepRefs& REF, RunStepState& ST)
{
	RunOneMonthOutputCommonStep(REF, ST);
	RunOneMonthOutputFlowStep(REF, ST);
	RunOneMonthOutputNoFlowStep(REF, ST);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	RunOneMonth（static、VER.0.4.6.178、Phase7-C3）
// [機能]	1か月（または期間内の月分割チャンク）を純粋に処理する。月境界判定を内部に持たず、
//			呼出側が「月内に収まる nSteps」を保証する。リセット/flush は呼出側の責務。
// [引数]	DEM 			: DEMデータ（変化なし）
//			AN				: 解析バッファ
//			FL				: ベクトル解析バッファ
//			AMD				: AMeDAS観測データ（本関数先頭でロード）
//			CFG				: 動作定義
//			CHUNK_CFG		: startDT=チャンク開始日時 / nSteps=チャンク内ステップ数
//			nGlobalStepBase	: 期間先頭からの累積ステップ数。フロー有無/間引き位相/GRD step0判定に使用。
//							  MULTI_YEAR=各月0 / CONTINUOUS=月跨ぎで累積（フロー連続性）
//			dtPrev			: [in/out] 直前ステップt0日時。フロー連続性のため呼出側が引き継ぐ
//			init_time_msec	: [out] 初期化所要時間(msec)
// [戻値]	RUN_ONE_MONTH_COMPLETE:成功 / RUN_ONE_MONTH_LOAD_FAILED:月初ロード失敗 /
//			RUN_ONE_MONTH_OUTPUT_FAILED:NetCDF出力失敗
// [備考]	月内ループは s（月ローカル）と step（=nGlobalStepBase+s、グローバル）を使い分ける。
//			・並列バッチ(AN.multi)は step が月ごとに0始まりのため s を使用
//			・フロー有無/各間引き/GRD step0判定は期間連続の位相を保つため step を使用
// [作成]	2026/03/20	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int RunOneMonth(
	const DataDEM& DEM,
	DataAnal& AN,
	DataFlow& FL,
	DataAMeDAS& AMD,
	const AppConfig& CFG,
	const RunChunkConfig& CHUNK_CFG,
	int nGlobalStepBase,			// 期間先頭からの累積ステップ数（フロー/間引き位相用）
	DateTime& dtPrev,				// [in/out] 直前ステップt0（連続性のため引き継ぎ）
	double& init_time_msec			// [out] 初期化所要時間
)
{
	CHsCrono		crST;
	CHsCrono		crST0; // 1hの処理時間
	CHsCrono		crST1; // 1日の処理時間測定用
	CHsCrono		crALL;
	crALL.Reset();
	init_time_msec		= 0;					// 初期化時間
	int			count_steps			= 0;		// 処理ステップ数

	DateTime	dtCurDT				= CHUNK_CFG.startDT;

	// 月初ロード+補間準備+月初初期化（SetupForMonth に抽出、Phase7-C1）----------------------------
	if (SetupForMonth(DEM, AN, AMD, CFG.C, CFG.R, dtCurDT, init_time_msec) < 0)
	{
		return RUN_ONE_MONTH_LOAD_FAILED;
	}
	DateTime	loadedYM			= dtCurDT;	// ロード済み年月（並列バッチ境界判定用）

	// （旧 ANAL2 による Eval_Coast_L 呼び出しは廃止。coast_L 評価は MODE=OPTIM_PARAMS Phase6 に統合、VER.0.4.6.413）

	// 複数時刻並列処理用バッチ管理（nParallelSlices>1 時のみ使用）
	// step が本関数内で 0 始まりのため、バッチ状態は月単位でリセットする（VER.0.4.6.167、8-12対応）
	AN.multi.Reset();
	crST1.Reset(); // 1日分処理時間用

	RunStepRefs STEP_REFS = {
		DEM, AN, FL, AMD, CFG, CHUNK_CFG
	};

	// 時間軸のループ処理（月内 nSteps、月境界はまたがない）========================================
	for (int s = 0; s < CHUNK_CFG.nSteps; s++)
	{
		const int step = nGlobalStepBase + s;	// グローバルステップ（フロー有無/間引き位相/GRD判定）
		// Load除きループ時間測定-------------------------------------------------------------------
		crST0.Reset();

		RunStepState STEP_STATE = {
			dtCurDT, dtPrev, loadedYM, s, step, crST
		};
		RunOneMonthPrepareStep(STEP_REFS, STEP_STATE);
		RunOneMonthInterpolateStep(STEP_REFS, STEP_STATE);
		RunOneMonthOutputStep(STEP_REFS, STEP_STATE);

		// 解析結果のログ出力-----------------------------------------------------------------------
		if (dtCurDT.hour == 23)
		{
			PRINTF("Analyze All %04d/%02d/%02d : %.3fsec.(%.3fmsec.)\n",
					dtCurDT.year, dtCurDT.month, dtCurDT.day,
					crST1.sec(), crST1.msec() / 24);
			crST1.Reset(); // 1日分処理時間用
		}
		dtPrev = dtCurDT;
		DateTimeAdvance(&dtCurDT);
		// 1step実行時間の記録と記録先インクリメント------------------------------------------------
		g_TML.SetData(PROC_TM_Analyze1Step, crST0.msec());
		g_TML.IncCur();
		count_steps++;
	}
	// 後処理=======================================================================================
	// RunOneMonth内で追加された対象NCをflushし成否を返す。月末統計・確率出力と、その出力後の
	// NC flushは呼出元のFlushMonthが担当する------------------------------------------------------
	const int nFlushResult = FlushAllTextOut(NC_HIST_FLUSH_SKIP);	// 時別ヒストグラムはFlushMonthが書く
	PRINTF("End of RunOneMonth : %.3fsec.(Init:%.3fsec., %.2fmsec./step)\n",
				crALL.sec(),
				init_time_msec / 1000,
				count_steps > 0 ? (crALL.msec() - init_time_msec) / count_steps : 0.0);
	if (nFlushResult < 0)
	{
		return RUN_ONE_MONTH_OUTPUT_FAILED;
	}
	return RUN_ONE_MONTH_COMPLETE;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	RunContinuous
// [機能]	通常連続実行（期間動作、Phase7-C3で月分割ループ化）
// [引数]	DEM 	: DEMデータ（変化なし）
//			AN		: 解析バッファ
//			FL		: ベクトル解析バッファ
//			AMD		: AMeDAS観測データ（年月別にロード済みのもの）
//			CFG		: 動作定義
// [戻値]	AMT_EXIT_COMPLETE:完了 / AMT_EXIT_FAILED:未処理失敗 / AMT_EXIT_PARTIAL:一部完了
// [備考]	期間 nRunCount ステップを月単位チャンクに分割し RunOneMonth を反復。
//			idx_order は期間先頭で1回だけリセット（月跨ぎでフロー連続性維持）。
//			nGlobalStepBase / dtPrev を月跨ぎで引き継ぎ、フロー有無・間引き位相を期間連続に保つ。
//			月別 FlushMonth は PROB_IMAGE_SKIP（期間動作のため月別ProbImageは出さない）。
//			MONTH_OUT は ApplyRunModeFixedConfig で 0 固定済みのため月別TXTは関数側でskip、
//			期間統計は末尾の FlushRunFinalOutputs(TOTAL) で出力。
//			設定不正は開始前return。非正チャンクは診断してbreakし既存最終flushへ進む。
//			入力失敗、RunOneMonth内のNC出力失敗、月末NC出力失敗を区別し、出力失敗時は
//			計算済み月のFlushMonth後に後続月を停止して終了コードへ伝播する。
// [作成]	2026/03/20	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int RunContinuous(const DataDEM& DEM, DataAnal& AN, DataFlow& FL, DataAMeDAS& AMD, const AppConfig& CFG)
{
	const int	nRequestedSteps	= CFG.R.nRunCount;
	int			nProcessedSteps	= 0;
	int			nInputFailures	= 0;
	int			nOutputFailures	= 0;
	if (CFG.R.nRunMode != RUN_MODE_CONTINUOUS)
	{
		PRINTF("RunContinuous result=FAILED requested_steps=%d processed_steps=0 input_failures=0 output_failures=0\n",
			nRequestedSteps);
		return AMT_EXIT_FAILED;
	}
	if (ValidateContinuousRunConfig(CFG.R) < 0)
	{
		PRINTF("RunContinuous result=FAILED requested_steps=%d processed_steps=0 input_failures=0 output_failures=0\n",
			nRequestedSteps);
		return AMT_EXIT_FAILED;
	}
	const DateTime	startDT	= {CFG.R.nStartYear, CFG.R.nStartMonth, CFG.R.nStartDay, CFG.R.nStartHour};

	// 期間先頭で1回だけバッファリセット（月跨ぎで idx_order を継続＝フロー連続性維持）=============
	ResetAnalBuffers(AN, CFG.C);

	// 期間を月単位に分割して連続実行（月境界判定は呼出側で実施）===================================
	DateTime	dt			= startDT;
	int			remaining	= CFG.R.nRunCount;
	int			gstepBase	= 0;
	DateTime	dtPrev		= {0, 0, 0, 0};
	double		init_msec	= 0;
	while (remaining > 0)
	{
		// 当月末までの残ステップ数（このチャンクは月境界をまたがない）
		int stepsToMonthEnd	= (DaysOfMonth(dt.year, dt.month) - dt.day) * 24 + (24 - dt.hour);
		int nStepsThis		= (remaining < stepsToMonthEnd) ? remaining : stepsToMonthEnd;
		if (nStepsThis <= 0)
		{
			PRINTF("Error: RunContinuous non-positive chunk=%d at %d/%d/%d/%d remaining=%d\n",
				nStepsThis, dt.year, dt.month, dt.day, dt.hour, remaining);
			nInputFailures++;
			break;
		}

		RunChunkConfig CHUNK_CFG;
		CHUNK_CFG.startDT			= dt;
		CHUNK_CFG.nSteps			= nStepsThis;
		const int nMonthResult = RunOneMonth(DEM, AN, FL, AMD, CFG, CHUNK_CFG, gstepBase, dtPrev, init_msec);
		if (nMonthResult == RUN_ONE_MONTH_LOAD_FAILED)
		{
			FreeAMeDAS(AMD);
			// 失敗チャンクの開始年月は dt（dtPrev は前ステップ日時で月跨ぎ直後は前月になる。レビュー6-9）
			PRINTF("Failed to RunOneMonth(%04d/%02d). Break Operation.\n", dt.year, dt.month);
			nInputFailures++;
			break;
		}
		nProcessedSteps += nStepsThis;
		// 月末flush（CONTINUOUS=期間動作。月別ProbImageは出さない）
		const int nMonthFlushResult = FlushMonth(DEM, AN, CFG.C, dt, dtPrev, PROB_IMAGE_SKIP);
		if (nMonthResult == RUN_ONE_MONTH_OUTPUT_FAILED || nMonthFlushResult < 0)
		{
			nOutputFailures = 1;
			break;
		}

		gstepBase	+= nStepsThis;
		remaining	-= nStepsThis;
		for (int k = 0; k < nStepsThis; k++)
		{
			DateTimeAdvance(&dt);	// チャンク終端＝翌月1日0時（または期間末）へ
		}
	}
	// 全期間気温統計・ヒストグラム出力と最終flush（終了順序は FlushRunFinalOutputs に集約、P2-5）=
	if (FlushRunFinalOutputs(AN, CFG.C, CFG.R) < 0)
	{
		nOutputFailures = 1;
	}
	const int	nResult		= ResolveStandardRunStatus(nRequestedSteps, nProcessedSteps, nInputFailures, nOutputFailures);
	const char*	pszResult	= (nResult == AMT_EXIT_COMPLETE) ? "COMPLETE" :
		(nResult == AMT_EXIT_FAILED) ? "FAILED" : "PARTIAL";
	PRINTF("RunContinuous result=%s requested_steps=%d processed_steps=%d input_failures=%d output_failures=%d\n",
		pszResult, nRequestedSteps, nProcessedSteps, nInputFailures, nOutputFailures);
	return nResult;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	RunMultiYear
// [機能]	同月複数年実行（YEAR_START..YEAR_END × TARGET_MONTHS）
// [引数]	DEM 	: DEMデータ（変化なし）
//			AN		: 解析バッファ
//			FL		: ベクトル解析バッファ
//			AMD		: AMeDAS観測データ（年月別にロード済みのもの）
//			CFG		: 動作定義
// [戻値]	AMT_EXIT_COMPLETE:完了 / AMT_EXIT_FAILED:未処理失敗 / AMT_EXIT_PARTIAL:一部完了
// [備考]	各(年,月)を RunOneMonth で独立実行。月ごとに ResetAnalBuffers＋dtPrev=0 で
//			フロー・統計を持ち越さない（年/月跨ぎのフロー連続性は無し）。
//			月末は FlushMonth(PROB_IMAGE_OUTPUT) で月別ProbImage含め出力。
//			全期間確率マップ統計（nAnalProb>0）と気温統計は末尾でまとめて出力。
//			入力失敗月はskipし、RunOneMonth内またはFlushMonthのNetCDF出力失敗時は
//			成功済み出力を保持して後続月を停止する。
// [作成]	2026/03/20	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int RunMultiYear(const DataDEM& DEM, DataAnal& AN, DataFlow& FL, DataAMeDAS& AMD, const AppConfig& CFG)
{
	CHsCrono crST;
	crST.Reset();
	const int	nRequestedMonths	= (CFG.R.nYearEnd - CFG.R.nYearStart + 1) * CFG.R.nTargetMonths;
	int			nProcessedMonths	= 0;
	int			nProcessedSteps		= 0;
	int			nInputFailures		= 0;
	int			nOutputFailures		= 0;

	// ログ出力=====================================================================================
	PRINTF("\n=== MultiYear: years=%04d-%04d  months=",
		   CFG.R.nYearStart, CFG.R.nYearEnd);
	for (int mi = 0; mi < CFG.R.nTargetMonths; mi++)
	{
		PRINTF("%d%s", CFG.R.nTargetMonthList[mi], mi < CFG.R.nTargetMonths - 1 ? "," : " ===\n");
	}

	// 年範囲ループ=================================================================================
	for (int year = CFG.R.nYearStart; year <= CFG.R.nYearEnd && nOutputFailures == 0; year++)
	{
		// 月リストループ===========================================================================
		for (int mi = 0; mi < CFG.R.nTargetMonths; mi++)
		{
			int month = CFG.R.nTargetMonthList[mi];

			RunChunkConfig CHUNK_CFG;
			CHUNK_CFG.startDT = {year, month, 1, 0};
			CHUNK_CFG.nSteps = DaysOfMonth(year, month) * 24;	// 当月フル（Phase7-C3、月内純化に合わせ確定値）

			// 月別独立: idx_order/エリアバッファを毎月リセット（前月のフロー/統計を持ち越さない）---
			ResetAnalBuffers(AN, CFG.C);

			DateTime dtPrev = {0, 0, 0, 0};
			double init_msec = 0;
			const int nMonthResult = RunOneMonth(DEM, AN, FL, AMD, CFG, CHUNK_CFG, /*nGlobalStepBase=*/0, dtPrev, init_msec);
			if (nMonthResult == RUN_ONE_MONTH_LOAD_FAILED)
			{
				// 6-1: MULTI_YEARの入力失敗月はflushを行わず次月へ進む。
				//      コメント「Skipping to next month」と挙動を一致させ、dtPrev=0の空flushを回避する。
				FreeAMeDAS(AMD);
				PRINTF("Failed to RunOneMonth(%04d/%02d). Skipping to next month.\n", year, month);
				nInputFailures++;
				continue;
			}
			nProcessedMonths++;
			nProcessedSteps += CHUNK_CFG.nSteps;
			// 月末flush（MULTI_YEAR=月動作。月別ProbImage出力）
			const int nMonthFlushResult = FlushMonth(DEM, AN, CFG.C,
				CHUNK_CFG.startDT, dtPrev, PROB_IMAGE_OUTPUT);
			if (nMonthResult == RUN_ONE_MONTH_OUTPUT_FAILED || nMonthFlushResult < 0)
			{
				nOutputFailures = 1;
				break;
			}
		}
		FreeAMeDAS(AMD);
	}
	// 全期間確率マップ統計出力（nAnalProb>0時のみ）================================================
	if (nProcessedMonths > 0 && CFG.C.anal.nAnalProb > 0 && AN.prob.pCountsA)
	{
		CHsCrono crST;
		crST.Reset();
		// 全期間統計計算（PROB_SCOPE_ANNUAL: pCountsA/nValidAを使用）------------------------------
		CalcProbMonthStat(DEM, AN, CFG.C, PROB_SCOPE_ANNUAL, PROB_DIR_LO);
		DateTime dtAll = {CFG.R.nYearEnd, 0, 0, 0};
		OutputProbText(DEM, AN, CFG.C, dtAll, PROB_DIR_LO);
		if (CFG.C.anal.nAnalProb == 3)
		{
			CalcProbMonthStat(DEM, AN, CFG.C, PROB_SCOPE_ANNUAL, PROB_DIR_HI);
			OutputProbText(DEM, AN, CFG.C, dtAll, PROB_DIR_HI);
		}
		OutputProbImage(DEM, AN, CFG.C, dtAll);
		// 出力ファイルをフラッシュ-----------------------------------------------------------------
		if (FlushAllTextOut() < 0)
		{
			nOutputFailures = 1;
		}
		PRINTF("ProbMap output complete : %.3f sec.\n", crST.sec());
	}
	// 全期間気温統計・ヒストグラム出力と最終flush（終了順序は FlushRunFinalOutputs に集約、P2-5）=
	if (FlushRunFinalOutputs(AN, CFG.C, CFG.R) < 0)
	{
		nOutputFailures = 1;
	}
	const int	nResult		= ResolveStandardRunStatus(nRequestedMonths, nProcessedMonths, nInputFailures, nOutputFailures);
	const char*	pszResult	= (nResult == AMT_EXIT_COMPLETE) ? "COMPLETE" :
		(nResult == AMT_EXIT_FAILED) ? "FAILED" : "PARTIAL";
	PRINTF("RunMultiYear result=%s requested_months=%d processed_months=%d processed_steps=%d input_failures=%d output_failures=%d\n",
		pszResult, nRequestedMonths, nProcessedMonths, nProcessedSteps, nInputFailures, nOutputFailures);
	return nResult;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	WriteStNbrEvalManifestHeader
// [機能]	eval_manifest.tsvを出力
// [引数]	CFG		: 動作定義
// [戻値]	なし
// [備考]	なし
// [作成]	2026/05/05	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void WriteStNbrEvalManifestHeader(const ConfigCore& CFG)
{
	CHsString strPath;
	CHsString strFile;
	strPath = MakeSubDir(CFG, "StNbrDump");
	strFile.Format("%s" HS_SEP "%s_eval_manifest.tsv", strPath.GetBuffer(), CFG.path.szStatFileKey);

	FILE* fp = fopen(strFile.GetBuffer(), "wb");
	if (!fp)
	{
		return;
	}
	fprintf(fp, "year\tmonth\tday\thour\tfile_key\tdem_path\tterrain_dem_path\toutput_file\n");
	fclose(fp);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	AppendStNbrEvalManifest
// [機能]	eval_manifest.tsvに追記
// [引数]	CFG		: 動作定義
// [戻値]	なし
// [備考]	なし
// [作成]	2026/05/05	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void AppendStNbrEvalManifest(const ConfigCore& CFG, const DateTime& dt)
{
	CHsString strPath;
	CHsString strFile;
	CHsString strOut;
	strPath = MakeSubDir(CFG, "StNbrDump");
	strFile.Format("%s" HS_SEP "%s_eval_manifest.tsv", strPath.GetBuffer(), CFG.path.szStatFileKey);
	strOut.Format("%s" HS_SEP "%04d" HS_SEP "%s_stnbr_%04d%02d%02d_%02d.tsv",
				  strPath.GetBuffer(), dt.year, CFG.path.szStatFileKey, dt.year, dt.month, dt.day, dt.hour);

	FILE* fp = fopen(strFile.GetBuffer(), "ab");
	if (!fp)
	{
		return;
	}
	fprintf(fp, "%04d\t%02d\t%02d\t%02d\t%s\t%s\t%s\t%s\n",
			dt.year, dt.month, dt.day, dt.hour, CFG.path.szStatFileKey, CFG.path.szDemPath, CFG.path.szTerrainDemPath, strOut.GetBuffer());
	fclose(fp);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	RunStNbrEval
// [機能]	指定年・月・日・時刻のみST_NBR_DUMPを作成する評価用モード
// [引数]	DEM 	: DEMデータ（変化なし）
//			AN		: 解析バッファ
//			FL		: ベクトル解析バッファ
//			AMD		: AMeDAS観測データ（年月別にロード済みのもの）
//			CFG		: 動作定義
// [戻値]	なし
// [備考]	DAYS/HOURSはRUNセクションで指定する。
//			【仕様】HOURS が不連続指定（例: 0/23）の場合も minHour～maxHour の全時刻を補間計算する
//			（RunOneMonth が連続ステップ実行を前提とするため。ダンプ出力は指定時刻のみ）。
//			まばらな時刻指定では中間時刻の計算が無駄になる点に注意（レビュー6-10）
// [作成]	2026/05/05	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void RunStNbrEval(const DataDEM& DEM, DataAnal& AN, DataFlow& FL, DataAMeDAS& AMD, const AppConfig& CFG)
{
	PRINTF("\n=== ST_NBR_EVAL: years=%04d-%04d  months=",
		   CFG.R.nYearStart, CFG.R.nYearEnd);
	for (int mi = 0; mi < CFG.R.nTargetMonths; mi++)
	{
		PRINTF("%d%s", CFG.R.nTargetMonthList[mi], mi < CFG.R.nTargetMonths - 1 ? "," : "");
	}
	PRINTF("  days=");
	for (int di = 0; di < CFG.R.nTargetDays; di++)
	{
		PRINTF("%d%s", CFG.R.nTargetDayList[di], di < CFG.R.nTargetDays - 1 ? "," : "");
	}
	PRINTF("  hours=");
	for (int hi = 0; hi < CFG.R.nTargetHours; hi++)
	{
		PRINTF("%d%s", CFG.R.nTargetHourList[hi], hi < CFG.R.nTargetHours - 1 ? "," : " ===\n");
	}

	WriteStNbrEvalManifestHeader(CFG.C);

	for (int year = CFG.R.nYearStart; year <= CFG.R.nYearEnd; year++)
	{
		for (int mi = 0; mi < CFG.R.nTargetMonths; mi++)
		{
			const int month		= CFG.R.nTargetMonthList[mi];
			const int maxDay	= DaysOfMonth(year, month);
			for (int di = 0; di < CFG.R.nTargetDays; di++)
			{
				const int day = CFG.R.nTargetDayList[di];
				if (day < 1 || day > maxDay)
				{
					PRINTF("ST_NBR_EVAL skip invalid date: %04d/%02d/%02d\n", year, month, day);
					continue;
				}

				// HOURS の min～max を連続実行する（不連続指定でも中間時刻を計算する仕様。関数コメント備考参照）
				int minHour = 23;
				int maxHour = 0;
				for (int hi = 0; hi < CFG.R.nTargetHours; hi++)
				{
					if (CFG.R.nTargetHourList[hi] < minHour)	{	minHour = CFG.R.nTargetHourList[hi];	}
					if (CFG.R.nTargetHourList[hi] > maxHour)	{	maxHour = CFG.R.nTargetHourList[hi];	}
				}

				AppConfig CFG_DAY = CFG;
				CFG_DAY.C.log.nStNbrDumpCount = 0;
				for (int hi = 0; hi < CFG.R.nTargetHours && CFG_DAY.C.log.nStNbrDumpCount < ST_NBR_DUMP_MAX; hi++)
				{
					const int hour = CFG.R.nTargetHourList[hi];
					CFG_DAY.C.log.nStNbrDumpDT[CFG_DAY.C.log.nStNbrDumpCount++] =
						(int64_t)year * 1000000LL + (int64_t)month * 10000LL + (int64_t)day * 100LL + hour;
				}

				RunChunkConfig CHUNK_CFG;
				CHUNK_CFG.startDT				= {year, month, day, minHour};
				CHUNK_CFG.nSteps				= maxHour - minHour + 1;

				// 単日・月内処理（Phase7-C3）。日別独立のため毎回バッファリセット
				ResetAnalBuffers(AN, CFG_DAY.C);
				DateTime dtPrev = {0, 0, 0, 0};
				double init_msec = 0;
				if (RunOneMonth(DEM, AN, FL, AMD, CFG_DAY, CHUNK_CFG, /*nGlobalStepBase=*/0, dtPrev, init_msec) < 0)
				{
					PRINTF("ST_NBR_EVAL failed: %04d/%02d/%02d %02d-%02d\n", year, month, day, minHour, maxHour);
					FreeAMeDAS(AMD);
					continue;
				}
				for (int hi = 0; hi < CFG_DAY.C.log.nStNbrDumpCount; hi++)
				{
					const int hour = CFG.R.nTargetHourList[hi];
					const DateTime dtNow = { year, month, day, hour };
					AppendStNbrEvalManifest(CFG_DAY.C, dtNow);
				}
				FreeAMeDAS(AMD);
			}
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	RunAreaChar
// [機能]	近傍点分布・標高特性を定量化してGeoTIFF/CSVに出力
//			per-pixel: d_nn / mean_d / cv_d / nbr_alt_std / nbr_alt_range / nbr_n
//			summary CSV: 標高帯別の統計量（mean/std/min/max/p10/p50/p90）
//			station CSV: 各観測点位置でサンプリングした統計量
// [引数]	DEM 	: DEMデータ（変化なし）
//			AN		: 解析バッファ
//			AMD		: AMeDAS観測データ（年月別にロード済みのもの）
//			CFG		: 動作定義
// [戻値]	なし
// [備考]	MODE=AREA_CHAR。START_YEAR/START_MONTHで1か月分を使用
//			出力: {szResultPath}{szStatFileKey}_area_char_{YYYY}{MM}_*.tif / _summary.txt / _stations.txt
// [作成]	2026/04/27
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void RunAreaChar(const DataDEM& DEM, DataAnal& AN, DataAMeDAS& AMD, const AppConfig& CFG)
{
	const int	year	= CFG.R.nStartYear;
	const int	month	= CFG.R.nStartMonth;
	PRINTF("\n=== Area Char [%04d/%02d] ===\n", year, month);

	// AMeDASロード＋近傍点テーブル構築（共通プロローグ、VER.0.4.6.413、8-6）=======================
	// PrepareEvalModeData: FreeAMeDAS→LoadAMeDAS→EstimateLapseRate→idx_order→CalcInterpParams→BuildNbrTable
	// （重みテーブルは AreaChar では不要のため呼ばない）
	const DateTime dt = { year, month, 1, 0 };
	if (PrepareEvalModeData(DEM, AN, AMD, CFG.C, dt) < 0)
	{
		return;
	}
	PRINTF("Stations: %d\n", AMD.count);
	CHsCrono crST;

	const int		nL		= AN.nLandCount;
	const size_t	nTotal	= (size_t)DEM.nAlignedWidth * DEM.nHeight;
	const float		NODATA	= -9999.0f;

	// per-pixel出力バッファ確保====================================================================
	float* gDnn		 = (float*)_mm_malloc(nTotal * sizeof(float), 64);
	float* gMeanD	 = (float*)_mm_malloc(nTotal * sizeof(float), 64);
	float* gCvD		 = (float*)_mm_malloc(nTotal * sizeof(float), 64);
	float* gAltStd	 = (float*)_mm_malloc(nTotal * sizeof(float), 64);
	float* gAltRange = (float*)_mm_malloc(nTotal * sizeof(float), 64);
	float* gNbrN	 = (float*)_mm_malloc(nTotal * sizeof(float), 64);
	if (!gDnn || !gMeanD || !gCvD || !gAltStd || !gAltRange || !gNbrN)
	{
		PRINTF("Memory alloc failed\n");
		_mm_free(gDnn); _mm_free(gMeanD); _mm_free(gCvD);
		_mm_free(gAltStd); _mm_free(gAltRange); _mm_free(gNbrN);
		FreeAMeDAS(AMD);
		return;
	}
	// 海=NODATA で初期化
	for (size_t i = 0; i < nTotal; i++)
	{
		gDnn[i] = gMeanD[i] = gCvD[i] = gAltStd[i] = gAltRange[i] = gNbrN[i] = NODATA;
	}

	// per-pixel計算（OpenMP並列）==================================================================
	crST.Reset();
	#pragma omp parallel for schedule(dynamic, 64)
	for (int li = 0; li < nL; li++)
	{
		const size_t	fullIdx	= AN.pLandToFull[li];
		const int		n		= (int)AN.nbr.pNbrN[li];
		if (n < 1)
		{
			continue;
		}
		const int		base	= li * NBR_MAX;

		// 最近傍距離-------------------------------------------------------------------------------
		const float	d_nn = sqrtf(AN.nbr.pNbrD2[base + 0]);

		// 近傍距離の統計（mean / std / cv）
		float sumD = 0.0f, sumD2 = 0.0f;
		for (int k = 0; k < n; k++)
		{
			float dk	= sqrtf(AN.nbr.pNbrD2[base + k]);
			sumD		+= dk;
			sumD2		+= dk * dk;
		}
		const float	meanD	= sumD / n;
		const float	varD	= fmaxf(sumD2 / n - meanD * meanD, 0.0f);
		const float	cvD		= (meanD > 0.0f) ? sqrtf(varD) / meanD : 0.0f;

		// 近傍標高差の統計（std / range）----------------------------------------------------------
		float	sumA	= 0.0f, sumA2 = 0.0f;
		float	minA	= 1e9f, maxA = -1e9f;
		for (int k = 0; k < n; k++)
		{
			const float ad = NbrGetAltDiff(AN, base, k);
			sumA  += ad;
			sumA2 += ad * ad;
			if (ad < minA)
			{
				minA = ad;
			}
			if (ad > maxA)
			{
				maxA = ad;
			}
		}
		const float	meanA		= sumA / n;
		const float	altStd		= sqrtf(fmaxf(sumA2 / n - meanA * meanA, 0.0f));
		const float	altRange	= (n > 1) ? maxA - minA : 0.0f;

		gDnn     [fullIdx]		= d_nn;
		gMeanD   [fullIdx]		= meanD;
		gCvD     [fullIdx]		= cvD;
		gAltStd  [fullIdx]		= altStd;
		gAltRange[fullIdx]		= altRange;
		gNbrN    [fullIdx]		= (float)n;
	}
	PRINTF("per-pixel stats: %.3f sec.\n", crST.sec());

	// GeoTIFF出力==================================================================================
	CHsString strBase;
	strBase.Format("%s%s_area_char_%04d%02d",
			CFG.C.path.szResultPath, CFG.C.path.szStatFileKey, year, month);

	struct TiffDef { const char* suffix; float* data; };
	TiffDef tiffs[] = {
		{ "_d_nn.tif",      gDnn      },
		{ "_mean_d.tif",    gMeanD    },
		{ "_cv_d.tif",      gCvD      },
		{ "_alt_std.tif",   gAltStd   },
		{ "_alt_range.tif", gAltRange },
		{ "_nbr_n.tif",     gNbrN     },
	};
	for (auto& td : tiffs)
	{
		CHsString strPath;
		strPath.Format("%s%s", strBase.GetBuffer(), td.suffix);
		if (WriteTIFF_Float(strPath.GetBuffer(), DEM, td.data, NODATA) == 0)
		{
			PRINTF("GeoTIFF: %s\n", strPath.GetBuffer());
		}
		else
		{
			PRINTF("GeoTIFF write failed: %s\n", strPath.GetBuffer());
		}
	}

	// 集計CSV（標高帯別 mean/std/min/max/p10/p50/p90）=============================================
	// ゾーン: 0=全体, 1=低地(<200m), 2=中高地(200-600m), 3=高山(>=600m)
	const int		NZONE_AC	= 4;
	const char*		szZnAC[NZONE_AC] = { "全体", "低地(<200m)", "中高地(200-600m)", "高山(>=600m)" };

	std::vector<float> vDnn     [NZONE_AC];
	std::vector<float> vMeanD   [NZONE_AC];
	std::vector<float> vCvD     [NZONE_AC];
	std::vector<float> vAltStd  [NZONE_AC];
	std::vector<float> vAltRange[NZONE_AC];
	std::vector<float> vNbrN    [NZONE_AC];

	for (int li = 0; li < nL; li++)
	{
		const size_t	fullIdx	= AN.pLandToFull[li];
		const float		dn		= gDnn[fullIdx];
		if (dn == NODATA) { continue; }
		const float		alt		= DEM.pElevation[fullIdx];
		const int		z		= (alt < ELEV_ZONE_LOW_M) ? 1 : (alt < ELEV_ZONE_MID_M) ? 2 : 3;
		const float		md		= gMeanD   [fullIdx];
		const float		cv		= gCvD     [fullIdx];
		const float		as		= gAltStd  [fullIdx];
		const float		ar		= gAltRange[fullIdx];
		const float		nn		= gNbrN    [fullIdx];

		vDnn     [0].push_back(dn); vDnn     [z].push_back(dn);
		vMeanD   [0].push_back(md); vMeanD   [z].push_back(md);
		vCvD     [0].push_back(cv); vCvD     [z].push_back(cv);
		vAltStd  [0].push_back(as); vAltStd  [z].push_back(as);
		vAltRange[0].push_back(ar); vAltRange[z].push_back(ar);
		vNbrN    [0].push_back(nn); vNbrN    [z].push_back(nn);
	}

	struct ACSummary { float mean, std, vmin, vmax, p10, p50, p90; int n; };
	// CalcSummaryラムダ============================================================================
	auto CalcSummary = [](std::vector<float>& v) -> ACSummary
	{
		ACSummary	s{};
		s.n				= (int)v.size();
		if (s.n == 0)
		{
			return s;
		}
		std::sort(v.begin(), v.end());
		double		sum	= 0.0, sum2 = 0.0;
		for (float x : v)
		{
			sum += x; sum2 += (double)x * x;
		}
		s.mean			= (float)(sum / s.n);
		s.std			= (float)sqrt(fmax(sum2 / s.n - (double)s.mean * s.mean, 0.0));
		s.vmin			= v.front();
		s.vmax			= v.back();
		auto pct = [&](double p) -> float
		{
			double idx	= p * (s.n - 1);
			int    lo	= (int)idx;
			int    hi	= lo + 1;
			if (hi >= s.n) { hi = s.n - 1; }
			return v[lo] + (float)((idx - lo) * (v[hi] - v[lo]));
		};
		s.p10			= pct(0.10);
		s.p50			= pct(0.50);
		s.p90			= pct(0.90);
		return s;
	};

	// 概要TXTファイル出力==========================================================================
	CHsString strCSV;
	strCSV.Format("%s_summary.txt", strBase.GetBuffer());
	FILE* fp = fopen(strCSV.GetBuffer(), "w");
	if (fp)
	{
		fprintf(fp, "指標\t区分\tN\tmean\tstd\tmin\tmax\tp10\tp50\tp90\n");
		struct MetricDef { const char* name; std::vector<float>* vecs; };
		MetricDef metrics[] = {
			{ "d_nn[m]",      vDnn      },
			{ "mean_d[m]",    vMeanD    },
			{ "cv_d[-]",      vCvD      },
			{ "alt_std[m]",   vAltStd   },
			{ "alt_range[m]", vAltRange },
			{ "nbr_n[-]",     vNbrN     },
		};
		for (auto& m : metrics)
		{
			for (int z = 0; z < NZONE_AC; z++)
			{
				ACSummary s = CalcSummary(m.vecs[z]);
				fprintf(fp, "%s\t%s\t%d\t%.2f\t%.2f\t%.2f\t%.2f\t%.2f\t%.2f\t%.2f\n",
					m.name, szZnAC[z], s.n,
					s.mean, s.std, s.vmin, s.vmax, s.p10, s.p50, s.p90);
			}
		}
		fclose(fp);
		PRINTF("Summary CSV: %s\n", strCSV.GetBuffer());
	}

	// 観測点別TXT出力（各観測点位置でのサンプリング）==============================================
	CHsString strStn;
	strStn.Format("%s_stations.txt", strBase.GetBuffer());
	FILE* fs = fopen(strStn.GetBuffer(), "w");
	if (fs)
	{
		fprintf(fs, "idx\tlat\tlon\talt\td_nn[m]\tmean_d[m]\tcv_d[-]\talt_std[m]\talt_range[m]\tnbr_n[-]\n");
		for (int si = 0; si < AMD.count; si++)
		{
			const int	sx = AMD.pixX[si];
			const int	sy = AMD.pixY[si];
			float dn = NODATA, md = NODATA, cv = NODATA, as = NODATA, ar = NODATA, nn = NODATA;
			if (sx >= 0 && sx < DEM.nWidth && sy >= 0 && sy < DEM.nHeight)
			{
				const size_t	fi	= (size_t)sy * DEM.nAlignedWidth + sx;
				dn 					= gDnn     [fi];
				md 					= gMeanD   [fi];
				cv 					= gCvD     [fi];
				as 					= gAltStd  [fi];
				ar 					= gAltRange[fi];
				nn 					= gNbrN    [fi];
			}
			fprintf(fs, "%d\t%.4f\t%.4f\t%.1f\t%.1f\t%.1f\t%.4f\t%.1f\t%.1f\t%.0f\n",
				si, AMD.lats[si], AMD.lons[si], AMD.alts[si],
				dn, md, cv, as, ar, nn);
		}
		fclose(fs);
		PRINTF("Station CSV: %s\n", strStn.GetBuffer());
	}

	// 後処理=======================================================================================
	_mm_free(gDnn);
	_mm_free(gMeanD);
	_mm_free(gCvD);
	_mm_free(gAltStd);
	_mm_free(gAltRange);
	_mm_free(gNbrN);
	FreeAMeDAS(AMD);
	PRINTF("=== Area Char complete ===\n");
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	RunValueSurvey
// [機能]	pNbr*配列の値域を調査してCSV出力（整数化設計用）
//			BuildNbrTable+BuildWeightTable実行後、各配列の統計量（min/max/mean/std/パーセンタイル）を集計
// [引数]	DEM 	: DEMデータ（変化なし）
//			AN		: 解析バッファ
//			AMD		: AMeDAS観測データ（年月別にロード済みのもの）
//			CFG		: 動作定義
// [戻値]	なし
// [備考]	MODE=VALUE_SURVEY、START_YEAR/START_MONTHで1か月分を使用
//			出力: {szResultPath}{szStatFileKey}_value_survey_{YYYY}{MM}.txt（統計系のため FILE_KEY_ST 使用）
// [作成]	2026/04/19
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void RunValueSurvey(const DataDEM& DEM, DataAnal& AN, DataAMeDAS& AMD, const AppConfig& CFG)
{
	const int	year	= CFG.R.nStartYear;
	const int	month	= CFG.R.nStartMonth;
	PRINTF("\n=== Value Survey [%04d/%02d] ===\n", year, month);

	// AMeDASロード＋近傍点テーブル構築（共通プロローグ、VER.0.4.6.413、8-6）=======================
	// PrepareEvalModeData: FreeAMeDAS→LoadAMeDAS→EstimateLapseRate→idx_order→CalcInterpParams→BuildNbrTable
	const DateTime dt = { year, month, 1, 0 };
	if (PrepareEvalModeData(DEM, AN, AMD, CFG.C, dt) < 0)
	{
		return;
	}
	PRINTF("Stations: %d\n", AMD.count);

	// 重みテーブル構築（VALUE_SURVEY は pNbrW/pNbrAltW の値域も調査するため必要）==================
	CHsCrono crST;
	crST.Reset();
	BuildWeightTable(DEM, AMD, AN, CFG.C);
	PRINTF("BuildWeightTable : %.3f sec.\n", crST.sec());

	// 出力ファイル（統計・調査系のため FILE_KEY_ST=szStatFileKey を使用、VER.0.4.6.413）===========
	CHsString strFileName;
	strFileName.Format("%s%s_value_survey_%04d%02d.txt",
				  CFG.C.path.szResultPath, CFG.C.path.szStatFileKey, year, month);
	FILE* fp = fopen(strFileName.GetBuffer(), "w");
	if (!fp)
	{
		PRINTF("Cannot open output: %s\n", strFileName.GetBuffer());
		FreeAMeDAS(AMD);
		return;
	}
	fprintf(fp, "name\tN\tmin\tmax\tmean\tstd\tp0.1\tp1\tp10\tp50\tp90\tp99\tp99.9\tabs_max\tsuggestion\n");

	// 各配列の統計量収集===========================================================================
	const int		nL		= AN.nLandCount;
	const int		nNB		= NBR_MAX;
	const uint8_t*	pNbrN	= AN.nbr.pNbrN;

	const int	nHistBins	= 100000;
	int64_t*	hist		= (int64_t*)_mm_malloc(nHistBins * sizeof(int64_t), 64);
	if (!hist)
	{
		PRINTF("histogram alloc failed\n");
		fclose(fp);
		FreeAMeDAS(AMD);
		return;
	}

	// elem_type: 0=float, 1=uint16_t（×scale）, 2=int16_t（×scale）
	struct ArrDef { const char* name; const void* ptr; bool per_nbr; int elem_type; float scale; };
	ArrDef defs[] =
	{
		{ "pNbrD2",       AN.nbr.pNbrD2,       true,  0, 0.0f             },
		(AN.nbr.nNbrFloatMode & NBR_MODE_SRC_FLOAT)
			? ArrDef{ "pNbrAltDiff",  AN.nbr.pNbrAltDiffF,  true,  0, 0.0f }
			: ArrDef{ "pNbrAltDiff",  AN.nbr.pNbrAltDiff,   true,  2, 1.0f / ALTDIFF_I16_SCALE },
		(AN.nbr.nNbrFloatMode & NBR_MODE_SRC_FLOAT)
			? ArrDef{ "pNbrCoastPx",  AN.nbr.pNbrCoastPxF,  false, 0, 0.0f }
			: ArrDef{ "pNbrCoastPx",  AN.nbr.pNbrCoastPx,   false, 1, COAST_U16_SCALE },
		(AN.nbr.nNbrFloatMode & NBR_MODE_SRC_FLOAT)
			? ArrDef{ "pNbrCoastStn", AN.nbr.pNbrCoastStnF, true,  0, 0.0f }
			: ArrDef{ "pNbrCoastStn", AN.nbr.pNbrCoastStn,  true,  1, COAST_U16_SCALE },
		(AN.nbr.nNbrFloatMode & NBR_MODE_W_FLOAT)
			? ArrDef{ "pNbrW",        AN.nbr.pNbrWF,        true,  0, 0.0f }
			: ArrDef{ "pNbrW",        AN.nbr.pNbrW,         true,  1, W_U16_SCALE },
		(AN.nbr.nNbrFloatMode & NBR_MODE_W_FLOAT)
			? ArrDef{ "pNbrAltW",     AN.nbr.pNbrAltWF,     true,  0, 0.0f }
			: ArrDef{ "pNbrAltW",     AN.nbr.pNbrAltW,      true,  2, 1.0f / ALTW_I16_SCALE },
	};

	// 要素値読み取りラムダ（elem_typeに応じて変換）================================================
	auto readVal = [&](const ArrDef& d, int i, int k) -> float
	{
		switch (d.elem_type)
		{
		case 1:
		{
			const uint16_t* p = (const uint16_t*)d.ptr;
			return (float)(d.per_nbr ? p[(size_t)i * nNB + k] : p[i]) * d.scale;
		}
		case 2:
		{
			const int16_t* p = (const int16_t*)d.ptr;
			return (float)(d.per_nbr ? p[(size_t)i * nNB + k] : p[i]) * d.scale;
		}
		default:
		{
			const float* p = (const float*)d.ptr;
			return d.per_nbr ? p[(size_t)i * nNB + k] : p[i];
		}
		}
	};

	for (auto& d : defs)
	{
		if (!d.ptr)
		{
			PRINTF("  %-16s ptr=NULL (skipped)\n", d.name);
			fprintf(fp, "%s\tNULL\t\t\t\t\t\t\t\t\t\t\t\t\t\n", d.name);
			continue;
		}

		// Pass1: min/max/sum/sum_sq----------------------------------------------------------------
		int64_t n		= 0;
		double	dSum	= 0.0, dSumSq = 0.0;
		float	fMin	= 1.0e38f, fMax = -1.0e38f;

		for (int i = 0; i < nL; i++)
		{
			int cnt = d.per_nbr ? (int)pNbrN[i] : (pNbrN[i] > 0 ? 1 : 0);
			for (int k = 0; k < cnt; k++)
			{
				float v = readVal(d, i, k);
				if (isnan(v))
				{
					continue;
				}
				n++;
				dSum   += (double)v;
				dSumSq += (double)v * (double)v;
				if (v < fMin)
				{
					fMin = v;
				}
				if (v > fMax)
				{
					fMax = v;
				}
			}
		}

		if (n == 0)
		{
			PRINTF("  %-16s N=0 (empty)\n", d.name);
			fprintf(fp, "%s\t0\t\t\t\t\t\t\t\t\t\t\t\t\t\n", d.name);
			continue;
		}

		double dMean	= dSum / (double)n;
		double dVar		= dSumSq / (double)n - dMean * dMean;
		double dStd		= (dVar > 0.0) ? sqrt(dVar) : 0.0;

		// Pass2: ヒストグラム構築------------------------------------------------------------------
		memset(hist, 0, nHistBins * sizeof(int64_t));
		float	range	= fMax - fMin;
		float	scale	= (range > 0.0f) ? (float)(nHistBins - 1) / range : 0.0f;

		for (int i = 0; i < nL; i++)
		{
			int cnt = d.per_nbr ? (int)pNbrN[i] : (pNbrN[i] > 0 ? 1 : 0);
			for (int k = 0; k < cnt; k++)
			{
				float v = readVal(d, i, k);
				if (isnan(v))
				{
					continue;
				}
				int bin = (scale > 0.0f) ? (int)((v - fMin) * scale) : 0;
				if (bin < 0)
				{
					bin = 0;
				}
				if (bin >= nHistBins)
				{
					bin = nHistBins - 1;
				}
				hist[bin]++;
			}
		}

		// パーセンタイル抽出--------------------------------------^^^------------------------------
		auto getP = [&](double pct) -> float
		{
			int64_t target	= (int64_t)(pct / 100.0 * (double)n);
			if (target <= 0)
			{
				return fMin;
			}
			int64_t cum = 0;
			for (int b = 0; b < nHistBins; b++)
			{
				cum += hist[b];
				if (cum >= target)
				{
					return (scale > 0.0f) ? fMin + (float)b / scale : fMin;
				}
			}
			return fMax;
		};

		float	p001	= getP(0.1);
		float	p01		= getP(1.0);
		float	p10		= getP(10.0);
		float	p50		= getP(50.0);
		float	p90		= getP(90.0);
		float	p99		= getP(99.0);
		float	p999	= getP(99.9);
		float	absMax	= (fabsf(fMin) > fabsf(fMax)) ? fabsf(fMin) : fabsf(fMax);

		// 整数化候補判定（p0.1-p99.9の99.8%範囲で評価）--------------------------------------------
		char	suggestion[64]	= "float";
		float	absMaxW			= (fabsf(p001) > fabsf(p999)) ? fabsf(p001) : fabsf(p999);
		if (fMin >= 0.0f)
		{
			if      (p999 <= 65535.0f)		{ sprintf(suggestion, "uint16(1x)");  }
			else if (p999 <= 655350.0f)		{ sprintf(suggestion, "uint16(10x)"); }
			else if (p999 <= 4.295e9f)		{ sprintf(suggestion, "uint32(1x)");  }
		}
		else
		{
			if      (absMaxW <= 32767.0f)	{ sprintf(suggestion, "int16(1x)");  }
			else if (absMaxW <= 327670.0f)	{ sprintf(suggestion, "int16(10x)"); }
		}

		PRINTF("  %-16s N=%9lld  [%12.2f, %12.2f]"
			   "  mean=%9.3f  std=%9.3f"
			   "  p1/p99=[%12.2f, %12.2f]  %s\n",
			   d.name, (long long)n, fMin, fMax,
			   dMean, dStd, p01, p99, suggestion);

		fprintf(fp,
				"%s\t%lld\t%.6f\t%.6f\t%.6f\t%.6f\t"
				"%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%s\n",
				d.name, (long long)n, fMin, fMax, dMean, dStd,
				p001, p01, p10, p50, p90, p99, p999, absMax, suggestion);
	}

	// 後処理=======================================================================================
	_mm_free(hist);
	fclose(fp);
	PRINTF("Survey CSV: %s\n", strFileName.GetBuffer());
	FreeAMeDAS(AMD);
	PRINTF("=== Value Survey complete ===\n");
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [構造体]	ZoneClassifier（static、VER.0.4.6.178、5-B-8 / 8-4）
// [機能]	LOOCV評価のゾーン分類（緯度3帯/経度3帯/標高3帯）を集約。RunEvalInterp / RunOptimParams の
//			重複していた境界計算・帯判定・帯名生成を一本化する。
// [規約]	ゾーンインデックス: 0=全体, 1-3=緯度帯(南/中/北), 4-6=経度帯(西/中/東), 7-9=標高帯(低/中/高)
//			NZONES=10。緯度は dResY<0 のため latMin(南)<latMax(北)。標高閾値は 200m / 600m 固定。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
struct ZoneClassifier
{
	static const int	NZONES	= 10;
	double	latMin, latMax, latStep;
	double	lonMin, lonMax, lonStep;

	void Init(const DataDEM& DEM)
	{
		latMax	= DEM.dLatOrigin;									// dResY<0: 上端=北=最大
		latMin	= DEM.dLatOrigin + DEM.dResY * (DEM.nHeight - 1);
		latStep	= (latMax - latMin) / 3.0;
		lonMin	= DEM.dLonOrigin;
		lonMax	= DEM.dLonOrigin + DEM.dResX * (DEM.nWidth - 1);
		lonStep	= (lonMax - lonMin) / 3.0;
	}
	int ClassifyLat(float lat) const
	{
		return (lat < (float)(latMin + latStep))       ? 0
			 : (lat < (float)(latMin + 2.0 * latStep)) ? 1 : 2;
	}
	int ClassifyLon(float lon) const
	{
		return (lon < (float)(lonMin + lonStep))       ? 0
			 : (lon < (float)(lonMin + 2.0 * lonStep)) ? 1 : 2;
	}
	static int ClassifyElv(float alt)
	{
		return (alt < ELEV_ZONE_LOW_M) ? 0 : (alt < ELEV_ZONE_MID_M) ? 1 : 2;
	}
	// ゾーン名（境界値付き）を szZN[NZONES][64] へ格納
	void FillZoneNames(char szZN[][64]) const
	{
		sprintf(szZN[0], "全体");
		sprintf(szZN[1], "南帯(%.2f-%.2fN)", latMin,                 latMin + latStep);
		sprintf(szZN[2], "中帯(%.2f-%.2fN)", latMin + latStep,       latMin + 2.0 * latStep);
		sprintf(szZN[3], "北帯(%.2f-%.2fN)", latMin + 2.0 * latStep, latMax);
		sprintf(szZN[4], "西帯(%.2f-%.2fE)", lonMin,                 lonMin + lonStep);
		sprintf(szZN[5], "中帯(%.2f-%.2fE)", lonMin + lonStep,       lonMin + 2.0 * lonStep);
		sprintf(szZN[6], "東帯(%.2f-%.2fE)", lonMin + 2.0 * lonStep, lonMax);
		sprintf(szZN[7], "低地(<200m)");
		sprintf(szZN[8], "中高地(200-600m)");
		sprintf(szZN[9], "高山(>=600m)");
	}
};

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [構造体]	ZoneStat（VER.0.4.6.413、5-B-8拡張）
// [機能]	LOOCV ゾーン別の累積統計値。RunEvalInterp / RunOptimParams が共有する。
//			従来は両関数にローカル struct + ラムダ（AccumStat/FinalStat）が重複していたものを一本化。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
struct ZoneStat
{
	double	sumSqErr;
	double	sumAbsErr;
	double	sumErr;
	double	sumObs;
	double	sumSqObs;
	double	sumPred;
	double	sumSqPred;
	double	sumObsPred;
	float	maxAbsErr;
	int		N;
};

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	ZoneStatAccum
// [機能]	観測値・推定値1組を ZoneStat へ累積（RMSE/MAE/Bias/NSE/r 算出用）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline void ZoneStatAccum(ZoneStat& z, float obs, float pred)
{
	const float	err	= pred - obs;
	const float	ae	= fabsf(err);
	z.sumSqErr		+= (double)(err * err);
	z.sumAbsErr		+= (double)ae;
	if (ae > z.maxAbsErr)	{	z.maxAbsErr = ae;	}
	z.sumErr		+= (double)err;
	z.sumObs		+= (double)obs;
	z.sumSqObs		+= (double)(obs * obs);
	z.sumPred		+= (double)pred;
	z.sumSqPred		+= (double)(pred * pred);
	z.sumObsPred	+= (double)(obs * pred);
	z.N++;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	ZoneStatFinal
// [機能]	ZoneStat 累積値から RMSE/MAE/MaxErr/Bias/NSE/r を算出（N==0 は全 NAN）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void ZoneStatFinal(const ZoneStat& z,
	double& rmse, double& mae, double& maxErr, double& bias, double& nse, double& r)
{
	if (z.N == 0)
	{
		rmse = mae = maxErr = bias = nse = r = NAN;
		return;
	}
	rmse					= sqrt(z.sumSqErr / z.N);
	mae						= z.sumAbsErr / z.N;
	maxErr					= (double)z.maxAbsErr;
	bias					= z.sumErr / z.N;
	const double	meanObs	= z.sumObs / z.N;
	const double	ssTot	= z.sumSqObs - (double)z.N * meanObs * meanObs;
	nse						= (ssTot > 1e-10) ? 1.0 - z.sumSqErr / ssTot : NAN;
	const double	dR		= sqrt((z.sumSqObs * z.N - z.sumObs * z.sumObs)
								* (z.sumSqPred * z.N - z.sumPred * z.sumPred));
	r						= (dR > 1e-10)
								? (z.sumObsPred * z.N - z.sumObs * z.sumPred) / dR
								: NAN;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	AccumulateZoneStats
// [機能]	観測点別の通常補間値/LOOCV値をゾーン統計へ累積する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void AccumulateZoneStats(const DataDEM& DEM, const DataAMeDAS& AMD, const ZoneClassifier& ZC,
	const std::vector<EvalStation>& stations, const float* pNorm, const float* pLOOCV, int nSt,
	ZoneStat* zNorm, ZoneStat* zLOOCV)
{
	for (int k = 0; k < nSt; k++)
	{
		const EvalStation&	st		= stations[k];
		const int			si		= st.si;
		const float			obs		= st.fObs;
		const float			lat		= AMD.lats[si];
		const float			lon		= AMD.lons[si];
		const float			meshAlt	= DEM.pElevation[st.fullIdx];
		const int			latZone	= ZC.ClassifyLat(lat);
		const int			lonZone	= ZC.ClassifyLon(lon);
		const int			elvZone	= ZoneClassifier::ClassifyElv(meshAlt);
		const float			vN		= pNorm[k];
		const float			vL		= pLOOCV[k];
		if (!isnan(vN))
		{
			ZoneStatAccum(zNorm[0],             obs, vN);
			ZoneStatAccum(zNorm[1 + latZone],   obs, vN);
			ZoneStatAccum(zNorm[4 + lonZone],   obs, vN);
			ZoneStatAccum(zNorm[7 + elvZone],   obs, vN);
		}
		if (!isnan(vL))
		{
			ZoneStatAccum(zLOOCV[0],             obs, vL);
			ZoneStatAccum(zLOOCV[1 + latZone],   obs, vL);
			ZoneStatAccum(zLOOCV[4 + lonZone],   obs, vL);
			ZoneStatAccum(zLOOCV[7 + elvZone],   obs, vL);
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	WriteZoneStatValue
// [機能]	ゾーン統計値1項目をTSV列として出力する。NANは空欄。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline void WriteZoneStatValue(FILE* fp, double v)
{
	if (isnan(v))	{	fprintf(fp, "\t");		}
	else			{	fprintf(fp, "\t%.4f", v);	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	WriteZoneStatRows
// [機能]	RunEvalInterp / RunOptimParams 共通のゾーン統計TSV行を出力する
// [備考]	szParam==NULL の場合は EVAL_INTERP 形式、非NULLの場合は OPTIM_PARAMS 形式。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void WriteZoneStatRows(FILE* fp, const char* szMethod, const char* szParam, const char szZN[][64],
	const ZoneStat* zNorm, const ZoneStat* zLOOCV, bool bWriteLap, float fLapMean, float fLapP95)
{
	for (int zi = 0; zi < ZoneClassifier::NZONES; zi++)
	{
		double rmseN, maeN, maxN, biasN, nseN, rN;
		double rmseL, maeL, maxL, biasL, nseL, rL;
		ZoneStatFinal(zNorm[zi],  rmseN, maeN, maxN, biasN, nseN, rN);
		ZoneStatFinal(zLOOCV[zi], rmseL, maeL, maxL, biasL, nseL, rL);

		if (szParam)
		{
			fprintf(fp, "%s\t%s\t%s\t%d", szMethod, szParam, szZN[zi], zNorm[zi].N);
		}
		else
		{
			fprintf(fp, "%s\t%s\t%d", szMethod, szZN[zi], zNorm[zi].N);
		}
		WriteZoneStatValue(fp, rmseN);
		WriteZoneStatValue(fp, maeN);
		WriteZoneStatValue(fp, maxN);
		WriteZoneStatValue(fp, biasN);
		WriteZoneStatValue(fp, nseN);
		WriteZoneStatValue(fp, rN);
		fprintf(fp, "\t%d", zLOOCV[zi].N);
		WriteZoneStatValue(fp, rmseL);
		WriteZoneStatValue(fp, maeL);
		WriteZoneStatValue(fp, maxL);
		WriteZoneStatValue(fp, biasL);
		WriteZoneStatValue(fp, nseL);
		WriteZoneStatValue(fp, rL);

		if (bWriteLap)
		{
			if (zi == 0)
			{
				if (isnan(fLapMean))	{	fprintf(fp, "\t");		}
				else					{	fprintf(fp, "\t%.5f", fLapMean);	}
				if (isnan(fLapP95))		{	fprintf(fp, "\t");		}
				else					{	fprintf(fp, "\t%.5f", fLapP95);	}
			}
			else
			{
				fprintf(fp, "\t\t");
			}
		}
		fprintf(fp, "\n");
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CalcLaplacianSmoothness（VER.0.4.6.413、旧 EvalInterp から移植）
// [機能]	補間結果の空間的滑らかさ（|∂²T/∂x² + ∂²T/∂y²| の平均と95パーセンタイル）を計算
//			現在手法が Barnes2Pass/TPS の場合のみ pAnalTemp（float面）を参照し、
//			それ以外は mShtTemp[GetCurrentTempSlot()]（int16）を参照する。
//			※ pAnalTemp は B2P/TPS の一時バッファで他手法へ切替後も解放されず残留するため、
//			   「確保有無」でなく「現在手法」で判定する（P1-5、レビュー6-3対応）
// [引数]	DEM		: DEMデータ
//			AN		: 解析バッファ（補間結果が格納済みであること）
//			lapMean	: [out] ラプラシアン絶対値の平均（有効点なし時 NAN）
//			lapP95	: [out] 95パーセンタイル（サンプルなし時 NAN）
// [備考]	陸地かつ上下左右4近傍がすべて有効な点のみ対象。6点ごとにサンプリングして95p算出
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void CalcLaplacianSmoothness(const DataDEM& DEM, const DataAnal& AN, float& lapMean, float& lapP95)
{
	const int		nWA			= DEM.nAlignedWidth;
	const int		nH			= DEM.nHeight;
	const int		nW			= DEM.nWidth;

	float*			lapBuf		= (float *)_mm_malloc(EVAL_LAP_MAX_SAMPLE * sizeof(float), 64);
	if (!lapBuf)
	{
		PRINTF("CalcLaplacianSmoothness: alloc failed\n");
		lapMean	= NAN;
		lapP95	= NAN;
		return;
	}
	double			sumLap		= 0.0;
	int				nLap		= 0;
	int				nSample		= 0;

	// pAnalTemp は現在手法が B2P/TPS の場合のみ最新の補間面を保持する（他手法では残留面のため参照しない）
	const bool		bUseAnalTemp	= (AN.pAnalTemp != nullptr)
									&& (AN.interp.method == INTERP_BARNES2PASS || AN.interp.method == INTERP_TPS);
	const int16_t*	pLapSht		= bUseAnalTemp ? nullptr : AN.ring.mShtTemp[GetCurrentTempSlot(AN)];
	const float		fLapInvFac	= 1.0f / HSS_GRD_FAC_TEMP;

	for (int y = 1; y < nH - 1; y++)
	{
		for (int x = 1; x < nW - 1; x++)
		{
			size_t ic = (size_t)y * nWA + x;
			if (DEM.pSeaMask[ic] == 0)
			{
				continue;
			}

			float Tc, Tl, Tr, Tu, Td;
			if (bUseAnalTemp)
			{
				Tc	= AN.pAnalTemp[ic];
				Tl	= AN.pAnalTemp[ic - 1];
				Tr	= AN.pAnalTemp[ic + 1];
				Tu	= AN.pAnalTemp[ic - nWA];
				Td	= AN.pAnalTemp[ic + nWA];
				if (isnan(Tc) || isnan(Tl) || isnan(Tr) || isnan(Tu) || isnan(Td))
				{
					continue;
				}
			}
			else
			{
				const int16_t	sc	= pLapSht[ic];
				const int16_t	sl	= pLapSht[ic - 1];
				const int16_t	sr	= pLapSht[ic + 1];
				const int16_t	su	= pLapSht[ic - nWA];
				const int16_t	sd	= pLapSht[ic + nWA];
				if (sc == (int16_t)INT16_MIN || sl == (int16_t)INT16_MIN ||
					sr == (int16_t)INT16_MIN || su == (int16_t)INT16_MIN ||
					sd == (int16_t)INT16_MIN
				)
				{
					continue;
				}
				Tc	= (float)sc * fLapInvFac;
				Tl	= (float)sl * fLapInvFac;
				Tr	= (float)sr * fLapInvFac;
				Tu	= (float)su * fLapInvFac;
				Td	= (float)sd * fLapInvFac;
			}

			float lap = fabsf((Tl + Tr + Tu + Td) - 4.0f * Tc);
			sumLap += lap;
			nLap++;

			if (nSample < EVAL_LAP_MAX_SAMPLE && (nLap % 6) == 0)
			{
				lapBuf[nSample++] = lap;
			}
		}
	}

	lapMean	= (nLap > 0) ? (float)(sumLap / nLap) : NAN;
	if (nSample > 0)
	{
		int		p95idx	= (int)(nSample * 0.95f);
		std::nth_element(lapBuf, lapBuf + p95idx, lapBuf + nSample);
		lapP95	= lapBuf[p95idx];
	}
	else
	{
		lapP95	= NAN;
	}
	_mm_free(lapBuf);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	EvalStationTempFromAnal
// [機能]	補間後の観測点位置メッシュ値を℃へ変換する。無効値は NAN とする。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline float EvalStationTempFromAnal(const DataAnal& AN, const EvalStation& st)
{
	const int16_t*	pSht	= AN.ring.mShtTemp[GetCurrentTempSlot(AN)];
	const int16_t	sv		= pSht[st.fullIdx];
	return (sv == INT16_MIN) ? NAN : (float)sv / HSS_GRD_FAC_TEMP;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	MaskEvalStationForLOOCV
// [機能]	LOOCV用に対象観測点を欠測化し、復元用の元値を返す。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline int16_t MaskEvalStationForLOOCV(DataAMeDAS& AMD, const EvalStation& st, int idxD, int hour)
{
	int16_t&	temp	= AMD.DT[st.si * AMD.Days + idxD].TimeData[hour].Temp;
	const int16_t	orig	= temp;
	temp					= INT16_MAX;
	return orig;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	RestoreEvalStationForLOOCV
// [機能]	LOOCV用に欠測化した対象観測点を元値へ復元する。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline void RestoreEvalStationForLOOCV(DataAMeDAS& AMD, const EvalStation& st, int idxD, int hour, int16_t orig)
{
	AMD.DT[st.si * AMD.Days + idxD].TimeData[hour].Temp	= orig;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	EvaluateOneStationLOOCV
// [機能]	対象観測点1点を欠測化して本番補間を再実行し、当該メッシュの推定気温を返す。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static float EvaluateOneStationLOOCV(const DataDEM& DEM, DataAMeDAS& AMD, DataAnal& AN, const ConfigCore& CFG,
	const DateTime& dt, const EvalStation& st, int idxD, int hour)
{
	const int16_t	orig	= MaskEvalStationForLOOCV(AMD, st, idxD, hour);
	TemperatureInterpolation(DEM, AMD, AN, CFG, dt);
	const float		fTemp	= EvalStationTempFromAnal(AN, st);
	RestoreEvalStationForLOOCV(AMD, st, idxD, hour, orig);
	return fTemp;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	RunEvalInterp
// [機能]	補間精度評価モード（LOOCV）
//			指定日時の1スライスで各観測点を1点ずつ除外し、本番 TemperatureInterpolation を
//			全グリッド再実行した補間値（=本番完全一致のLOOCV）と通常補間値を比較しTSV出力。
//			併せて手法別RMSE/MAE/BIAS、全体行にラプラシアン平滑度(LapMean/Lap95p)を算出する
// [引数]	DEM 	: DEMデータ（変化なし）
//			AN		: 解析バッファ
//			AMD		: AMeDAS観測データ（年月別にロード済みのもの）
//			CFG		: 動作定義
// [戻値]	なし
// [備考]	MODE=EVAL_INTERP。CFG.R.nEvalMethods[]で評価手法（複数指定可）
//			nOutGeoTIFF_Temp=1 で手法別補間結果GeoTIFF({FILE_KEY_ST}_eval_temp_<method>_*.tif)も出力。
//			旧 COMPARE モード／static EvalInterp は廃止し本方式へ一本化（VER.0.4.6.4xx）。
//			出力: {szResultPath}eval_loocv_YYYYMMDD_HH.tsv (多手法) or
//			      {szResultPath}eval_loocv_<N>_YYYYMMDD_HH.tsv (1手法)
// [作成]	2026/04/25
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void RunEvalInterp(const DataDEM& DEM, DataAnal& AN, DataAMeDAS& AMD, const AppConfig& CFG)
{
	const DateTime	dt			= { CFG.R.nStartYear, CFG.R.nStartMonth, CFG.R.nStartDay, CFG.R.nStartHour };
	const int		year		= dt.year;
	const int		month		= dt.month;
	const int		day			= dt.day;
	const int		hour		= dt.hour;
	PRINTF("\n=== Eval Interp [%04d/%02d/%02d %02d:00] ===\n", dt.year, dt.month, dt.day, dt.hour);

	if (PrepareEvalModeData(DEM, AN, AMD, CFG.C, dt) < 0)
	{
		return;
	}
	CHsCrono crST;

	const int	nMeth  = CFG.R.nEvalMethodCount;
	if (nMeth < 1)
	{
		PRINTF("Error: EVAL_INTERP requires at least one EVAL_METHODS entry\n");
		FreeAMeDAS(AMD);
		return;
	}
	PRINTF("EVAL_METHODS:");
	for (int mi = 0; mi < nMeth; mi++)
	{
		const int meth = CFG.R.nEvalMethods[mi];
		PRINTF(" %d(%s)%s", meth, GetInterpMethodName(meth), mi < nMeth - 1 ? "," : "\n");
	}

	// 初回run: fTemps確定（有効観測点収集用）======================================================
	// ChgInterpMethodで手法切替（TPS時はtps_*、Barnes2Pass時はpNbrLapse、両者でpAnalTempを補完確保）。
	// TPS初期化もChgInterpMethod経由に一本化したため、事前のInitTPS呼出は不要（VER.0.4.6.172、5-B-6）。
	AN.interp.method = INTERP_UNKNOWN;	// 同一手法スキップを回避してChgInterpMethodを確実に実行させる
	ChgInterpMethod(DEM, AMD, AN, InterpMethodFromInt(CFG.R.nEvalMethods[0]));
	TemperatureInterpolation(DEM, AMD, AN, CFG.C, dt);

	std::vector<EvalStation>	stations;
	const int nSt = CollectValidEvalStations(DEM, AMD, stations);
	if (nSt == 0)
	{
		PRINTF("No valid stations.\n");
		FreeAMeDAS(AMD);
		return;
	}

	std::vector<float> fNorm (nMeth * nSt, NAN);
	std::vector<float> fLOOCV(nMeth * nSt, NAN);
	std::vector<float> fLapMean(nMeth, NAN);	// 手法別ラプラシアン平均（旧COMPAREから移植、VER.0.4.6.413）
	std::vector<float> fLapP95 (nMeth, NAN);	// 手法別ラプラシアン95p

	static const char* szMethNames[] = { "IDW","RBF","Shepard","Barnes","Barnes2P","TPS","Kriging","KrigingOK" };
	const int idxD = day - 1;
	for (int mi = 0; mi < nMeth; mi++)
	{
		const int   meth      = CFG.R.nEvalMethods[mi];
		const char* szMethName = (meth >= InterpMethodToInt(INTERP_IDW) && meth <= InterpMethodToInt(INTERP_KRIGING_OK)) ? szMethNames[meth] : "Unknown";
		PRINTF("Method[%d] %s...\n", meth, szMethName);
		crST.Reset();

		const InterpMethod eMeth = InterpMethodFromInt(meth);
		if (AN.interp.method != eMeth)
		{
			ChgInterpMethod(DEM, AMD, AN, eMeth);
		}
		else
		{
			AN.nbr.nPreMethod = INTERP_UNKNOWN;
		}

		// [a] 通常run------------------------------------------------------------------------------
		TemperatureInterpolation(DEM, AMD, AN, CFG.C, dt);
		for (int k = 0; k < nSt; k++)
		{
			fNorm[mi * nSt + k]		= EvalStationTempFromAnal(AN, stations[k]);
		}
		// 空間的滑らかさ（ラプラシアン）算出（旧COMPAREから移植、VER.0.4.6.413）-------------------
		CalcLaplacianSmoothness(DEM, AN, fLapMean[mi], fLapP95[mi]);
		// 手法別気温GeoTIFF出力（旧COMPAREから移植、トリガは TEMP=nOutGeoTIFF_Temp）-------------
		if (CFG.C.geotiff.nOutGeoTIFF_Temp)
		{
			CHsString strTiff;
			strTiff.Format("%s%s_eval_temp_%s_%04d%02d%02d_%02d.tif",
				CFG.C.path.szResultPath, CFG.C.path.szStatFileKey, GetInterpMethodName(meth),
				year, month, day, hour);
			if (WriteTIFF_Int16(strTiff.GetBuffer(), DEM, AN.ring.mShtTemp[GetCurrentTempSlot(AN)]) == 0)
			{
				PRINTF("  GeoTIFF: %s\n", strTiff.GetBuffer());
			}
		}

		// [b] LOOCV run（1観測点ずつ欠測化して補間）-----------------------------------------------
		for (int k = 0; k < nSt; k++)
		{
			fLOOCV[mi * nSt + k]		= EvaluateOneStationLOOCV(DEM, AMD, AN, CFG.C, dt, stations[k], idxD, hour);
		}
		PRINTF("  done: %.3f sec.\n", crST.sec());
	}

	// ファイル名生成===============================================================================
	CHsString strFilename;
	strFilename.Format("%s%s_eval_loocv_%04d%02d%02d_%02d.txt",
		CFG.C.path.szResultPath, CFG.C.path.szStatFileKey, year, month, day, hour);

	// ファイル生成=================================================================================
	FILE* fp = fopen(strFilename, "wb");
	if (!fp)
	{
		PRINTF("Output open failed: %s\n", strFilename.GetBuffer());
		FreeAMeDAS(AMD);
		return;
	}

	// ヘッダ行=====================================================================================
	// 1行目ヘッダ----------------------------------------------------------------------------------
	fprintf(fp, "観測点ID\t観測点名\t観測点座標\t\t観測点メッシュ\t\t標高[m]\t\t\t観測値[℃]");
	for (int mi = 0; mi < nMeth; mi++)
	{
		const int   meth = CFG.R.nEvalMethods[mi];
		const char* nm   = (meth >= InterpMethodToInt(INTERP_IDW) && meth <= InterpMethodToInt(INTERP_KRIGING_OK)) ? szMethNames[meth] : "Unknown";
		// \t%s:通常[℃]\t%s:LOOCV[℃]
		fprintf(fp, "\t%s\t\t\t\t\t",  nm);
	}
	fprintf(fp, "\n");
	// 2行目ヘッダ----------------------------------------------------------------------------------
	fprintf(fp, "\t\t緯度\t経度\t縦方向\t横方向\t観測点]\tメッシュ\t差分\t");
	for (int mi = 0; mi < nMeth; mi++)
	{
		fprintf(fp, "\t通常\tLOOCV\t観測点差分\t比率 %%\tLOOCV差分\t比率 %%");
	}
	fprintf(fp, "\n");

	// データ行=====================================================================================
	char szUtf8Name[64] = "";	// szKNames未確保時に未初期化のまま%s出力しないよう空文字列で初期化（P1-4）
	for (int k = 0; k < nSt; k++)
	{
		const EvalStation&	es		= stations[k];
		const int			si		= es.si;
		const float			meshAlt	= DEM.pElevation[es.fullIdx];
		if (AMD.szKNames)
		{
			CHsConv::SjisToUtf8(AMD.szKNames[si], szUtf8Name, (int)sizeof(szUtf8Name));
		}
		fprintf(fp, "%d\t%s\t%.6f\t%.6f\t%d\t%d\t%.1f\t%.1f\t%.1f\t%.2f",
			AMD.numbers[si], szUtf8Name,
			AMD.lats[si], AMD.lons[si], es.py, es.px,
			AMD.alts[si], meshAlt, (meshAlt - AMD.alts[si]),
			es.fObs);
		for (int mi = 0; mi < nMeth; mi++)
		{
			const float vN = fNorm [mi * nSt + k];
			const float vL = fLOOCV[mi * nSt + k];
			if (isnan(vN))				{ fprintf(fp, "\t"); } else { fprintf(fp, "\t%.2f", vN); }
			if (isnan(vL))				{ fprintf(fp, "\t"); } else { fprintf(fp, "\t%.2f", vL); }
			if (isnan(vN))				{ fprintf(fp, "\t"); } else { fprintf(fp, "\t%.2f", es.fObs - vN); }
			if (isnan(vN) || es.fObs == 0.0f)
										{ fprintf(fp, "\t"); } else { fprintf(fp, "\t%.2f", (es.fObs - vN) / es.fObs * 100); }
			if (isnan(vN) || isnan(vL))	{ fprintf(fp, "\t"); } else { fprintf(fp, "\t%.2f", vN - vL); }
			if (isnan(vN) || isnan(vL) || vN == 0.0f)
										{ fprintf(fp, "\t"); } else { fprintf(fp, "\t%.2f", (vN - vL) / vN * 100); }
		}
		fprintf(fp, "\n");
	}
	fclose(fp);
	PRINTF("Output: %s  (%d stations)\n", strFilename.GetBuffer(), nSt);

	// 集計統計計算・出力===========================================================================
	{
		// ゾーン境界計算（ZoneClassifier に集約、5-B-8）-------------------------------------------
		ZoneClassifier	ZC;
		ZC.Init(DEM);

		// ZoneStat: ゾーン別累積値-----------------------------------------------------------------
		// インデックス: 0=全体, 1-3=緯度帯(南/中/北), 4-6=経度帯(西/中/東), 7-9=標高帯(低/中/高)
		const int	NZONES	= ZoneClassifier::NZONES;
		std::vector<ZoneStat>	statNorm (nMeth * NZONES, ZoneStat{});
		std::vector<ZoneStat>	statLOOCV(nMeth * NZONES, ZoneStat{});

		// 累積ループ===============================================================================
		for (int mi = 0; mi < nMeth; mi++)
		{
			ZoneStat*	zN	= &statNorm [mi * NZONES];
			ZoneStat*	zL	= &statLOOCV[mi * NZONES];
			AccumulateZoneStats(DEM, AMD, ZC, stations,
				&fNorm[mi * nSt], &fLOOCV[mi * nSt], nSt, zN, zL);
		}

		// サマリファイル出力=======================================================================
		CHsString strSumPath;
		strSumPath.Format("%s%s_eval_summary_%04d%02d%02d_%02d.txt",
			CFG.C.path.szResultPath, CFG.C.path.szStatFileKey, year, month, day, hour);
		FILE* fps = fopen(strSumPath, "wb");
		if (!fps)
		{
			PRINTF("Summary open failed: %s\n", strSumPath.GetBuffer());
		}
		else
		{
			// BOMは付与しない（VER.0.4.6.169、5-B-9対応）。
			// 他の TSV(.txt) 出力と一貫性を取るため UTF-8 BOMなしに統一。
			// Excel で開く場合はインポート時に UTF-8 を明示指定。

			// ゾーン名（境界値付き、ZoneClassifier に集約、5-B-8）
			char szZN[NZONES][64];
			ZC.FillZoneNames(szZN);

			// ヘッダ行-----------------------------------------------------------------------------
			// 平滑度（LapMean/Lap95p）はグリッド全体指標のため「全体」行のみ値を入れる（旧COMPAREから移植）
			// 1行目--------------------------------------------------------------------------------
			fprintf(fps,
				"手法\t区分\t"
				"通常\t\t\t\t\t\t\t"
				"LOOCV\t\t\t\t\t\t\t"
				"平滑度\n");
			// 2行目--------------------------------------------------------------------------------
			fprintf(fps,
				"\t\t"
				"N\tRMSE\tMAE\tMaxErr\tBias\tNSE\tr\t"
				"N\tRMSE\tMAE\tMaxErr\tBias\tNSE\tr\t"
				"LapMean\tLap95p\n");

			// データ行-----------------------------------------------------------------------------
			for (int mi = 0; mi < nMeth; mi++)
			{
				const int    meth = CFG.R.nEvalMethods[mi];
				const char*  nm   = (meth >= InterpMethodToInt(INTERP_IDW) && meth <= InterpMethodToInt(INTERP_KRIGING_OK)) ? szMethNames[meth] : "Unknown";
				const ZoneStat* zN = &statNorm [mi * NZONES];
				const ZoneStat* zL = &statLOOCV[mi * NZONES];
				WriteZoneStatRows(fps, nm, NULL, szZN, zN, zL, true, fLapMean[mi], fLapP95[mi]);
			}
			fclose(fps);
			PRINTF("Summary: %s\n", strSumPath.GetBuffer());
		}
	}

	// 後処理=======================================================================================
	FreeAMeDAS(AMD);
	PRINTF("=== Eval Interp complete ===\n");
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	RunOptimParams
// [機能]	補間パラメータ最適化モード（LOOCV RMSE最小化グリッドサーチ）
//			Phase1: Barnes/Barnes2P の kappa_fac スキャン
//			Phase2: Barnes2P の gamma スキャン（Phase1最適 kappa_fac 固定）
//			Phase3: RBF の rbf_sigma スキャン
//			Phase4: Shepard の idw_power スキャン
//			Phase5: IDW 単発評価（CalcWeight内でpower=2固定、参考値）
//			Phase6: Barnes の coast_L スキャン（旧 Eval_Coast_L を統合、VER.0.4.6.413）
// [引数]	DEM 	: DEMデータ（変化なし）
//			AN		: 解析バッファ
//			AMD		: AMeDAS観測データ（年月別にロード済みのもの）
//			CFG		: 動作定義
// [戻値]	なし
// [備考]	MODE=OPTIM_PARAMS。CONT_STARTで基準日時を指定。
//			各パラメータ点のRMSEは本番補間全グリッド再実行のLOOCV（EVAL_INTERPと同一方式）で算出。
//			Phase6 の coast_L は Phase1 最適 kappa_fac を適用した状態でスキャンする。
//			出力: {szResultPath}{szStatFileKey}eval_optimize_YYYYMMDD_HH.txt
//			      {szResultPath}{szStatFileKey}optim_result_YYYYMMDD_HH.txt（推奨CFG値）
// [作成]	2026/04/26
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void RunOptimParams(const DataDEM& DEM, DataAnal& AN, DataAMeDAS& AMD, const AppConfig& CFG)
{
	const DateTime	dt		= { CFG.R.nStartYear, CFG.R.nStartMonth, CFG.R.nStartDay, CFG.R.nStartHour };
	const int year  = dt.year;
	const int month = dt.month;
	const int day   = dt.day;
	const int hour  = dt.hour;
	PRINTF("\n=== Optim Params [%04d/%02d/%02d %02d:00] ===\n", dt.year, dt.month, dt.day, dt.hour);

	if (PrepareEvalModeData(DEM, AN, AMD, CFG.C, dt) < 0)
	{
		return;
	}
	CHsCrono crST;

	// d_nn² を保存（kappa_fac スキャン時の barnes_kappa 再計算用）
	const float d_nn_sq = (AN.interp.barnes_kappa_fac > 1e-6f)
	                    ? (AN.interp.barnes_kappa / AN.interp.barnes_kappa_fac)
	                    : 1.0f;

	// 有効観測点収集===============================================================================
	AN.interp.method = INTERP_UNKNOWN;
	ChgInterpMethod(DEM, AMD, AN, INTERP_BARNES);
	TemperatureInterpolation(DEM, AMD, AN, CFG.C, dt);

	std::vector<EvalStation>	stations;
	const int nSt = CollectValidEvalStations(DEM, AMD, stations);
	if (nSt == 0)
	{
		PRINTF("No valid stations.\n");
		FreeAMeDAS(AMD);
		return;
	}
	const int			idxD	= day - 1;

	// ゾーン境界（ZoneClassifier に集約、5-B-8）===================================================
	ZoneClassifier	ZC;
	ZC.Init(DEM);

	// ZoneStat（共有 ZoneStatAccum/ZoneStatFinal を使用、VER.0.4.6.413、5-B-8）====================
	const int NZONES = ZoneClassifier::NZONES;

	// LOOCV実行ラムダ（手法はAN.interp.method設定済み、パラメータ変更後に呼ぶ）====================
	auto DoLOOCV = [&](std::vector<ZoneStat>& zN, std::vector<ZoneStat>& zL)
	{
		AN.nbr.nPreMethod = INTERP_UNKNOWN;
		TemperatureInterpolation(DEM, AMD, AN, CFG.C, dt);
		std::vector<float>	fN(nSt);
		std::vector<float>	fL(nSt);
		for (int k = 0; k < nSt; k++)
		{
			fN[k]					= EvalStationTempFromAnal(AN, stations[k]);
		}
		for (int k = 0; k < nSt; k++)
		{
			fL[k]					= EvaluateOneStationLOOCV(DEM, AMD, AN, CFG.C, dt, stations[k], idxD, hour);
		}
		AccumulateZoneStats(DEM, AMD, ZC, stations, fN.data(), fL.data(), nSt, zN.data(), zL.data());
	};

	// ゾーン名（境界値付き、ZoneClassifier に集約、5-B-8）=========================================
	char szZN[NZONES][64];
	ZC.FillZoneNames(szZN);

	// eval_optimize ファイルオープン===============================================================
	CHsString strOptPath;
	strOptPath.Format("%s%s_eval_optimize_%04d%02d%02d_%02d.txt",
		CFG.C.path.szResultPath, CFG.C.path.szStatFileKey, year, month, day, hour);
	FILE* fp = fopen(strOptPath, "wb");
	if (!fp)
	{
		PRINTF("eval_optimize open failed: %s\n", strOptPath.GetBuffer());
		FreeAMeDAS(AMD);
		return;
	}
	// ヘッダ行=====================================================================================
	// 1行目----------------------------------------------------------------------------------------
	fprintf(fp,
		"手法\tパラメータ\t区分\t"
		"N_通常\t通常\t\t\t\t\t\tLOOCV\n");
	// 2行目----------------------------------------------------------------------------------------
	fprintf(fp,
		"\t\t\t"
		"N\tRMSE\tMAE\tMaxErr\tBias\tNSE\tr\t"
		"N\tRMSE\tMAE\tMaxErr\tBias\tNSE\tr\n");

	// 最良値追跡)==================================================================================
	struct BestVal
	{
		float param;
		double loocvRmse;
		int nValid;			// RMSE算出に使えた観測点数
	};
	BestVal bestBarnesKappa   = { 0.0f, 1e30, 0 };
	BestVal bestBarnes2PKappa = { 0.0f, 1e30, 0 };
	BestVal bestBarnes2PGamma = { 0.0f, 1e30, 0 };
	BestVal bestRbfSigma      = { 0.0f, 1e30, 0 };
	BestVal bestShepardPower  = { 0.0f, 1e30, 0 };
	BestVal bestIdw           = { 2.0f, 1e30, 0 };		// Phase5: IDW参考値（power固定2.0、VER.0.4.6.169、7-1対応）
	// CheckBestラムダ==============================================================================
	// 評価点数が違うRMSEは比較できないため、有効点数が多い候補を優先し、同数ならRMSEが小さい候補を採る
	auto CheckBest = [](BestVal& best, float param, double loocvRmse, int nValid)
	{
		if (nValid > best.nValid || (nValid == best.nValid && loocvRmse < best.loocvRmse))
		{
			best.param		= param;
			best.loocvRmse	= loocvRmse;
			best.nValid		= nValid;
		}
	};

	// Phase1: kappa_fac スキャン (Barnes / Barnes2P)===============================================
	PRINTF("\n--- Phase1: kappa_fac scan ---\n");
	const float kappa_fac_list[] = { 0.3f, 0.5f, 0.7f, 1.0f, 2.0f, 3.0f, 5.052f, 8.0f, 12.0f, 15.0f, 20.0f };
	const int   nKappa           = (int)(sizeof(kappa_fac_list) / sizeof(kappa_fac_list[0]));
	double	rmse;		// RMSE (Root Mean Squared Error：二乗平均平方根誤差)
	double	mae;		// MAE (Mean Absolute Error：平均絶対誤差)
	double	maxE;		// 最大誤差
	double	bias;		// バイアス/平均誤差
	double	nse;		// NSE (Nash-Sutcliffe Efficiency：ナッシュ・サトクリフ効率)
	double 	r;			// 相関係数/決定係数
	for (int ki = 0; ki < nKappa; ki++)
	{
		const float		kf			= kappa_fac_list[ki];
		AN.interp.barnes_kappa_fac	= kf;
		AN.interp.barnes_kappa		= d_nn_sq * kf;
		char szParam[32];
		sprintf(szParam, "kappa_fac=%.3f", kf);
		PRINTF("  %s\n", szParam);
		// Barnes-----------------------------------------------------------------------------------
		// ChgInterpMethodは同一手法で早期リターンするため、前イテレーションの
		// 手法状態を明示的にチェックして切り替える
		{
			if (AN.interp.method != INTERP_BARNES)
			{
				ChgInterpMethod(DEM, AMD, AN, INTERP_BARNES);
			}
			std::vector<ZoneStat>	zN(NZONES, ZoneStat{});
			std::vector<ZoneStat>	zL(NZONES, ZoneStat{});
			DoLOOCV(zN, zL);
			WriteZoneStatRows(fp, "Barnes", szParam, szZN, zN.data(), zL.data(), false, NAN, NAN);
			ZoneStatFinal(zL[0], rmse, mae, maxE, bias, nse, r);
			CheckBest(bestBarnesKappa, kf, rmse, zL[0].N);
		}
		// Barnes2P---------------------------------------------------------------------------------
		{
			if (AN.interp.method != INTERP_BARNES2PASS)
			{
				ChgInterpMethod(DEM, AMD, AN, INTERP_BARNES2PASS);
			}
			std::vector<ZoneStat>	zN(NZONES, ZoneStat{});
			std::vector<ZoneStat>	zL(NZONES, ZoneStat{});
			DoLOOCV(zN, zL);
			WriteZoneStatRows(fp, "Barnes2P", szParam, szZN, zN.data(), zL.data(), false, NAN, NAN);
			ZoneStatFinal(zL[0], rmse, mae, maxE, bias, nse, r);
			CheckBest(bestBarnes2PKappa, kf, rmse, zL[0].N);
		}
	}
	// Phase1後: kappa_fac を Barnes 最適値に設定)==================================================
	AN.interp.barnes_kappa_fac		= bestBarnesKappa.param;
	AN.interp.barnes_kappa			= d_nn_sq * bestBarnesKappa.param;

	// Phase2: gamma スキャン (Barnes2P、Phase1最適 kappa_fac 固定)=================================
	PRINTF("\n--- Phase2: gamma scan (Barnes2P, kappa_fac=%.3f) ---\n", bestBarnes2PKappa.param);
	AN.interp.barnes_kappa_fac		= bestBarnes2PKappa.param;
	AN.interp.barnes_kappa			= d_nn_sq * bestBarnes2PKappa.param;
	const float		gamma_list[]	= { 0.1f, 0.2f, 0.3f, 0.5f };
	const int		nGamma			= (int)(sizeof(gamma_list) / sizeof(gamma_list[0]));
	for (int gi = 0; gi < nGamma; gi++)
	{
		const float		gv		= gamma_list[gi];
		AN.interp.barnes_gamma	= gv;
		char szParam[32];
		sprintf(szParam, "gamma=%.2f", gv);
		PRINTF("  %s\n", szParam);
		if (gi == 0)
		{
			AN.interp.method = INTERP_UNKNOWN;
			ChgInterpMethod(DEM, AMD, AN, INTERP_BARNES2PASS);
		}
		std::vector<ZoneStat> zN(NZONES, ZoneStat{}), zL(NZONES, ZoneStat{});
		DoLOOCV(zN, zL);
		WriteZoneStatRows(fp, "Barnes2P", szParam, szZN, zN.data(), zL.data(), false, NAN, NAN);
		ZoneStatFinal(zL[0], rmse, mae, maxE, bias, nse, r);
		CheckBest(bestBarnes2PGamma, gv, rmse, zL[0].N);
	}
	AN.interp.barnes_gamma = CFG.C.interp.fBarnesGamma;

	// Phase3: rbf_sigma スキャン (RBF)=============================================================
	PRINTF("\n--- Phase3: rbf_sigma scan ---\n");
	const float sigma_list[] = { 10000.f, 20000.f, 30000.f, 50000.f, 80000.f, 100000.f, 150000.f };
	const int   nSigma       = (int)(sizeof(sigma_list) / sizeof(sigma_list[0]));
	for (int sgi = 0; sgi < nSigma; sgi++)
	{
		const float sv = sigma_list[sgi];
		AN.interp.rbf_sigma = sv;
		char szParam[32];
		sprintf(szParam, "rbf_sigma=%.0f", sv);
		PRINTF("  %s\n", szParam);
		if (sgi == 0)
		{
			AN.interp.method = INTERP_UNKNOWN;
			ChgInterpMethod(DEM, AMD, AN, INTERP_RBF_GAUSS);
		}
		std::vector<ZoneStat> zN(NZONES, ZoneStat{}), zL(NZONES, ZoneStat{});
		DoLOOCV(zN, zL);
		WriteZoneStatRows(fp, "RBF", szParam, szZN, zN.data(), zL.data(), false, NAN, NAN);
		ZoneStatFinal(zL[0], rmse, mae, maxE, bias, nse, r);
		CheckBest(bestRbfSigma, sv, rmse, zL[0].N);
	}
	AN.interp.rbf_sigma = CFG.C.interp.fRbfSigma;

	// Phase4: idw_power スキャン (Shepard)=========================================================
	// IDWはCalcWeight内でpower=2固定（idw_powerを参照しない）のためShepardのみスキャン。
	// IDW自体は Phase5 で単発評価し参考値として記録（VER.0.4.6.169、7-1対応）。
	PRINTF("\n--- Phase4: idw_power scan (Shepard, IDWはPhase5で単発評価) ---\n");
	const float power_list[] = { 1.0f, 1.5f, 2.0f, 2.5f, 3.0f };
	const int   nPower       = (int)(sizeof(power_list) / sizeof(power_list[0]));
	for (int pi = 0; pi < nPower; pi++)
	{
		const float	pv		= power_list[pi];
		AN.interp.idw_power	= pv;
		char szParam[32];
		sprintf(szParam, "idw_power=%.2f", pv);
		PRINTF("  %s\n", szParam);
		if (pi == 0)
		{
			AN.interp.method = INTERP_UNKNOWN;
			ChgInterpMethod(DEM, AMD, AN, INTERP_SHEPARD);
		}
		std::vector<ZoneStat>	zN(NZONES, ZoneStat{});
		std::vector<ZoneStat>	zL(NZONES, ZoneStat{});
		DoLOOCV(zN, zL);
		WriteZoneStatRows(fp, "Shepard", szParam, szZN, zN.data(), zL.data(), false, NAN, NAN);
		ZoneStatFinal(zL[0], rmse, mae, maxE, bias, nse, r);
		CheckBest(bestShepardPower, pv, rmse, zL[0].N);
	}
	AN.interp.idw_power = CFG.C.interp.fIdwPower;

	// Phase5: IDW 単発評価（参考値、VER.0.4.6.169、7-1対応）=======================================
	// IDW は CalcWeight 内で power=2.0 固定のため、idw_power 値は結果に影響しない。
	// Shepard との性能比較を可能にするため参考値として1回のみ LOOCV を実行する。
	PRINTF("\n--- Phase5: IDW evaluation (固定 power=2.0、参考値) ---\n");
	{
		AN.interp.method = INTERP_UNKNOWN;
		ChgInterpMethod(DEM, AMD, AN, INTERP_IDW);
		std::vector<ZoneStat>	zN(NZONES, ZoneStat{});
		std::vector<ZoneStat>	zL(NZONES, ZoneStat{});
		DoLOOCV(zN, zL);
		WriteZoneStatRows(fp, "IDW", "power=2.0(fixed)", szZN, zN.data(), zL.data(), false, NAN, NAN);
		ZoneStatFinal(zL[0], rmse, mae, maxE, bias, nse, r);
		bestIdw.loocvRmse = rmse;					// param は固定 2.0
	}

	// Phase6: coast_L scan (Barnes、旧 Eval_Coast_L を統合、VER.0.4.6.413)=========================
	// 旧 Eval_Coast_L（手計算LOOCV・地形補正非反映）を廃し、本番補間ベースの DoLOOCV に統合。
	// DoLOOCV が毎回 nPreMethod=UNKNOWN で BuildWeightTable を再実行するため coast_L 変更が反映される。
	PRINTF("\n--- Phase6: coast_L scan (Barnes) ---\n");
	const float	coastL_list[]	= { 0.0f, 20000.0f, 30000.0f, 50000.0f, 80000.0f, 120000.0f };
	const int	nCoastL			= (int)(sizeof(coastL_list) / sizeof(coastL_list[0]));
	const float	savedCoastL		= AN.interp.coast_L;	// CFGは変更せず、AN側の補間実効値だけをスキャン中に一時変更する
	BestVal		bestCoastL		= { savedCoastL, 1e30, 0 };
	// coast_L は推奨 Barnes 設定（Phase1 最適 kappa_fac）の下で評価し、推奨CFGの前提を一致させる
	AN.interp.barnes_kappa_fac	= bestBarnesKappa.param;
	AN.interp.barnes_kappa		= d_nn_sq * bestBarnesKappa.param;
	for (int ci = 0; ci < nCoastL; ci++)
	{
		AN.interp.coast_L = coastL_list[ci];
		char szParam[32];
		sprintf(szParam, "coast_L=%.0f", coastL_list[ci]);
		PRINTF("  %s\n", szParam);
		if (ci == 0)
		{
			AN.interp.method = INTERP_UNKNOWN;
			ChgInterpMethod(DEM, AMD, AN, INTERP_BARNES);
		}
		std::vector<ZoneStat>	zN(NZONES, ZoneStat{});
		std::vector<ZoneStat>	zL(NZONES, ZoneStat{});
		DoLOOCV(zN, zL);
		WriteZoneStatRows(fp, "Barnes", szParam, szZN, zN.data(), zL.data(), false, NAN, NAN);
		ZoneStatFinal(zL[0], rmse, mae, maxE, bias, nse, r);
		CheckBest(bestCoastL, coastL_list[ci], rmse, zL[0].N);
	}
	AN.interp.coast_L = savedCoastL;	// スキャン後にAN側の補間実効値を元へ戻す

	fclose(fp);
	PRINTF("eval_optimize: %s\n", strOptPath.GetBuffer());

	// 推奨CFG出力==================================================================================
	CHsString strResPath;
	strResPath.Format("%s%s_optim_result_%04d%02d%02d_%02d.txt",
		CFG.C.path.szResultPath, CFG.C.path.szStatFileKey, year, month, day, hour);
	FILE* fr = fopen(strResPath, "wb");
	if (fr)
	{
		fprintf(fr,
			"; === 推奨CFG設定値 (OPTIM_PARAMS結果) ===\n"
			"; DEM     : %s\n"
			"; Date    : %04d/%02d/%02d %02d:00\n"
			"; Stations: %d\n"
			";\n"
			"; 手法         LOOCV_RMSE   最適パラメータ\n"
			"; Barnes       %.4f      kappa_fac=%.3f\n"
			"; Barnes2P     %.4f      kappa_fac=%.3f  gamma=%.2f\n"
			"; RBF          %.4f      rbf_sigma=%.0f\n"
			"; Shepard      %.4f      idw_power=%.2f\n"
			"; IDW          %.4f      (固定 power=2.0、最適化対象外、Shepardとの比較用参考値)\n"
			"; coast_L      %.4f      coast_L=%.0f (Barnes)\n"
			";\n"
			"[INTERP]\n"
			"BARNES_KAPPA_FAC = %.3f\n"
			"BARNES_GAMMA     = %.2f\n"
			"RBF_SIGMA        = %.0f\n"
			"IDW_POWER        = %.2f\n"
			"COAST_L          = %.0f\n",
			CFG.C.path.szDemPath,
			year, month, day, hour, nSt,
			bestBarnesKappa.loocvRmse,   bestBarnesKappa.param,
			bestBarnes2PGamma.loocvRmse, bestBarnes2PKappa.param, bestBarnes2PGamma.param,
			bestRbfSigma.loocvRmse,      bestRbfSigma.param,
			bestShepardPower.loocvRmse,  bestShepardPower.param,
			bestIdw.loocvRmse,
			bestCoastL.loocvRmse,        bestCoastL.param,
			bestBarnesKappa.param,
			bestBarnes2PGamma.param,
			bestRbfSigma.param,
			bestShepardPower.param,
			bestCoastL.param);
		// 境界警告チェック-------------------------------------------------------------------------
		bool bAnyWarn = false;
		auto CheckBound = [&](const char* meth, const char* pname, float bst, float lo, float hi)
		{
			const char* side = nullptr;
			if      (bst == lo)		{ side = "下限"; }
			else if (bst == hi)		{ side = "上限"; }
			if (side)
			{
				char szW[256];
				sprintf(szW, "; *** WARNING: %s %s=%.4g がスキャン%s値 (範囲拡大を検討) ***\n",
					meth, pname, bst, side);
				fprintf(fr, "%s", szW);
				PRINTF("*** %s %s=%.4g がスキャン%s値 (範囲拡大を検討)\n", meth, pname, bst, side);
				bAnyWarn = true;
			}
		};
		fprintf(fr, ";\n");
		CheckBound("Barnes",	"kappa_fac",	bestBarnesKappa.param,		kappa_fac_list[0],	kappa_fac_list[nKappa - 1]);
		CheckBound("Barnes2P",	"kappa_fac",	bestBarnes2PKappa.param,	kappa_fac_list[0],	kappa_fac_list[nKappa - 1]);
		CheckBound("Barnes2P",	"gamma",		bestBarnes2PGamma.param,	gamma_list[0],		gamma_list[nGamma - 1]);
		CheckBound("RBF",		"rbf_sigma",	bestRbfSigma.param,			sigma_list[0],		sigma_list[nSigma - 1]);
		CheckBound("Shepard",	"idw_power",	bestShepardPower.param,		power_list[0],		power_list[nPower - 1]);
		CheckBound("Barnes",	"coast_L",		bestCoastL.param,			coastL_list[0],		coastL_list[nCoastL - 1]);
		if (!bAnyWarn)
		{
			fprintf(fr, "; (境界警告なし)\n");
		}
		fclose(fr);
		PRINTF("optim_result : %s\n", strResPath.GetBuffer());
	}

	// 後処理=======================================================================================
	FreeAMeDAS(AMD);
	PRINTF("=== Optim Params complete ===\n");
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	SetProjDataPath
// [機能]	PROJのデータ（proj.db）の場所を決めてGDALへ設定する
// [引数]	なし
// [戻値]	なし
// [備考]	実行ファイルと同じ場所の proj フォルダ、環境変数 PROJ_DATA / PROJ_LIB、ビルド時の場所の順に探す。
//			見つからない場合は設定せず、PROJの既定の探索に任せる
// [作成]	2026/12/29	Claude（VER.0.4.8.004）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void SetProjDataPath()
{
	char			szDir[1024]	= "";
	VSIStatBufL		St;
	#ifdef _WIN32
	const DWORD		nLen	= GetModuleFileNameA(nullptr, szDir, (DWORD)sizeof(szDir));
	#else
	const ssize_t	nLen	= readlink("/proc/self/exe", szDir, sizeof(szDir) - 1);
	#endif
	if (nLen > 0 && (size_t)nLen < sizeof(szDir))
	{
		const std::string	strBundled	= std::string(CPLGetPath(szDir)) + "/proj";
		if (VSIStatL((strBundled + "/proj.db").c_str(), &St) == 0)
		{
			const char* const	aszPath[]	= { strBundled.c_str(), nullptr };
			OSRSetPROJSearchPaths(aszPath);
			return;
		}
	}
	if (getenv("PROJ_DATA") || getenv("PROJ_LIB"))
	{
		return;
	}
	if (VSIStatL(PATH_CPL_PRJ "/proj.db", &St) == 0)
	{
		const char* const	aszPath[]	= { PATH_CPL_PRJ, nullptr };
		OSRSetPROJSearchPaths(aszPath);
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	main
// [機能]	AMeDAS気温解析のmain関数
// [引数]	argc,argv
// [戻値]	AMT_EXIT_COMPLETE:完了 / AMT_EXIT_FAILED:失敗 / AMT_EXIT_PARTIAL:一部完了
// [備考]	なし
// [作成]	2026/03/20	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int main(int argc, char *argv[])
{
	// ログ設定=====================================================================================
	// teeを使っていなくても、ログファイルに同時出力するようにする
	char szVER[] = "VER.0.5.1.0";
	g_LF.Open(argv[0], "log");
	PRINTF("%s\n",szVER);

//	omp_set_num_threads(6);
	// スレッドをビジーウェイトさせない（後続処理のCPUリソース競合を防ぐ）
	#if defined(_OPENMP) && defined(__clang__)	// LLVMのOpenMPだけにある関数
	kmp_set_blocktime(0);  // IntelLibOMP: 0=すぐスリープ
	#endif
	// 現在の環境（clang/LLVM OpenMP）の最良はomp_set_num_threads()なし、kmp_set_blocktime(0);
	// 250mメッシュ、日本全国／北海道ともに

	CHsCrono crALL;
	CHsCrono crST;
	crALL.Reset();

	// 各種ライブラリ関連初期化=====================================================================
	SetProjDataPath();
	GDALAllRegister();
	blosc2_init();

	// 設定読み込み=================================================================================
	AppConfig CFG;
	InitAppConfig(CFG);
	// CFGは1つだけ指定する（複数CFG連続実行は廃止、VER.0.4.6.511）。
	// 運用はログ分割の都合で単独CFG複数回起動へ移行済み。1プロセス内のcfg間
	// グローバル状態リセット漏れ（処理時間TMD等）を構造的に防ぐため単独化する。
	if (argc < 2)
	{
		PRINTF("使用するCFGファイルの指定が必要です\n");
		return AMT_EXIT_FAILED;
	}
	if (argc > 2)
	{
		PRINTF("CFGは1つだけ指定してください（指定数=%d）。\n", argc - 1);
		return AMT_EXIT_FAILED;
	}
	if (!LoadConfig(argv[1], CFG))
	{
		PRINTF("CFGファイルの異常で停止します\n");
		return AMT_EXIT_FAILED;
	}
	// RunMode別固定値は LoadConfig 末尾の ApplyRunModeFixedConfig で適用済み（Phase7-A）
	PrintCFG(CFG);

	// その他準備===================================================================================
	if (!HsIsValidPathText(CFG.C.path.szResultPath, true) ||
		!HsIsValidPathText(CFG.C.path.szFileKey, true) ||
		!HsIsValidPathText(CFG.C.path.szStatFileKey, true))
	{
		PRINTF("Error: RESULT_PATH / FILE_KEY / FILE_KEY_ST の文字コードが不正です。CFGはUTF-8で保存してください\n");
		return AMT_EXIT_FAILED;
	}
	if (!HsCanUsePath(CFG.C.path.szResultPath))
	{
		PRINTF("Error: この環境では日本語等を含む RESULT_PATH を使用できません（Windows 10 1903以降が必要）: %s\n", CFG.C.path.szResultPath);
		return AMT_EXIT_FAILED;
	}
	if (HsPathExistCheck(CFG.C.path.szResultPath) < 0)		// 結果格納先チェック
	{
		PRINTF("Error: RESULT_PATH を使用できません: %s\n", CFG.C.path.szResultPath);
		return AMT_EXIT_FAILED;
	}
	if (CFG.C.grd.nOutGRD == 1)
	{
		// 結果（バイナリデータ）格納先チェック
		MakeSubDir(CFG.C, (CFG.C.anal.nAnalOptFlow < 1) ? "BIN_TEMP" : "BIN_DATA");
	}

	// 出力初期化===================================================================================
	InitProcTimeMeas(CFG.C, CFG.R);					// 処理時間計測の準備
	InitAllTextOut(CFG.C, CFG.R);					// 解析結果出力ファイル初期化

	// DEM初期化====================================================================================
	crST.Reset();
	DataDEM DEM;
	if (InitDEM(DEM, CFG.C.path.szDemPath) < 0)
	{
		PRINTF("Load DEM Failed\n");
		blosc2_destroy();	// GDAL/Blosc2初期化後の早期returnでも終了処理を対称化（リファクタリング⑦ P3-2）
		return AMT_EXIT_FAILED;
	}
	CalcCoastDist(DEM);
	InitTerrainDEM(DEM, CFG.C);
	PRINTF("DEM Init : %.3f sec.\n", crST.sec());

	// 解析用データ定義=============================================================================
	// ANAL は ~190KB と大きいため static（.bss）確保でスタック逼迫を回避（8-6）。
	// 単独cfg実行・main単一スレッドにつき再入なし。memset で0クリア後に InitAnal を呼ぶ。
	static DataAnal	ANAL;
	DataFlow		FLOW;
	DataAMeDAS		AMD;
	memset(&ANAL, 0, sizeof(ANAL));
	memset(&AMD, 0, sizeof(AMD));
	// RunMode別の固定値は LoadConfig 末尾の ApplyRunModeFixedConfig で適用済み（Phase7-A）

	// 解析用データ初期化===========================================================================
	if (InitAnal(DEM, ANAL, CFG.C) < 0)
	{
		PRINTF("InitAnal() Fault!!\n");
		FreeDEM(DEM);
		blosc2_destroy();
		return AMT_EXIT_FAILED;
	}
	PRINTF("End InitAnal()\n");
	if (InitFlow(DEM, FLOW, CFG.C) < 0)
	{
		PRINTF("InitFlow() Fault!!\n");
		FreeAnal(ANAL);
		FreeDEM(DEM);
		blosc2_destroy();
		return AMT_EXIT_FAILED;
	}
	PRINTF("End InitFlow()\n");

	PRINTF("\n=== [%s] %04d/%02d Mode=%d ===\n",
		   CFG.C.path.szFileKey, CFG.R.nStartYear, CFG.R.nStartMonth, CFG.R.nRunMode);

	// 処理分岐=====================================================================================
	int nExitCode = AMT_EXIT_COMPLETE;
	switch (CFG.R.nRunMode)
	{
	case RUN_MODE_CONTINUOUS:		nExitCode = RunContinuous(DEM, ANAL, FLOW, AMD, CFG);	break;
	case RUN_MODE_MULTI_YEAR:		nExitCode = RunMultiYear(DEM, ANAL, FLOW, AMD, CFG);		break;
	// RUN_MODE_PARAM_SCAN_DEPRECATED / RUN_MODE_COMPARE_DEPRECATED は LoadConfigRun でエラー扱い
	case RUN_MODE_VALUE_SURVEY:		RunValueSurvey(DEM, ANAL, AMD, CFG);		break;
	case RUN_MODE_EVAL_INTERP:		RunEvalInterp(DEM, ANAL, AMD, CFG);			break;
	case RUN_MODE_OPTIM_PARAMS:		RunOptimParams(DEM, ANAL, AMD, CFG);		break;
	case RUN_MODE_AREA_CHAR:		RunAreaChar(DEM, ANAL, AMD, CFG);			break;
	case RUN_MODE_ST_NBR_EVAL:		RunStNbrEval(DEM, ANAL, FLOW, AMD, CFG);	break;
	}

	// 解析用データ開放=============================================================================
	FreeAnal(ANAL);
	FreeFlow(FLOW);
	FreeAMeDAS(AMD);

	// 後処理=======================================================================================
	FreeDEM(DEM);
	blosc2_destroy();
	if (nExitCode == AMT_EXIT_COMPLETE)
	{
		PRINTF("\nAll processing finished : %.3f sec.\n", crALL.sec());
	}
	else if (nExitCode == AMT_EXIT_FAILED)
	{
		PRINTF("\nProcessing failed : %.3f sec.\n", crALL.sec());
	}
	else
	{
		PRINTF("\nProcessing partially completed : %.3f sec.\n", crALL.sec());
	}

	// ログをRESULT_PATHへ転記（stat系/TMDと同ステム GetRunStemName、全体終了メッセージ含む）======
	CHsString strLogDest = GetRunStemName(CFG.C, CFG.R);
	strLogDest += ".log";
	if (!g_LF.MoveTo(strLogDest))
	{
		PRINTF("Log MoveTo failed: %s\n", strLogDest.GetBuffer());
		if (nExitCode == AMT_EXIT_COMPLETE)
		{
			nExitCode = AMT_EXIT_PARTIAL;
		}
	}
	return nExitCode;
}
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	End of Code
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
