//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	装置		:	AMT(Advanced Mesh Temperature）解析システム
//	ファイル名	:	AnalConfig.cpp
//	目的		:	設定読込・実行設定関連関数
//	作成		:	2026/06/14	Codex（P2-5）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#include <string>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <limits.h>
#include <immintrin.h>

#pragma warning(disable : 4996)
#pragma clang diagnostic ignored "-Wunused-value"

#include "HsCommon.h"
#include "TMD.h"
#include "AMTCore.h"

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的	:	AnalCore.cpp から設定読込系を分離（P2-5）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitConfigCore
// [機能]	共通解析条件設定構造体（ConfigCore）の既定値を設定
// [引数]	CFG	: 格納先
// [戻値]	なし
// [備考]	LoadConfigCore() は未記載キーについて本関数の既定値を維持する
// [作成]	2026/03/22	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void InitConfigCore(ConfigCore& CFG)
{
	memset(&CFG, 0, sizeof(CFG));
	// [INTERP]
	CFG.interp.nInterpMethod				= InterpMethodToInt(INTERP_BARNES); // 気温補間方法
	CFG.interp.fCoastL						= 20000.0f;
	CFG.interp.fIdwPower					= 1.5f;
	CFG.interp.fRbfSigma					= 80000.0f;
	CFG.interp.fBarnesKappaFac				= 2.0f;
	CFG.interp.fBarnesGamma				= 0.3f;
	// [EXT_ANAL] 追加解析
	CFG.anal.nAnalProb					= 0;
	CFG.anal.nAnalCentroid				= 0;
	CFG.anal.nAnalAreaStat				= 0;			// エリア統計分析、0:無効、1:有効
	CFG.anal.nAnalAreaHist				= 0;			// エリアヒストグラム分析、0:無効、1:有効
	CFG.anal.nAnalOptFlow				= 0;			// オプティカルフロー、0:なし、1：勾配法ベクトル解、2:Horn-Schunck法
	// [OUTPUT]
	CFG.log.nOutLog_Debug				= 0;			// デバッグレベルの出力
	CFG.log.nOutLog_Comment				= 1;			// 解析条件コメント出力（0=無効、1=有効）
	CFG.log.nOutLog_Time				= 1;			// 実行時間表示
	CFG.log.nOutLog_KeyTime				= 0;			// 数値評価結果表示
	CFG.log.nOutLog_StDat				= 0;			// 観測点別気温ログNetCDF出力
	CFG.log.nStNbrDumpCount				= 0;			// 観測点近傍ダンプ日時数
	InitOutputRenderDefaults();						// PNG文字描画・凡例設定の初期化
	// [OUTPUT_VECTOR] ベクトル解析設定
	CFG.gpkg.nOutGPKG_Flow				= 0;			// フロー解析結果（Vector）出力（0:無効、1:有効）
	CFG.gpkg.nCfgGPKG_Thinning			= 6;			// ベクトル解析時間間引き率（例:6なら6時間に1ステップ出力）
	CFG.gpkg.nCfgGPKG_ThinningXY			= 20;			// ベクトル解析出力空間間引き距離（例:20なら20メッシュに1点出力）
	// [OUTPUT_GEOTIFF] GeoTIFF出力関連設定
	CFG.geotiff.nOutGeoTIFF_Base			= 0; 			// 陸マスクなど確認用
	CFG.geotiff.nOutGeoTIFF_Temp			= 0;			// 気温解析結果GeoTIFF出力
	CFG.geotiff.nOutGeoTIFF_Flow			= 0;			// フロー結果GeoTIFF出力
	CFG.geotiff.nOutGeoTIFF_Prob			= 0;			// 気温閾値確率分析結果GeoTIFF出力
	CFG.geotiff.nOutGeoTIFF_Cont			= 0;			// 気温境界面マスクGeoTIFF出力（0:無効、1:有効）
	CFG.geotiff.nCfgGeoTIFF_Thinning		= 6;			// GeoTIFF出力時間間引き率（例:6なら6時間に1ステップ出力）
	CFG.geotiff.nCfgGeoTIFF_ThinningXY		= 1;			// GeoTIFF出力空間間引き距離（例:1なら全メッシュ、20なら20メッシュに1点出力）
	// [OUTPUT_PNG] PNG出力関連設定
	CFG.png.nOutPNG_Temp				= 0;			// 気温補間PNG出力（0:無効、1:気温PNGと等温線PNGを別出力、2:気温+等温線マージ出力）
	CFG.png.nCfgPNG_TempMin				= -40;			// 気温PNG画像最低気温
	CFG.png.nCfgPNG_TempMax				= 40;			// 気温PNG画像最高気温
	CFG.png.nOutPNG_Prob				= 0;			// 気温閾値確率分析結果PNG出力
	CFG.png.nOutPNG_Cont				= 0;			// 等温線PNG出力（0:無効、1:有効、nOutPNG_Temp==1時のみ有効）
	CFG.png.nCfgPNG_Engine				= 0;			// PNG出力エンジン（0:libpng、1:並列zlib）
	// [OUTPUT_GRD] バイナリファイル出力関連設定
	CFG.grd.nOutGRD						= 1;			// GRDバイナリ出力
	CFG.grd.nCfgGRD_Thinning			= 1;			// GRD出力時間間引き率（例:6なら6時間に1ステップ出力）
	// [OUTPUT_GRD] 出力チャンネル既定（cfg未記載時のデフォルト全ch、3-3で InitAppConfig から移設）
	CFG.grd.nGrdChNum					= 7;
	strncpy(CFG.grd.szGrdChTags[0], "TEMP",			GRD_CH_TAGNAME_LEN - 1);
	strncpy(CFG.grd.szGrdChTags[1], "FLOWU",		GRD_CH_TAGNAME_LEN - 1);
	strncpy(CFG.grd.szGrdChTags[2], "FLOWV",		GRD_CH_TAGNAME_LEN - 1);
	strncpy(CFG.grd.szGrdChTags[3], "MAGNITUDE",	GRD_CH_TAGNAME_LEN - 1);
	strncpy(CFG.grd.szGrdChTags[4], "DIVERG",		GRD_CH_TAGNAME_LEN - 1);
	strncpy(CFG.grd.szGrdChTags[5], "VORTICITY",	GRD_CH_TAGNAME_LEN - 1);
	strncpy(CFG.grd.szGrdChTags[6], "BOUND",		GRD_CH_TAGNAME_LEN - 1);
	// [TEMP_HIST] 気温ヒストグラム出力設定
	CFG.tempHist.nTempHistMin				= -50;			// 出力BIN最低気温[℃]
	CFG.tempHist.nTempHistMax				= 50;			// 出力BIN最高気温[℃]
	CFG.tempHist.nTempHistBin				= 1;			// 出力BIN幅[℃]
	CFG.tempHist.nTempHistOutHour			= 1;			// hourly出力有効
	CFG.tempHist.nTempHistOutDay				= 1;			// daily出力有効
	CFG.tempHist.nTempHistOutMth				= 1;			// monthly出力有効
	CFG.tempHist.nTempHistOutAll				= 1;			// total出力有効
	CFG.tempHist.nTempHistNumDec				= 1;			// ヒストグラム出力小数点以下桁数
	CFG.tempHist.nTempHistCntFg				= 0;			// ピクセルカウントを出力するかどうか（0=無効、1=有効）
	CFG.tempHist.nThinningTPH				= 1;			// 気温ヒストグラム時間間引き率
	// [TEMP_STAT] 気温統計情報出力設定
	CFG.tempStat.nTempStatOutHour			= 1;			// hourly出力（0:無効、1:TXT、2:NC、3:TXT+NC）
	CFG.tempStat.nTempStatOutDay				= 1;			// daily TXT出力（0:無効、1:有効）
	CFG.tempStat.nTempStatOutMth				= 1;			// monthly TXT出力（0:無効、1:有効）
	CFG.tempStat.nTempStatOutAll				= 1;			// total TXT出力（0:無効、1:有効）
	CFG.tempStat.nTempStatNumDec				= 1;			// 統計情報出力小数点以下桁数
	CFG.tempStat.nThinningTPS				= 1;			// 気温統計時間間引き率
	// [THRESHOLD_ANAL] 閾値分析出力設定
	CFG.thrOut.nThrHourOut					= 1;			// hourly出力（0:無効、1:TXT、2:NC、3:TXT+NC）
	CFG.thrOut.nThrCntFg					= 0;			// ピクセル数ブロック出力（デフォルト無効）
	CFG.thrOut.nThrNumDec					= 1;			// 比率小数点以下桁数
	CFG.thrOut.nThrLoOut					= 1;			// 月別T<閾値出力（デフォルト有効）
	CFG.thrOut.nThrHiOut					= 1;			// 月別T≥閾値出力（デフォルト有効）
	CFG.thrOut.nThinningTHR				= 1;			// 閾値分析時間間引き率（デフォルト1=全ステップ出力）

	// [THRESHOLD]
	CFG.threshold.nCntThresholds				= 0;
	// [AREA] デフォルト: エリアなし（cfg未設定時は集計しない）
	CFG.area.nAreas						= 0;
	memset(CFG.area.areaDefs, 0, sizeof(CFG.area.areaDefs));
	// [POI] デフォルト: POIなし
	CFG.poi.nPOIs						= 0;
	memset(CFG.poi.poiDefs, 0, sizeof(CFG.poi.poiDefs));
	CFG.poi.nPoiSearchR					= 50;			// 最近傍境界探索半径デフォルト50px
	// [RUN] 並列スライス数
	CFG.exec.nParallelSlices				= 1;			// デフォルト逐次処理
	CFG.exec.nNbrFloatMode				= 3;			// デフォルト float版
	CFG.exec.nAltWCache					= 0;			// 高度補正重みの時刻帯キャッシュ（0:無効、1:有効）
	CFG.anal.nProbAnnual					= 0;			// 確率分析の全期間バッファ確保（0=無効/省メモリ、1=有効）
	// [PROB] デフォルト: 無効（明示的にONした場合のみ確率マップ集計）
	CFG.anal.nAnalProb					= 0; // 0=無効
	// [LAPSE] 高度補正テーブル（5緯度帯×4季節×4時刻帯、単位℃/m）
	CFG.lapse.nLapseEstMode				= 0;			// 0=既存TABLE, 1=月別推定, 2=月別×時刻別推定
	// 緯度ゾーン境界（昇順4値で5ゾーン分割）
	// デフォルト: 33/40/999/999 → 実質3ゾーン（旧設計との互換）
	CFG.lapse.lapse_lat_zone[0]			= 33.0f;		// ゾーン0/1境界
	CFG.lapse.lapse_lat_zone[1]			= 40.0f;		// ゾーン1/2境界
	CFG.lapse.lapse_lat_zone[2]			= 999.0f;		// ゾーン2/3境界（実質無効）
	CFG.lapse.lapse_lat_zone[3]			= 999.0f;		// ゾーン3/4境界（実質無効）
	// 季節開始月デフォルト
	CFG.lapse.lapse_spring_month			= 3;
	CFG.lapse.lapse_summer_month			= 6;
	CFG.lapse.lapse_autumn_month			= 9;
	// 時刻帯デフォルト（1帯=時刻帯なし、4帯時: 6/11/17/22）
	CFG.lapse.lapse_n_bands				= 1;
	CFG.lapse.lapse_hour_th[0]			= 6;
	CFG.lapse.lapse_hour_th[1]			= 11;
	CFG.lapse.lapse_hour_th[2]			= 17;
	CFG.lapse.lapse_hour_th[3]			= 22;
	// 補正値デフォルト（band0のみ設定、band1-3は0.0fのままで「帯なし」と同一動作）
	// ゾーン1(南帯): 冬/春/夏/秋
	CFG.lapse.lapse_rate_table[0][0][0]	= -0.0055f;
	CFG.lapse.lapse_rate_table[0][1][0]	= -0.0060f;
	CFG.lapse.lapse_rate_table[0][2][0]	= -0.0070f;
	CFG.lapse.lapse_rate_table[0][3][0]	= -0.0062f;
	// ゾーン2(中帯): 冬/春/夏/秋
	CFG.lapse.lapse_rate_table[1][0][0]	= -0.0050f;
	CFG.lapse.lapse_rate_table[1][1][0]	= -0.0060f;
	CFG.lapse.lapse_rate_table[1][2][0]	= -0.0065f;
	CFG.lapse.lapse_rate_table[1][3][0]	= -0.0060f;
	// ゾーン3(北帯): 冬/春/夏/秋
	CFG.lapse.lapse_rate_table[2][0][0]	= -0.0045f;
	CFG.lapse.lapse_rate_table[2][1][0]	= -0.0055f;
	CFG.lapse.lapse_rate_table[2][2][0]	= -0.0060f;
	CFG.lapse.lapse_rate_table[2][3][0]	= -0.0055f;
	// ゾーン4（デフォルト=ゾーン3と同値）
	CFG.lapse.lapse_rate_table[3][0][0]	= -0.0045f;
	CFG.lapse.lapse_rate_table[3][1][0]	= -0.0055f;
	CFG.lapse.lapse_rate_table[3][2][0]	= -0.0060f;
	CFG.lapse.lapse_rate_table[3][3][0]	= -0.0055f;
	// ゾーン5（デフォルト=ゾーン3と同値）
	CFG.lapse.lapse_rate_table[4][0][0]	= -0.0045f;
	CFG.lapse.lapse_rate_table[4][1][0]	= -0.0055f;
	CFG.lapse.lapse_rate_table[4][2][0]	= -0.0060f;
	CFG.lapse.lapse_rate_table[4][3][0]	= -0.0055f;
	// [AREA_CONFIG] エリア依存補正
	CFG.terrain.nTerrainCorr				= 0;
	CFG.terrain.terrain_spring_month		= CFG.lapse.lapse_spring_month;
	CFG.terrain.terrain_summer_month		= CFG.lapse.lapse_summer_month;
	CFG.terrain.terrain_autumn_month		= CFG.lapse.lapse_autumn_month;
	CFG.terrain.terrain_n_bands				= CFG.lapse.lapse_n_bands;
	memcpy(CFG.terrain.terrain_hour_th, CFG.lapse.lapse_hour_th, sizeof(CFG.terrain.terrain_hour_th));
	memset(CFG.terrain.terrain_corr_table, 0, sizeof(CFG.terrain.terrain_corr_table));
	CFG.terrain.fTerrainCorrClip			= 4.0f;
	CFG.terrain.fTerrainCorrCoastMin		= 0.0f;
	CFG.terrain.fTerrainCorrL				= 200.0f;
	// その他（読込後に動的に変更）

	memset(g_IsothermPAL, 0, sizeof(g_IsothermPAL));
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	SanitizeFileKey
// [機能]	Windowsファイル名として不正な文字を'_'に置換し、置換が発生した場合にWARNINGを出力
// [引数]	sz			: ファイル名
//			szKeyName	: KEY名
// [戻値]	なし
// [備考]	なし
// [作成]	2026/03/22	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void SanitizeFileKey(char* sz, const char* szKeyName)
{
	// Windowsファイル名禁止文字: \ / : * ? " < > |  および制御文字(0x00-0x1F)
	static const char szInvalid[] = "\\/|:*?\"<>";
	bool bReplaced = false;
	for (char* p = sz; *p; p++)
	{
		unsigned char c = (unsigned char)*p;
		if (c < 0x20 || strchr(szInvalid, (char)c))
		{
			*p = '_';
			bReplaced = true;
		}
	}
	if (bReplaced)
	{
		PRINTF("WARNING: %s に使用不可文字が含まれていたため置換しました → \"%s\"\n", szKeyName, sz);
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	IsSupportedInterpMethod
// [機能]	現在の実行系で対応済みの補間手法か判定
// [引数]	method	: INTERP_* 定数
// [戻値]	true:対応済み / false:未対応
// [備考]	Barnes2Pass/TPS以外は通常重み補間経路で並列実行可能
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static bool IsSupportedInterpMethod(int method)
{
	switch (InterpMethodFromInt(method))
	{
	case INTERP_IDW:
	case INTERP_RBF_GAUSS:
	case INTERP_SHEPARD:
	case INTERP_BARNES:
	case INTERP_BARNES2PASS:
	case INTERP_TPS:
	case INTERP_KRIGING_S:
	case INTERP_KRIGING_OK:
		return true;
	default:
		return false;
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	GetIniString
// [機能]	INI文字列読込の定型化（レビュー8-4）。キー未ヒット時にバッファが不変である
//			CHsIniFile::GetString の仕様に対し、必ず空文字列に初期化してから読むことを保証する
//			（§6-1 LAPSE.LAT の未初期化バッファ事故の族を構造的に防止）
// [引数]	ReadINI	: 読込済み設定ファイル
//			sec/key	: セクション名/キー名
//			szBuf	: 格納先（先頭を必ず '\0' 初期化してから GetString する）
//			nLen	: szBuf の格納可能文字数（終端含まず）
// [戻値]	true:キーあり / false:キーなし（szBuf は空文字列）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static bool GetIniString(CHsIniFile& ReadINI, const char* sec, const char* key, char* szBuf, int nLen)
{
	szBuf[0] = '\0';
	return ReadINI.GetString(sec, key, szBuf, nLen) != 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	SplitValueList
// [機能]	区切り数値リスト文字列を double 配列へ展開する（レビュー8-4）。
//			区切りは「/」「,」の両方を受理（「,」は「/」へ正規化。AREA_CONFIG系の既存挙動に統一）
// [引数]	szVal	: 対象文字列（例 "6 / 11 / 17 / 22"）
//			vals	: [out] 格納先（先頭から書き込む。読めなかった要素は変更しない）
//			maxN	: 格納上限
// [戻値]	格納した要素数（0=空文字列または要素なし）
// [備考]	クリップ・int化・要素数不足WARNINGは呼出側の責務（既存メッセージを維持するため）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int SplitValueList(const char* szVal, double* vals, int maxN)
{
	if (szVal[0] == '\0')
	{
		return 0;
	}
	CHsString	strTmp	= szVal;
	strTmp.Replace(',', '/');
	CHsStringArray	aDAT	= strTmp.Split("/");
	int		nNum	= HsClip(aDAT.GetSize(), 0, maxN);
	for (int i = 0; i < nNum; i++)
	{
		vals[i] = aDAT[i].ToDouble();
	}
	return nNum;
}

// 読込後の派生初期化（定義は LoadConfigCore の直後、P3-4）
static void FinalizeConfigCore(ConfigCore& CFG);

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	LoadConfigBase
// [機能]	基本設定の読込（[MAIN] [PATH] [RUN]実行制御。LoadConfigCore からセクション毎に分離、2-2-1）
// [引数]	ReadINI				: 読込済み設定ファイル
//			CFG					: 格納先設定情報
//			bTerrainDemPathSet	: [out] PATH.TERRAIN_DEM_PATH が明示設定されたか（LoadConfigAreaCorr の検証で使用）
// [戻値]	0:正常 -1:失敗
// [備考]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int LoadConfigBase(CHsIniFile& ReadINI, ConfigCore& CFG, bool& bTerrainDemPathSet)
{
	// [MAIN] 利用プログラム識別用==================================================================
	ReadINI.GetString("MAIN", "TYPE",				CFG.meta.szType, 31);

	// [PATH]
	ReadINI.GetString("PATH", "DEM_PATH",			CFG.path.szDemPath, 511);
	strncpy(CFG.path.szTerrainDemPath, CFG.path.szDemPath, 511);
	bTerrainDemPathSet = (ReadINI.GetString("PATH", "TERRAIN_DEM_PATH",	CFG.path.szTerrainDemPath, 511) != 0);
	ReadINI.GetString("PATH", "RESULT_PATH",		CFG.path.szResultPath, 511);
	{	// 末尾に区切りがない場合は補完する（出力名は「RESULT_PATH＋名前」で連結するため）
		const size_t	nLen	= strlen(CFG.path.szResultPath);
		if (nLen > 0 && nLen < sizeof(CFG.path.szResultPath) - 1 &&
			CFG.path.szResultPath[nLen - 1] != '\\' && CFG.path.szResultPath[nLen - 1] != '/')
		{
			CFG.path.szResultPath[nLen]		= HS_SEP_CH;
			CFG.path.szResultPath[nLen + 1]	= '\0';
		}
	}
	ReadINI.GetString("PATH", "FILE_KEY",			CFG.path.szFileKey, 63);
	ReadINI.GetString("PATH", "FILE_KEY_ST",		CFG.path.szStatFileKey, 63);
	ReadINI.GetString("PATH", "AMEDAS_PATH",		CFG.path.szAMeDASPath, 511);
	#ifndef _WIN32
	{	// Windows用のパスのまま実行すると、「C:\...」という名前のフォルダーを作ってしまうので止める
		const char* const	aszPath[]	= { CFG.path.szDemPath, CFG.path.szTerrainDemPath, CFG.path.szResultPath, CFG.path.szAMeDASPath };
		for (const char* pszPath : aszPath)
		{
			if (strchr(pszPath, '\\'))
			{
				PRINTF("Error: Linuxではパスの区切りに「/」を使ってください: %s\n", pszPath);
				return -1;
			}
		}
	}
	#endif

	// [RUN] 実行制御
	{	// 補間並列時刻数（1=逐次、2以上で複数時刻同時処理）
		ReadINI.GetInt32("RUN", "PARALLEL_SLICES", CFG.exec.nParallelSlices);
		CFG.exec.nParallelSlices	= HsClip(CFG.exec.nParallelSlices, 1, SHTEMP_SLOTS_MAX -1);
	}
	{	// pNbr*精度ステート（0=全整数, 1=SRCのみfloat, 2=Wのみfloat, 3=全float）
		ReadINI.GetInt32("RUN", "USE_NBR_FLOAT", CFG.exec.nNbrFloatMode);
		CFG.exec.nNbrFloatMode = HsClip(CFG.exec.nNbrFloatMode, 0, NBR_MODE_SRC_FLOAT | NBR_MODE_W_FLOAT);
	}
	{	// 高度補正重みの時刻帯キャッシュ
		ReadINI.GetInt32("RUN", "ALTW_CACHE", CFG.exec.nAltWCache);
		CFG.exec.nAltWCache = HsClip(CFG.exec.nAltWCache, 0, 1);
	}

	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	LoadConfigAnal
// [機能]	解析設定の読込（[EXT_ANAL] [INTERP] [PARAM]。LoadConfigCore からセクション毎に分離、2-2-1）
// [引数]	ReadINI	: 読込済み設定ファイル
//			CFG		: 格納先設定情報
// [戻値]	0:正常 -1:失敗（INTERP.METHOD が範囲外・未実装）
// [備考]	Barnes2Pass/TPS・KrigingOK 選択時は nParallelSlices / nNbrFloatMode を矯正する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int LoadConfigAnal(CHsIniFile& ReadINI, ConfigCore& CFG)
{
	// [EXT_ANAL] 追加解析==========================================================================
	{	// 閾値気温確率分析(0:無効、1:閾値以下、2:閾値以上、3:両方）
		ReadINI.GetInt32("EXT_ANAL", "PROB_MODE",		CFG.anal.nAnalProb);
		CFG.anal.nAnalProb	= HsClip(CFG.anal.nAnalProb, 0, 3);
	}
	{	// セントロイド計算モード（0:無効、1:有効）
		ReadINI.GetInt32("EXT_ANAL", "CENTROID",		CFG.anal.nAnalCentroid);
		CFG.anal.nAnalCentroid	= HsClip(CFG.anal.nAnalCentroid, 0, 1);
	}
	{	// エリア統計分析モード（0:無効、1:有効）

		ReadINI.GetInt32("EXT_ANAL", "AREA_STAT",		CFG.anal.nAnalAreaStat);
		CFG.anal.nAnalAreaStat	= HsClip(CFG.anal.nAnalAreaStat, 0, 1);
	}
	{	// エリアヒストグラム分析モード（0:無効、1:有効）
		ReadINI.GetInt32("EXT_ANAL", "AREA_HIST",		CFG.anal.nAnalAreaHist);
		CFG.anal.nAnalAreaHist	= HsClip(CFG.anal.nAnalAreaHist, 0, 1);
	}
	{	// オプティカルフロー計算モード（0:無効、1:勾配法ベクトル解、2:Horn-Schunck法）
		ReadINI.GetInt32("EXT_ANAL", "OPT_FLOW",		CFG.anal.nAnalOptFlow);
		CFG.anal.nAnalOptFlow = HsClip(CFG.anal.nAnalOptFlow, 0, 2);
	}

	{	// 全期間確率マップバッファ確保（0:確保しない＝省メモリ、1:確保する）。InitAnal は >0 で確保
		ReadINI.GetInt32("EXT_ANAL", "PROB_ANNUAL", 	CFG.anal.nProbAnnual);
		CFG.anal.nProbAnnual = HsClip(CFG.anal.nProbAnnual, 0, 1);
	}

	// [INTERP]
	{	//	気温補間方法
		int nMethod = CFG.interp.nInterpMethod;
		ReadINI.GetInt32("INTERP", "METHOD",			nMethod);
		if (nMethod < InterpMethodToInt(INTERP_IDW) || nMethod > InterpMethodToInt(INTERP_KRIGING_OK))
		{
			PRINTF("Error: unsupported INTERP METHOD=%d (valid range: 0-%d)\n", nMethod, InterpMethodToInt(INTERP_KRIGING_OK));
			return -1;
		}
		if (!IsSupportedInterpMethod(nMethod))
		{
			PRINTF("Error: INTERP METHOD=%d (%s) is not implemented yet\n",
				nMethod, GetInterpMethodName(nMethod));
			return -1;
		}
		CFG.interp.nInterpMethod = nMethod;
		// IDW/Shepardの重みは距離による桁の差が大きく、uint16化すると重みが潰れるためfloat必須
		if (CFG.interp.nInterpMethod == InterpMethodToInt(INTERP_KRIGING_OK) ||
			CFG.interp.nInterpMethod == InterpMethodToInt(INTERP_IDW) ||
			CFG.interp.nInterpMethod == InterpMethodToInt(INTERP_SHEPARD))
		{
			CFG.exec.nNbrFloatMode |= NBR_MODE_W_FLOAT;
		}
		// Barnes2Pass/TPS は並列パス（TemperatureInterpolationMulti）非対応のため、
		// PARALLEL_SLICES>1 指定時は逐次（1）に矯正して継続する（VER.0.4.6.172）。
		// 並列パスは Barnes 系専用。これらの手法は元々低速で並列の費用対効果も低い。
		if ((CFG.interp.nInterpMethod == InterpMethodToInt(INTERP_BARNES2PASS) || CFG.interp.nInterpMethod == InterpMethodToInt(INTERP_TPS))
			&& CFG.exec.nParallelSlices > 1)
		{
			PRINTF("WARNING: PARALLEL_SLICES=%d は補間手法 %s では非対応のため 1（逐次）に設定して継続します\n",
				CFG.exec.nParallelSlices, GetInterpMethodName(CFG.interp.nInterpMethod));
			CFG.exec.nParallelSlices = 1;
		}
	}
	// [INTERP] 補間パラメータ（3-3で LoadConfig から移設、未記載は InitConfigCore 既定を維持）
	ReadINI.GetFloat("INTERP", "COAST_L",			CFG.interp.fCoastL);
	ReadINI.GetFloat("INTERP", "IDW_POWER",			CFG.interp.fIdwPower);
	if (!(CFG.interp.fIdwPower >= 0.0f && CFG.interp.fIdwPower <= IDW_POWER_MAX))
	{
		const float	fOrg		= CFG.interp.fIdwPower;
		CFG.interp.fIdwPower	= (fOrg > IDW_POWER_MAX) ? IDW_POWER_MAX : 0.0f;
		PRINTF("WARNING: IDW_POWER=%.3f は範囲外のため %.3f に補正します（有効範囲 0～%.0f）\n",
			fOrg, CFG.interp.fIdwPower, IDW_POWER_MAX);
	}
	ReadINI.GetFloat("INTERP", "RBF_SIGMA",			CFG.interp.fRbfSigma);
	ReadINI.GetFloat("INTERP", "BARNES_KAPPA_FAC",	CFG.interp.fBarnesKappaFac);
	ReadINI.GetFloat("INTERP", "BARNES_GAMMA",		CFG.interp.fBarnesGamma);

	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	LoadConfigStatOut
// [機能]	統計系テキスト/NC出力設定の読込（[TEMP_STAT] [TEMP_HIST] [THRESHOLD_ANAL]。
//			LoadConfigCore からセクション毎に分離、2-2-1）
// [引数]	ReadINI	: 読込済み設定ファイル
//			CFG		: 格納先設定情報
// [戻値]	0:正常 -1:失敗
// [備考]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int LoadConfigStatOut(CHsIniFile& ReadINI, ConfigCore& CFG)
{
	// [TEMP_STAT] 気温統計情報出力設定=============================================================
	{	// 気温統計情報hourly出力（0:無効、1:TXT、2:NC、3:TXT+NC）
		ReadINI.GetInt32("TEMP_STAT", "HOUR_OUT",		CFG.tempStat.nTempStatOutHour);
		CFG.tempStat.nTempStatOutHour	= HsClip(CFG.tempStat.nTempStatOutHour, 0, 3);
	}
	{	// 気温統計情報daily出力（0:無効、1:有効）
		ReadINI.GetInt32("TEMP_STAT", "DAY_OUT",		CFG.tempStat.nTempStatOutDay);
		CFG.tempStat.nTempStatOutDay		= HsClip(CFG.tempStat.nTempStatOutDay, 0, 1);
	}
	{	//気温統計情報 monthly出力（0:無効、1:有効）
		ReadINI.GetInt32("TEMP_STAT", "MONTH_OUT",		CFG.tempStat.nTempStatOutMth);
		CFG.tempStat.nTempStatOutMth		= HsClip(CFG.tempStat.nTempStatOutMth, 0, 1);
	}
	{	// 気温統計情報total出力（0:無効、1:有効）
		ReadINI.GetInt32("TEMP_STAT", "TOTAL_OUT",		CFG.tempStat.nTempStatOutAll);
		CFG.tempStat.nTempStatOutAll		= HsClip(CFG.tempStat.nTempStatOutAll, 0, 1);
	}
	{	// 気温統計情報出力小数点以下桁数（1 or 2）
		ReadINI.GetInt32("TEMP_STAT", "NUM_DEC",		CFG.tempStat.nTempStatNumDec);
		CFG.tempStat.nTempStatNumDec		= HsClip(CFG.tempStat.nTempStatNumDec, 1, 2);
	}
	{	// 気温統計情報時間間引きステップ
		ReadINI.GetInt32("TEMP_STAT", "THINNING",		CFG.tempStat.nThinningTPS);
		CFG.tempStat.nThinningTPS		= HsClip(CFG.tempStat.nThinningTPS, 1, 1000);
	}

	// [TEMP_HIST] 気温ヒストグラム出力設定=========================================================
	{	// 気温ヒストグラム出力BIN幅[℃]（デフォルト1）
		ReadINI.GetInt32("TEMP_HIST", "BIN",			CFG.tempHist.nTempHistBin);
		CFG.tempHist.nTempHistBin		= HsClip(CFG.tempHist.nTempHistBin, 1, 10);
	}
	{	//	気温ヒストグラム出力最低気温[℃]（デフォルト-50）
		ReadINI.GetInt32("TEMP_HIST", "MIN",			CFG.tempHist.nTempHistMin);
		CFG.tempHist.nTempHistMin		= HsClip(CFG.tempHist.nTempHistMin, TEMP_HIST_MIN, -TEMP_HIST_MIN);
	}
	{	// 気温ヒストグラム出力最高気温[℃]（デフォルト+50）
		ReadINI.GetInt32("TEMP_HIST", "MAX",			CFG.tempHist.nTempHistMax);
		if (CFG.tempHist.nTempHistMin > CFG.tempHist.nTempHistMax)
		{
			PRINTF("WARNING: TEMP_HIST MIN=%d が MAX=%d より大きいため入れ替えます\n",
				   CFG.tempHist.nTempHistMin, CFG.tempHist.nTempHistMax);
			const int	nTmp			= CFG.tempHist.nTempHistMin;
			CFG.tempHist.nTempHistMin	= HsClip(CFG.tempHist.nTempHistMax, TEMP_HIST_MIN, -TEMP_HIST_MIN);
			CFG.tempHist.nTempHistMax	= nTmp;
		}
		CFG.tempHist.nTempHistMax		= HsClip(CFG.tempHist.nTempHistMax,
											CFG.tempHist.nTempHistMin + CFG.tempHist.nTempHistBin,
											-TEMP_HIST_MIN);
	}
	{	// 気温ヒストグラム出力有効フラグ（0=無効、1:TXT、2:NC、3:TXT+NC）
		ReadINI.GetInt32("TEMP_HIST", "HOUR_OUT",		CFG.tempHist.nTempHistOutHour);
		CFG.tempHist.nTempHistOutHour	= HsClip(CFG.tempHist.nTempHistOutHour, 0, 3);
	}
	{	// 気温ヒストグラム出力有効フラグ（0=無効、1=有効）
		ReadINI.GetInt32("TEMP_HIST", "DAY_OUT",		CFG.tempHist.nTempHistOutDay);
		CFG.tempHist.nTempHistOutDay		= HsClip(CFG.tempHist.nTempHistOutDay, 0, 1);
	}
	{	// 気温ヒストグラム出力有効フラグ（0=無効、1=有効）
		ReadINI.GetInt32("TEMP_HIST", "MONTH_OUT",		CFG.tempHist.nTempHistOutMth);
		CFG.tempHist.nTempHistOutMth		= HsClip(CFG.tempHist.nTempHistOutMth, 0, 1);
	}
	{	// 気温ヒストグラム出力有効フラグ（0=無効、1=有効）
		ReadINI.GetInt32("TEMP_HIST", "TOTAL_OUT",		CFG.tempHist.nTempHistOutAll);
		CFG.tempHist.nTempHistOutAll		= HsClip(CFG.tempHist.nTempHistOutAll, 0, 1);
	}
	{	// 気温ヒストグラム出力小数点以下桁数（1 or 2）
		ReadINI.GetInt32("TEMP_HIST", "NUM_DEC",		CFG.tempHist.nTempHistNumDec);
		CFG.tempHist.nTempHistNumDec		= HsClip(CFG.tempHist.nTempHistNumDec, 1, 2);
	}
	{	// 気温ヒストグラムピクセルカウント出力フラグ（0=無効、1=有効）
		ReadINI.GetInt32("TEMP_HIST", "FG_CNT",			CFG.tempHist.nTempHistCntFg);
		CFG.tempHist.nTempHistCntFg		= HsClip(CFG.tempHist.nTempHistCntFg, 0, 1);
	}
	{	// 気温ヒストグラム時間間引きステップ
		ReadINI.GetInt32("TEMP_HIST", "THINNING",		CFG.tempHist.nThinningTPH);
		CFG.tempHist.nThinningTPH		= HsClip(CFG.tempHist.nThinningTPH, 1, 1000);
	}

	// [THRESHOLD_ANAL] 閾値分析出力設定============================================================
	{	// ピクセル数ブロック出力フラグ（0=無効、1=有効）
		ReadINI.GetInt32("THRESHOLD_ANAL", "FG_CNT",	CFG.thrOut.nThrCntFg);
		CFG.thrOut.nThrCntFg		= HsClip(CFG.thrOut.nThrCntFg, 0, 1);
	}
	{	// 小数点以下桁数（1 or 2）
		ReadINI.GetInt32("THRESHOLD_ANAL", "NUM_DEC",	CFG.thrOut.nThrNumDec);
		CFG.thrOut.nThrNumDec		= HsClip(CFG.thrOut.nThrNumDec, 1, 2);
	}
	{	// 時間出力フラグ（0=無効、1:TXT、2:NC、3:TXT+NC）
		ReadINI.GetInt32("THRESHOLD_ANAL", "HOUR_OUT",	CFG.thrOut.nThrHourOut);
		CFG.thrOut.nThrHourOut		= HsClip(CFG.thrOut.nThrHourOut, 0, 3);
	}
	{	// 低値出力フラグ（0=無効、1=有効）
		ReadINI.GetInt32("THRESHOLD_ANAL", "LO_OUT",	CFG.thrOut.nThrLoOut);
		CFG.thrOut.nThrLoOut		= HsClip(CFG.thrOut.nThrLoOut, 0, 1);
	}
	{	// 高値出力フラグ（0=無効、1=有効）
		ReadINI.GetInt32("THRESHOLD_ANAL", "HI_OUT",	CFG.thrOut.nThrHiOut);
		CFG.thrOut.nThrHiOut		= HsClip(CFG.thrOut.nThrHiOut, 0, 1);
	}
	{	// 時間間引き率は1～1000の範囲でクリップ
		ReadINI.GetInt32("THRESHOLD_ANAL", "THINNING",	CFG.thrOut.nThinningTHR);
		CFG.thrOut.nThinningTHR	= HsClip(CFG.thrOut.nThinningTHR, 1, 1000);
	}

	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	LoadConfigFileOut
// [機能]	ログ・ファイル出力設定の読込（[OUTPUT] [OUTPUT_VECTOR] [OUTPUT_GEOTIFF] [OUTPUT_PNG]
//			[OUTPUT_GRD]＋描画レンダリング設定。LoadConfigCore からセクション毎に分離、2-2-1）
// [引数]	ReadINI	: 読込済み設定ファイル
//			CFG		: 格納先設定情報
// [戻値]	0:正常 -1:失敗（LoadOutputRenderConfig の失敗）
// [備考]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int LoadConfigFileOut(CHsIniFile& ReadINI, ConfigCore& CFG)
{
	// [OUTPUT]
	{	// デバッグレベルの出力（0:無効、1:有効）
		ReadINI.GetInt32("OUTPUT", "DEBUG",				CFG.log.nOutLog_Debug);
		CFG.log.nOutLog_Debug	= HsClip(CFG.log.nOutLog_Debug, 0, 1);
	}
	{	// コメントレベルの出力（0:無効、1:有効）
		ReadINI.GetInt32("OUTPUT", "COMMENT",			CFG.log.nOutLog_Comment);
		CFG.log.nOutLog_Comment	= HsClip(CFG.log.nOutLog_Comment, 0, 1);
	}
	{	// 実行時間表示（0:無効、1:有効）
		ReadINI.GetInt32("OUTPUT", "TIME",				CFG.log.nOutLog_Time);
		CFG.log.nOutLog_Time	= HsClip(CFG.log.nOutLog_Time, 0, 1);
	}
	{	// キー項目実行時間表示（0:無効、1:有効）
		ReadINI.GetInt32("OUTPUT", "KEY_TIME",				CFG.log.nOutLog_KeyTime);
		CFG.log.nOutLog_KeyTime	= HsClip(CFG.log.nOutLog_KeyTime, 0, 1);
	}
	{	// 観測点別気温ログNetCDF出力（0:無効、1:有効）
		ReadINI.GetInt32("OUTPUT", "ST_DAT",			CFG.log.nOutLog_StDat);
		CFG.log.nOutLog_StDat	= HsClip(CFG.log.nOutLog_StDat, 0, 1);
	}
	{	// 観測点近傍ダンプ日時（yyyymmddhh、複数指定は / 区切り）
		char szTmp[512] = "";
		if (ReadINI.GetString("OUTPUT", "ST_NBR_DUMP", szTmp, 511))
		{
			CHsStringArray aDAT = CHsString(szTmp).Split("/");
			CFG.log.nStNbrDumpCount = 0;
			for (int i = 0; i < aDAT.GetSize() && CFG.log.nStNbrDumpCount < ST_NBR_DUMP_MAX; i++)
			{
				const int64_t nDT = strtoll(aDAT[i].GetBuffer(), NULL, 10);
				if (nDT >= 1900010100LL && nDT <= 2100123123LL)
				{
					CFG.log.nStNbrDumpDT[CFG.log.nStNbrDumpCount++] = nDT;
				}
			}
		}
	}

	// [OUTPUT_VECTOR] ベクトル出力設定=============================================================
	{	// 空間間引き
		ReadINI.GetInt32("OUTPUT_VECTOR", "FLOW",			CFG.gpkg.nOutGPKG_Flow);
		CFG.gpkg.nOutGPKG_Flow	= HsClip(CFG.gpkg.nOutGPKG_Flow, 0, 1);
	}
	{	// 空間間引き
		ReadINI.GetInt32("OUTPUT_VECTOR", "THINNING_XY",	CFG.gpkg.nCfgGPKG_ThinningXY);
		CFG.gpkg.nCfgGPKG_ThinningXY	= HsClip(CFG.gpkg.nCfgGPKG_ThinningXY, 1, 1000);
	}
	{	// 時間間引き
		ReadINI.GetInt32("OUTPUT_VECTOR", "THINNING",		CFG.gpkg.nCfgGPKG_Thinning);
		CFG.gpkg.nCfgGPKG_Thinning	= HsClip(CFG.gpkg.nCfgGPKG_Thinning, 1, 1000);
	}

	// [OUTPUT_GEOTIFF] GeoTIFF出力設定=============================================================
	{	// デバッグ用GeoTIFF出力フラグ（0=無効、1=有効）
		ReadINI.GetInt32("OUTPUT_GEOTIFF", "DEBUG",		CFG.geotiff.nOutGeoTIFF_Base);
		CFG.geotiff.nOutGeoTIFF_Base	= HsClip(CFG.geotiff.nOutGeoTIFF_Base, 0, 1);
	}
	{	// 陸マスクなど確認用（0:無効、1:有効）
		ReadINI.GetInt32("OUTPUT_GEOTIFF", "BASE",	CFG.geotiff.nOutGeoTIFF_Base);
		CFG.geotiff.nOutGeoTIFF_Base	= HsClip(CFG.geotiff.nOutGeoTIFF_Base, 0, 1);
	}
	{	// 気温解析結果GeoTIFF（0:無効、1:有効）
		ReadINI.GetInt32("OUTPUT_GEOTIFF", "TEMP",	CFG.geotiff.nOutGeoTIFF_Temp);
		CFG.geotiff.nOutGeoTIFF_Temp	= HsClip(CFG.geotiff.nOutGeoTIFF_Temp, 0, 1);
	}
	{	// フロー結果GeoTIFF（0:無効、1:有効）
		ReadINI.GetInt32("OUTPUT_GEOTIFF", "FLOW",	CFG.geotiff.nOutGeoTIFF_Flow);
		CFG.geotiff.nOutGeoTIFF_Flow	= HsClip(CFG.geotiff.nOutGeoTIFF_Flow, 0, 1);
	}
	{	// GeoTIFF3出力フラグ（0=無効、1=有効）
		ReadINI.GetInt32("OUTPUT_GEOTIFF", "PROB",	CFG.geotiff.nOutGeoTIFF_Prob);
		CFG.geotiff.nOutGeoTIFF_Prob	= HsClip(CFG.geotiff.nOutGeoTIFF_Prob, 0, 1);
	}
	{	// GeoTIFF4出力フラグ（0=無効、1=有効）
		ReadINI.GetInt32("OUTPUT_GEOTIFF", "CONT",	CFG.geotiff.nOutGeoTIFF_Cont);
		CFG.geotiff.nOutGeoTIFF_Cont	= HsClip(CFG.geotiff.nOutGeoTIFF_Cont, 0, 1);
	}
	{	// 時間間引きステップ
		ReadINI.GetInt32("OUTPUT_GEOTIFF", "THINNING",	CFG.geotiff.nCfgGeoTIFF_Thinning);
		CFG.geotiff.nCfgGeoTIFF_Thinning	= HsClip(CFG.geotiff.nCfgGeoTIFF_Thinning, 1, 1000);
	}
	{ 	// 空間間引きステップ
		ReadINI.GetInt32("OUTPUT_GEOTIFF", "THINNING_XY",	CFG.geotiff.nCfgGeoTIFF_ThinningXY);
		CFG.geotiff.nCfgGeoTIFF_ThinningXY	= HsClip(CFG.geotiff.nCfgGeoTIFF_ThinningXY, 1, 1000);
	}

	// [OUTPUT_PNG] PNG出力設定=====================================================================
	{
		ReadINI.GetInt32("OUTPUT_PNG", "TEMP",			CFG.png.nOutPNG_Temp);
		CFG.png.nOutPNG_Temp	= HsClip(CFG.png.nOutPNG_Temp, 0, 2);
	}
	{	// 気温PNG画像最低気温
		ReadINI.GetInt32("OUTPUT_PNG", "TEMP_MIN",		CFG.png.nCfgPNG_TempMin);
		CFG.png.nCfgPNG_TempMin	= HsClip(CFG.png.nCfgPNG_TempMin, -50, 50);
	}
	{	// 気温PNG画像最高気温
		ReadINI.GetInt32("OUTPUT_PNG", "TEMP_MAX",		CFG.png.nCfgPNG_TempMax);
		CFG.png.nCfgPNG_TempMax	= HsClip(CFG.png.nCfgPNG_TempMax, CFG.png.nCfgPNG_TempMin + 1, 50);
	}
	{	// PNG3出力フラグ（0=無効、1=有効）
		ReadINI.GetInt32("OUTPUT_PNG", "PROB",			CFG.png.nOutPNG_Prob);
		CFG.png.nOutPNG_Prob	= HsClip(CFG.png.nOutPNG_Prob, 0, 1);
	}
	{	// PNG4出力フラグ（0=無効、1=有効）
		ReadINI.GetInt32("OUTPUT_PNG", "CONT",			CFG.png.nOutPNG_Cont);
		CFG.png.nOutPNG_Cont	= HsClip(CFG.png.nOutPNG_Cont, 0, 1);
	}
	{	// PNG出力のSIMD使用（0=非SIMD、1=SIMD）。デフォルト0は InitConfigCore の memset(0) 由来（2-5対応）
		ReadINI.GetInt32("OUTPUT_PNG", "USE_SIMD",		CFG.png.nCfgPNG_UseSIMD);
		CFG.png.nCfgPNG_UseSIMD	= HsClip(CFG.png.nCfgPNG_UseSIMD, 0, 1);
	}
	{	// PNG出力エンジン（0=libpng、1=並列zlib）
		ReadINI.GetInt32("OUTPUT_PNG", "ENGINE",		CFG.png.nCfgPNG_Engine);
		CFG.png.nCfgPNG_Engine	= HsClip(CFG.png.nCfgPNG_Engine, 0, 1);
	}

	// [OUTPUT_GRD] GRDバイナリ出力設定=============================================================
	{	// GRD出力フラグ（0=無効、1=有効）
		ReadINI.GetInt32("OUTPUT_GRD", "GRD",			CFG.grd.nOutGRD);
		CFG.grd.nOutGRD	= HsClip(CFG.grd.nOutGRD, 0, 1);
	}
	{	// GRD時間間引きステップは1～1000の範囲でクリップ
		ReadINI.GetInt32("OUTPUT_GRD", "THINNING",		CFG.grd.nCfgGRD_Thinning);
		CFG.grd.nCfgGRD_Thinning	= HsClip(CFG.grd.nCfgGRD_Thinning, 1, 1000);
	}
	{	// GRD出力チャンネル（3-3で LoadConfig から移設）。
		// CH_NUM がcfgに記載ある場合のみリストをクリアして上書き。記載なしは InitConfigCore 既定を維持。
		int nGrdNum = 0;
		ReadINI.GetInt32("OUTPUT_GRD", "CH_NUM", nGrdNum);
		if (nGrdNum > 0)
		{
			nGrdNum = (nGrdNum < GRD_CH_TAGS_MAX) ? nGrdNum : GRD_CH_TAGS_MAX;
			CFG.grd.nGrdChNum = 0;
			memset(CFG.grd.szGrdChTags, 0, sizeof(CFG.grd.szGrdChTags));
			for (int i = 0; i < nGrdNum; i++)
			{
				char	szKey[32];
				sprintf(szKey, "CH_TAG%d", i + 1);
				char	szTag[GRD_CH_TAGNAME_LEN] = {};
				if (ReadINI.GetString("OUTPUT_GRD", szKey, szTag, GRD_CH_TAGNAME_LEN))
				{
					strncpy(CFG.grd.szGrdChTags[CFG.grd.nGrdChNum], szTag, GRD_CH_TAGNAME_LEN - 1);
					CFG.grd.nGrdChNum++;
				}
			}
		}
	}

	if (LoadOutputRenderConfig(ReadINI) < 0)		{	return -1;	}

	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	LoadConfigThresholdArea
// [機能]	閾値・エリア・POI定義の読込（[THRESHOLD] [AREA] [POI_CENTROID]。
//			LoadConfigCore からセクション毎に分離、2-2-1）
// [引数]	ReadINI	: 読込済み設定ファイル
//			CFG		: 格納先設定情報
// [戻値]	0:正常 -1:失敗
// [備考]	THRESHOLD.VALUE は昇順を前提に集計するため、昇順でない場合は警告して並べ替え、重複は除く
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int LoadConfigThresholdArea(CHsIniFile& ReadINI, ConfigCore& CFG)
{
	char szTmp[128];

	// [THRESHOLD] =================================================================================
	{
		if (!GetIniString(ReadINI, "THRESHOLD", "VALUE", szTmp, 100))
		{
			CFG.threshold.nCntThresholds	= 0;
			memset(CFG.threshold.nvThresholds, 0, sizeof(CFG.threshold.nvThresholds));
		}
		CHsStringArray aDAT = CHsString(szTmp).Split(",");
		// 要素数は nvThresholds[THR_DEF_MAX] の範囲でクランプ（生Splitのため件数上限が無いとバッファ
		// オーバーフローする。リファクタリング⑦ P1-1）。超過分は採用せずWARNINGで通知する。
		if (aDAT.GetSize() > THR_DEF_MAX)
		{
			PRINTF("WARNING: THRESHOLD VALUE は最大%d個までです（指定=%d個）。先頭%d個のみ採用します\n",
				   THR_DEF_MAX, aDAT.GetSize(), THR_DEF_MAX);
		}
		int nNum			= HsClip(aDAT.GetSize(), 0, THR_DEF_MAX);
		CFG.threshold.nCntThresholds	= 0;
		for (int i = 0; i < nNum && CFG.threshold.nCntThresholds < THR_DEF_MAX; i++)
		{
			if (aDAT[i].IsEmpty())
			{
				continue;
			}
			// 挿入位置を末尾側から探す（昇順維持、重複は除外）
			const int	nVal	= HsClip(aDAT[i].ToInt(), -50, 50);
			int			nPos	= CFG.threshold.nCntThresholds;
			while (nPos > 0 && CFG.threshold.nvThresholds[nPos - 1] > nVal)
			{
				nPos--;
			}
			if (nPos > 0 && CFG.threshold.nvThresholds[nPos - 1] == nVal)
			{
				PRINTF("WARNING: THRESHOLD VALUE の重複 %d を除外しました\n", nVal);
				continue;
			}
			if (nPos < CFG.threshold.nCntThresholds)
			{
				PRINTF("WARNING: THRESHOLD VALUE が昇順でないため並べ替えます（%d）\n", nVal);
			}
			for (int j = CFG.threshold.nCntThresholds; j > nPos; j--)
			{
				CFG.threshold.nvThresholds[j] = CFG.threshold.nvThresholds[j - 1];
			}
			CFG.threshold.nvThresholds[nPos] = nVal;
			CFG.threshold.nCntThresholds++;
		}
	}

	// [AREA] エリア別統計集計======================================================================
	int nAreaNum = 0;
	ReadINI.GetInt32("AREA", "NUM", nAreaNum);
	nAreaNum	= HsClip(nAreaNum, 0, AREA_DEF_MAX);
	CFG.area.nAreas = 0;
	memset(CFG.area.areaDefs, 0, sizeof(CFG.area.areaDefs));
	for (int i = 0; i < nAreaNum; i++)
	{
		char szKey[32];
		char szVal[256] = {};
		sprintf(szKey, "AREA_%d", i + 1);
		if (!ReadINI.GetString("AREA", szKey, szVal, sizeof(szVal) - 1))
		{
			continue;
		}
		// 書式:
		//   矩形: "エリア名,lat_s,lat_n,lon_w,lon_e"
		//   SHP : "エリア名,shp:パス,フィールド名,値"（値は 単値 / 範囲"01101-01110" / 複数"[13101,13102]"）
		AreaDef &a = CFG.area.areaDefs[CFG.area.nAreas];
		memset(&a, 0, sizeof(a));
		CHsString		strVal	= szVal;
		CHsStringArray	straDT	= strVal.Split(",");
		const bool		bShp	= (straDT.GetSize() >= 4 && straDT[1].Left(4).CompareNoCase("shp:") == 0);
		CHsString		strFieldValue;
		if (bShp)
		{
			// 複数値"[v1,v2,...]"の中の「,」でも分割されているので、4番目以降をつなぎ直す
			strFieldValue	= straDT[3];
			for (int j = 4; j < straDT.GetSize(); j++)
			{
				strFieldValue += ",";
				strFieldValue += straDT[j];
			}
			strFieldValue.TrimLeft();
			// 複数値は全体を1組の[ ]で囲む。長すぎて後ろが切れた場合も、ここで見つかる
			const bool	bList	= (strFieldValue.Left(1) == "[");
			if ((bList && (strFieldValue.Find("[", 1) >= 0 || strFieldValue.Find("]") != strFieldValue.GetLength() - 1)) ||
				(!bList && straDT.GetSize() > 4))
			{
				PRINTF("WARNING: %s の複数の値は、[値,値] のように全体を [ ] で囲んでください（1行は%d文字まで）。この区域は使いません: %s\n",
					   szKey, (int)sizeof(szVal) - 2, szVal);
				continue;
			}
		}
		// SHP--------------------------------------------------------------------------------------
		if (bShp)
		{
			a.nType = 1;
			strncpy(a.szName, straDT[0].GetBuffer(), sizeof(a.szName) - 1);
			CHsString strPath = straDT[1].Mid(4);		// "shp:"をスキップしてパス部分を取得
			if (strPath.GetLength() < 1)
			{
				continue;
			}
			strncpy(a.szShpPath, strPath.GetBuffer(), sizeof(a.szShpPath) - 1);
			CHsString strFieldName = straDT[2];			// フィールド名
			strncpy(a.szFieldName, strFieldName.GetBuffer(), sizeof(a.szFieldName) - 1);
			strncpy(a.szFieldValue, strFieldValue.GetBuffer(), sizeof(a.szFieldValue) - 1);
//			PRINTF(" -> %s, %s, %s, %s\n", a.szName, a.szShpPath, a.szFieldName, a.szFieldValue);
		}
		// 矩形-------------------------------------------------------------------------------------
		else if (straDT.GetSize() == 5)
		{
			a.nType = 0;
			strncpy(a.szName, straDT[0].GetBuffer(), sizeof(a.szName) - 1);
			a.lat_s = (float)straDT[1].ToDouble();
			a.lat_n = (float)straDT[2].ToDouble();
			a.lon_w = (float)straDT[3].ToDouble();
			a.lon_e = (float)straDT[4].ToDouble();
			PRINTF(" -> %s, %f, %f, %f, %f\n", a.szName, a.lat_s, a.lat_n, a.lon_w, a.lon_e);
		}
		else
		{
			continue;
		}
		CFG.area.nAreas++;
	}

	// [POI_CENTROID] POI別境界面重心追跡===========================================================
	{
		int nPOINum = 0;
		ReadINI.GetInt32("POI_CENTROID", "COUNT", nPOINum);
		if (nPOINum > 0)
		{
			nPOINum		= (nPOINum < POI_MAX) ? nPOINum : POI_MAX;
			CFG.poi.nPOIs	= 0;
			memset(CFG.poi.poiDefs, 0, sizeof(CFG.poi.poiDefs));
			for (int i = 0; i < nPOINum; i++)
			{
				char		szKey[32];
				char		szVal[256]	= {};
				sprintf(szKey, "POI_%d", i + 1);
				if (!ReadINI.GetString("POI_CENTROID", szKey, szVal, sizeof(szVal) - 1))
				{
					continue;
				}
				CHsString		strVal	= szVal;
				CHsStringArray	straDT	= strVal.Split(",");
				if (straDT.GetSize() < 3)
				{
					continue;
				}
				// 書式: "地点名,lat, lon"
				LocPoint&	poi	= CFG.poi.poiDefs[CFG.poi.nPOIs];
				strncpy(poi.szName, straDT[0].GetBuffer(), sizeof(poi.szName) - 1);
				poi.dLat		= straDT[1].ToDouble();
				poi.dLon		= straDT[2].ToDouble();
				poi.nPx			= -1;	// InitAnal で DataAnal 側へ解決
				poi.nPy			= -1;
				CFG.poi.nPOIs++;
			}
		}
		// SEARCH_R は cfg例・README記載どおり [POI_CENTROID] を正とする（P1-2）。
		// 旧実装が [POI] から読んでいたため、互換のため先に旧セクションを読み、正セクションで上書きする
		ReadINI.GetInt32("POI", "SEARCH_R", CFG.poi.nPoiSearchR);
		ReadINI.GetInt32("POI_CENTROID", "SEARCH_R", CFG.poi.nPoiSearchR);
	}

	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	LoadConfigLapse
// [機能]	高度補正テーブルの読込（[LAPSE]。LoadConfigCore からセクション毎に分離、2-2-1）
// [引数]	ReadINI	: 読込済み設定ファイル
//			CFG		: 格納先設定情報
// [戻値]	0:正常 -1:失敗
// [備考]	EST_MODE=2 選択時は nParallelSlices を矯正する。
//			HOUR 記載有無で VALUE<z>_<b>（時刻帯あり）/ VALUE<z>（旧形式）の読込形式が変わる
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int LoadConfigLapse(CHsIniFile& ReadINI, ConfigCore& CFG)
{
	char szTmp[128];

	// [LAPSE] 高度補正テーブル=====================================================================
	ReadINI.GetInt32("LAPSE", "EST_MODE", CFG.lapse.nLapseEstMode);
	CFG.lapse.nLapseEstMode = HsClip(CFG.lapse.nLapseEstMode, 0, 2);
	if (CFG.lapse.nLapseEstMode == 2 && CFG.exec.nParallelSlices > 1)
	{
		PRINTF("WARNING: EST_MODE=2 は時刻別lapseを使用するため PARALLEL_SLICES=%d を 1（逐次）に設定して継続します\n",
			CFG.exec.nParallelSlices);
		CFG.exec.nParallelSlices = 1;
	}

	// 緯度ゾーン境界（LAT_0～LAT_3）---------------------------------------------------------------
	{
		// GetIniString が空初期化を保証（[THRESHOLD]残留文字列の誤Split防止、P1-1。定型化は8-4）
		GetIniString(ReadINI, "LAPSE", "LAT", szTmp, 100);
		double		dvLat[4];
		const int	nLat	= SplitValueList(szTmp, dvLat, 4);
		for (int i = 0; i < nLat; i++)
		{
			CFG.lapse.lapse_lat_zone[i] = (float)dvLat[i];
		}
	}
	// 季節開始月-----------------------------------------------------------------------------------
	{
		GetIniString(ReadINI, "LAPSE", "SEASON", szTmp, 100);
		if (szTmp[0] != '\0')
		{
			double	dvS[3];
			if (SplitValueList(szTmp, dvS, 3) >= 3)
			{
				CFG.lapse.lapse_spring_month	= HsClip((int)dvS[0], 1, 12);
				CFG.lapse.lapse_summer_month	= HsClip((int)dvS[1], 1, 12);
				CFG.lapse.lapse_autumn_month	= HsClip((int)dvS[2], 1, 12);
			}
			else
			{
				// 値はあるが要素数不足＝区切り文字誤り等。静かに無視せず通知する（P2-5）
				PRINTF("WARNING: LAPSE SEASON は3値（春/夏/秋開始月）が必要です（指定=%s）。既定値で継続します\n", szTmp);
			}
		}
		else
		{
			ReadINI.GetInt32("LAPSE", "SPRING_MONTH",	CFG.lapse.lapse_spring_month);
			ReadINI.GetInt32("LAPSE", "SUMMER_MONTH",	CFG.lapse.lapse_summer_month);
			ReadINI.GetInt32("LAPSE", "AUTUMN_MONTH",	CFG.lapse.lapse_autumn_month);
		}
	}
	// 時刻帯閾値（HOUR = h0/h1/h2/h3）------------------------------------------------------------
	// HOUR未記載 or 値が1個以下 → lapse_n_bands=1（時刻帯なし）
	{
		GetIniString(ReadINI, "LAPSE", "HOUR", szTmp, 100);
		if (szTmp[0] != '\0')
		{
			double	dvH[4];
			if (SplitValueList(szTmp, dvH, 4) >= 4)
			{
				CFG.lapse.lapse_n_bands		= 4;
				CFG.lapse.lapse_hour_th[0]	= (int)dvH[0];
				CFG.lapse.lapse_hour_th[1]	= (int)dvH[1];
				CFG.lapse.lapse_hour_th[2]	= (int)dvH[2];
				CFG.lapse.lapse_hour_th[3]	= (int)dvH[3];
			}
			else
			{
				// 値はあるが要素数不足＝区切り文字誤り（例: 「\」区切り）等。時刻帯機能が静かに無効化されるのを防ぐ（P2-5）
				PRINTF("WARNING: LAPSE HOUR は「/」区切りの4値が必要です（指定=%s）。時刻帯なし（1帯）で継続します\n", szTmp);
			}
		}
	}
	// 補正値（VALUE<z> or VALUE<z>_<b>、z=1-5,b=0-3）--------------------------------------------
	// VALUE<z>_<b>: ゾーンz、時刻帯b の冬/春/夏/秋の値（HOUR記載時に使用）
	// VALUE<z>    : ゾーンz の冬/春/夏/秋（HOUR未記載時の旧形式、band0に格納）
	{
		char szKey[32];
		for (int z = 0; z < 5; z++)
		{
			if (CFG.lapse.lapse_n_bands >= 4)
			{
				// 時刻帯あり: VALUE<z>_0 ～ VALUE<z>_3
				for (int b = 0; b < 4; b++)
				{
					sprintf(szKey, "VALUE%d_%d", z + 1, b);
					GetIniString(ReadINI, "LAPSE", szKey, szTmp, 100);
					double	dvV[4];
					int		nNum	= SplitValueList(szTmp, dvV, 4);
					for (int s = 0; s < nNum; s++)
					{
						CFG.lapse.lapse_rate_table[z][s][b] = dvV[s];
					}
				}
			}
			else
			{
				// 時刻帯なし: VALUE<z>（旧形式、band0のみ設定）
				sprintf(szKey, "VALUE%d", z + 1);
				GetIniString(ReadINI, "LAPSE", szKey, szTmp, 100);
				double	dvV[4];
				int		nNum	= SplitValueList(szTmp, dvV, 4);
				for (int s = 0; s < nNum; s++)
				{
					CFG.lapse.lapse_rate_table[z][s][0] = dvV[s];
				}
			}
		}
	}

	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	LoadConfigAreaCorr
// [機能]	エリア依存補正の読込（[AREA_CONFIG]。LoadConfigCore からセクション毎に分離、2-2-1）
// [引数]	ReadINI				: 読込済み設定ファイル
//			CFG					: 格納先設定情報
//			bTerrainDemPathSet	: PATH.TERRAIN_DEM_PATH の明示設定有無（LoadConfigBase が判定）
// [戻値]	0:正常 -1:失敗
// [備考]	SEASON/HOUR/n_bands の既定値は LAPSE 設定値を引き継ぐため LoadConfigLapse の後に呼ぶこと。
//			TERRAIN_CORR の妥当性検証は nInterpMethod（LoadConfigAnal）にも依存する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int LoadConfigAreaCorr(CHsIniFile& ReadINI, ConfigCore& CFG, bool bTerrainDemPathSet)
{
	char szTmp[128];

	// [AREA_CONFIG] エリア依存補正=================================================================
	{
		CFG.terrain.terrain_spring_month	= CFG.lapse.lapse_spring_month;
		CFG.terrain.terrain_summer_month	= CFG.lapse.lapse_summer_month;
		CFG.terrain.terrain_autumn_month	= CFG.lapse.lapse_autumn_month;
		CFG.terrain.terrain_n_bands			= CFG.lapse.lapse_n_bands;
		memcpy(CFG.terrain.terrain_hour_th, CFG.lapse.lapse_hour_th, sizeof(CFG.terrain.terrain_hour_th));
		ReadINI.GetInt32("AREA_CONFIG", "TERRAIN_CORR", CFG.terrain.nTerrainCorr);
		CFG.terrain.nTerrainCorr = HsClip(CFG.terrain.nTerrainCorr, 0, 2);
		ReadINI.GetFloat("AREA_CONFIG", "TERRAIN_CORR_CLIP", CFG.terrain.fTerrainCorrClip);
		if (CFG.terrain.fTerrainCorrClip < 0.0f)
		{
			CFG.terrain.fTerrainCorrClip = 0.0f;
		}
		ReadINI.GetFloat("AREA_CONFIG", "TERRAIN_CORR_COAST_MIN", CFG.terrain.fTerrainCorrCoastMin);
		if (CFG.terrain.fTerrainCorrCoastMin < 0.0f)
		{
			CFG.terrain.fTerrainCorrCoastMin = 0.0f;
		}
		ReadINI.GetFloat("AREA_CONFIG", "TERRAIN_CORR_L", CFG.terrain.fTerrainCorrL);
		if (CFG.terrain.fTerrainCorrL < 1.0f)
		{
			CFG.terrain.fTerrainCorrL = 1.0f;
		}
		GetIniString(ReadINI, "AREA_CONFIG", "SEASON", szTmp, 100);
		if (szTmp[0] != '\0')
		{
			double	dvS[3];
			if (SplitValueList(szTmp, dvS, 3) >= 3)
			{
				CFG.terrain.terrain_spring_month	= HsClip((int)dvS[0], 1, 12);
				CFG.terrain.terrain_summer_month	= HsClip((int)dvS[1], 1, 12);
				CFG.terrain.terrain_autumn_month	= HsClip((int)dvS[2], 1, 12);
			}
			else
			{
				// 値はあるが要素数不足＝区切り文字誤り等。静かに無視せず通知する（P2-5）
				PRINTF("WARNING: AREA_CONFIG SEASON は3値（春/夏/秋開始月）が必要です（指定=%s）。LAPSE設定値で継続します\n", szTmp);
			}
		}
		GetIniString(ReadINI, "AREA_CONFIG", "HOUR", szTmp, 100);
		if (szTmp[0] != '\0')
		{
			double	dvH[4];
			if (SplitValueList(szTmp, dvH, 4) >= 4)
			{
				CFG.terrain.terrain_n_bands			= 4;
				CFG.terrain.terrain_hour_th[0]		= HsClip((int)dvH[0], 0, 23);
				CFG.terrain.terrain_hour_th[1]		= HsClip((int)dvH[1], 0, 23);
				CFG.terrain.terrain_hour_th[2]		= HsClip((int)dvH[2], 0, 23);
				CFG.terrain.terrain_hour_th[3]		= HsClip((int)dvH[3], 0, 23);
			}
			else
			{
				// 値はあるが要素数不足＝区切り文字誤り等。時刻帯機能が静かに無効化されるのを防ぐ（P2-5）
				PRINTF("WARNING: AREA_CONFIG HOUR は4値が必要です（指定=%s）。LAPSE設定値で継続します\n", szTmp);
			}
		}
		const char* pszCorrKey[4] = { "WINTER_CORR", "SPRING_CORR", "SUMMER_CORR", "AUTUMN_CORR" };
		int nCorrKeys = 0;
		for (int s = 0; s < 4; s++)
		{
			GetIniString(ReadINI, "AREA_CONFIG", pszCorrKey[s], szTmp, 100);
			if (szTmp[0] == '\0')
			{
				continue;
			}
			nCorrKeys++;
			double	dvC[4];
			int		nNum	= SplitValueList(szTmp, dvC, 4);
			for (int b = 0; b < nNum; b++)
			{
				CFG.terrain.terrain_corr_table[s][b] = dvC[b];
			}
		}
		if (CFG.terrain.nTerrainCorr > 0)
		{
			if (!bTerrainDemPathSet)
			{
				PRINTF("WARNING: AREA_CONFIG.TERRAIN_CORR=%d ですが PATH.TERRAIN_DEM_PATH が未設定のため TERRAIN_CORR=0 として扱います\n", CFG.terrain.nTerrainCorr);
				CFG.terrain.nTerrainCorr = 0;
			}
			else if (CFG.terrain.nTerrainCorr == 1 && nCorrKeys < 4)
			{
				PRINTF("WARNING: AREA_CONFIG.TERRAIN_CORR=1 ですが *_CORR 設定が不足しているため TERRAIN_CORR=0 として扱います\n");
				CFG.terrain.nTerrainCorr = 0;
			}
			else if (CFG.terrain.nTerrainCorr == 2 && CFG.interp.nInterpMethod != InterpMethodToInt(INTERP_BARNES))
			{
				PRINTF("WARNING: AREA_CONFIG.TERRAIN_CORR=2 は INTERP.METHOD=3(Barnes) のみ対応のため TERRAIN_CORR=0 として扱います\n");
				CFG.terrain.nTerrainCorr = 0;
			}
		}
	}

	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	LoadConfigCore
// [機能]	共通解析条件設定構造体（ConfigCore）へ設定ファイル値を読込
//			未記載項目は InitConfigCore() の既定値を維持し、読込値は必要に応じて検証/クリップする
// [引数]	ReadINI	: 読込済み設定ファイル（LoadConfigRun と共有。アクセス記録の一元化のため、P2-5）
//			CFG		: 格納先設定情報
// [戻値]	0:正常 -1:失敗
// [備考]	セクション群毎の LoadConfig* に分離（2-2-1）。呼出順は旧一体実装の読込順を維持すること
//			（AREA_CONFIG は LAPSE/INTERP の読込結果に、INTERP/LAPSE は RUN の PARALLEL_SLICES に依存）。
//			パレット・凡例・ファイルキー検証は FinalizeConfigCore に分離（P3-4）
// [作成]	2026/03/22	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int LoadConfigCore(CHsIniFile& ReadINI, ConfigCore& CFG)
{
	bool	bTerrainDemPathSet	= false;

	if (LoadConfigBase(ReadINI, CFG, bTerrainDemPathSet) < 0)			{	return -1;	}
	if (LoadConfigAnal(ReadINI, CFG) < 0)								{	return -1;	}
	if (LoadConfigStatOut(ReadINI, CFG) < 0)							{	return -1;	}
	if (LoadConfigFileOut(ReadINI, CFG) < 0)							{	return -1;	}
	if (LoadConfigThresholdArea(ReadINI, CFG) < 0)						{	return -1;	}
	if (LoadConfigLapse(ReadINI, CFG) < 0)								{	return -1;	}
	if (LoadConfigAreaCorr(ReadINI, CFG, bTerrainDemPathSet) < 0)		{	return -1;	}

	// 読込後の派生初期化（パレット生成・凡例・ファイルキー検証）=================================
	FinalizeConfigCore(CFG);

	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	FinalizeConfigCore
// [機能]	設定読込後の派生初期化（LoadConfigCore 末尾から分離、P3-4、レビュー5-B-2）
//			パレット生成（g_IsothermPAL / g_MergedPAL）、凡例画像初期化、
//			ファイルキー・エリア名のWindows禁止文字検証を行う
// [引数]	CFG	: 読込済み設定（閾値・PNGレンジ・ファイルキー・エリア名を参照）
// [戻値]	なし
// [備考]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void FinalizeConfigCore(ConfigCore& CFG)
{
	// パレット生成（256色）========================================================================
	// グローバル変数だがここで初期化
	// インデックス0〜nThr-1: 境界閾値色（寒暖グラデーション: 青→シアン→緑→黄→赤）
	// インデックス253: 非境界陸地（グレー）
	// インデックス254: 白
	// インデックス255: 海・NoData（黒）
	// 閾値色: HSV風グラデーション（青→赤, 最低温=青, 最高温=赤）
	int		nThr	= CFG.threshold.nCntThresholds;
	for (int c = 0; c < nThr && c < 16; c++)
	{
		int		idx	= HsClip((int)((float)(CFG.threshold.nvThresholds[c] - CFG.png.nCfgPNG_TempMin) /
									(float)(CFG.png.nCfgPNG_TempMax - CFG.png.nCfgPNG_TempMin) * 250.f),
							0, 250);
		g_IsothermPAL[c*3+0]	= g_PseudoPAL[idx*3+0];
		g_IsothermPAL[c*3+1]	= g_PseudoPAL[idx*3+1];
		g_IsothermPAL[c*3+2]	= g_PseudoPAL[idx*3+2];
	}
	// インデックス253: グレー（非境界陸地）
	g_IsothermPAL[253 * 3 + 0]	=
	g_IsothermPAL[253 * 3 + 1]	=
	g_IsothermPAL[253 * 3 + 2]	= 96;
	// インデックス254: 白（インポーズ文字）
	g_IsothermPAL[254 * 3 + 0]	=
	g_IsothermPAL[254 * 3 + 1]	=
	g_IsothermPAL[254 * 3 + 2]	= 255;
	// インデックス255: 黒（海）
	g_IsothermPAL[255 * 3 + 0]	=
	g_IsothermPAL[255 * 3 + 1]	=
	g_IsothermPAL[255 * 3 + 2]	= 0;

	// マージ画像用パレット（g_MergedPAL）生成=============================================
	// 0～236  : 気温分布（g_PseudoPALの256エントリを237階調にリマップ）
	// 237～252: 等温線閾値色（g_IsothermPALの0～15と同色）
	// 253     : 等温線背景・非境界陸地（グレー）
	// 254     : 文字インポーズ（白）
	// 255     : 海（黒）
	// 237～252: 等温線閾値色（g_IsothermPALの0～15と同色）
	for (int c = 0; c < 16; c++)
	{
		g_MergedPAL[(237 + c) * 3 + 0] = g_IsothermPAL[c * 3 + 0];
		g_MergedPAL[(237 + c) * 3 + 1] = g_IsothermPAL[c * 3 + 1];
		g_MergedPAL[(237 + c) * 3 + 2] = g_IsothermPAL[c * 3 + 2];
	}
	// 253: グレー（非境界陸地 / 等温線背景）
	g_MergedPAL[253 * 3 + 0]	=
	g_MergedPAL[253 * 3 + 1]	=
	g_MergedPAL[253 * 3 + 2]	= 96;
	// 254: 白（文字インポーズ）
	g_MergedPAL[254 * 3 + 0]	=
	g_MergedPAL[254 * 3 + 1]	=
	g_MergedPAL[254 * 3 + 2]	= 255;
	// 255: 黒（海）
	g_MergedPAL[255 * 3 + 0]	=
	g_MergedPAL[255 * 3 + 1]	=
	g_MergedPAL[255 * 3 + 2]	= 0;

	// 凡例初期化===================================================================================
	InitOutputLegends(CFG);

	// ファイルキー文字列バリデーション（Windowsファイル名不正文字チェック）========================
	SanitizeFileKey(CFG.path.szFileKey,     "FILE_KEY");
	SanitizeFileKey(CFG.path.szStatFileKey, "FILE_KEY_ST");
	for (int ai = 0; ai < CFG.area.nAreas; ai++)
	{
		char szBuf[64];
		snprintf(szBuf, sizeof(szBuf), "AREA[%d].name", ai);
		SanitizeFileKey(CFG.area.areaDefs[ai].szName, szBuf);
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [機能]	実行動作定義構造体（ConfigRun）の初期化
// [引数]	CFG	: 格納先
// [戻値]	なし
// [備考]	なし
// [作成]	2026/03/22	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void InitConfigRun(ConfigRun& CFG)
{
	memset(&CFG, 0, sizeof(CFG));
	// [RUN]
	CFG.nRunMode = RUN_MODE_CONTINUOUS;
	CFG.nStartYear = 2000;
	CFG.nStartMonth = 1;
	CFG.nStartDay = 1;
	CFG.nStartHour = 0;
	CFG.nRunDays = 0;
	CFG.nRunCount = 4;
	// [MULTI_YEAR]
	CFG.nYearStart = 1979;
	CFG.nYearEnd = 2006;
	CFG.nTargetMonths = 0;
	memset(CFG.nTargetMonthList, 0, sizeof(CFG.nTargetMonthList));
	CFG.nTargetDays = 0;
	memset(CFG.nTargetDayList, 0, sizeof(CFG.nTargetDayList));
	CFG.nTargetHours = 0;
	memset(CFG.nTargetHourList, 0, sizeof(CFG.nTargetHourList));
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [構造体]	RunModeDef
// [機能]	RUN.MODE 文字列と内部モード番号の対応を保持する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
struct RunModeDef
{
	const char*		name;
	int				mode;
	bool			deprecated;
};

static const RunModeDef g_RunModeDefs[] =
{
	{ "CONTINUOUS",		RUN_MODE_CONTINUOUS,			false },
	{ "MULTI_YEAR",		RUN_MODE_MULTI_YEAR,			false },
	{ "PARAM_SCAN",		RUN_MODE_PARAM_SCAN_DEPRECATED,	true  },
	{ "COMPARE",		RUN_MODE_COMPARE_DEPRECATED,	true  },
	{ "VALUE_SURVEY",	RUN_MODE_VALUE_SURVEY,			false },
	{ "EVAL_INTERP",	RUN_MODE_EVAL_INTERP,			false },
	{ "OPTIM_PARAMS",	RUN_MODE_OPTIM_PARAMS,			false },
	{ "AREA_CHAR",		RUN_MODE_AREA_CHAR,				false },
	{ "ST_NBR_EVAL",	RUN_MODE_ST_NBR_EVAL,			false },
};

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	FindRunModeDef
// [機能]	RUN.MODE 文字列から定義テーブルを検索する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static const RunModeDef* FindRunModeDef(const char* pszMode)
{
	for (int i = 0; i < (int)(sizeof(g_RunModeDefs) / sizeof(g_RunModeDefs[0])); i++)
	{
		if (!strcmp(pszMode, g_RunModeDefs[i].name))
		{
			return &g_RunModeDefs[i];
		}
	}
	return nullptr;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	GetRunModeName
// [機能]	内部モード番号から RUN.MODE 名を逆引きする（analysis_summary 等の可読表示用、レビュー7-11）
// [引数]	nMode	: 内部モード番号（RUN_MODE_*）
// [戻値]	モード名（未定義番号は "UNKNOWN"）
// [備考]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
const char* GetRunModeName(int nMode)
{
	for (int i = 0; i < (int)(sizeof(g_RunModeDefs) / sizeof(g_RunModeDefs[0])); i++)
	{
		if (g_RunModeDefs[i].mode == nMode)
		{
			return g_RunModeDefs[i].name;
		}
	}
	return "UNKNOWN";
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	WarnDuplicateConfigList
// [機能]	設定リスト内の重複値をWARNING表示する
// [引数]	pszName	: 設定名
//			pList	: 値リスト
//			nCount	: 値数
// [戻値]	なし
// [備考]	重複は動作継続可能なためエラーではなくWARNINGとする
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void WarnDuplicateConfigList(const char* pszName, const int* pList, int nCount)
{
	for (int i = 0; i < nCount; i++)
	{
		for (int j = i + 1; j < nCount; j++)
		{
			if (pList[i] == pList[j])
			{
				PRINTF("WARNING: %s に重複値 %d が含まれています\n", pszName, pList[i]);
				break;
			}
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	ValidateIntConfigListRange
// [機能]	設定リストの値範囲を検証する
// [引数]	pszName	: 設定名
//			pList	: 値リスト
//			nCount	: 値数
//			nMin	: 最小値
//			nMax	: 最大値
// [戻値]	0=正常、-1=範囲外あり
// [備考]	LoadConfigRun内のGetIntListで通常は範囲内に補正済み
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int ValidateIntConfigListRange(const char* pszName, const int* pList, int nCount, int nMin, int nMax)
{
	for (int i = 0; i < nCount; i++)
	{
		if (pList[i] < nMin || pList[i] > nMax)
		{
			PRINTF("Error: %s entry=%d is out of range (%d-%d)\n", pszName, pList[i], nMin, nMax);
			return -1;
		}
	}
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数] ParseContinuousIntList
// [機能] CONTINUOUS設定の非負整数リストを厳密に読む
// [引数] text:設定文字列、out:格納先[n]、n:2または4
//        allowEmptyLast:2要素目の空欄を0として許可するか
// [戻値] true:成功、false:不正。失敗時outは変更しない
// [備考] 半角空白/タブ、先頭+、区切り/と,を許可。負値は拒否
static bool ParseContinuousIntList(const char* text, int* out, int n, bool allowEmptyLast)
{
	if (!text || !out || (n != 2 && n != 4) || (allowEmptyLast && n != 2))
	{
		return false;
	}
	int			values[4]	= {};
	const char*	p			= text;
	for (int i = 0; i < n; i++)
	{
		while (*p == ' ' || *p == '\t')
		{
			p++;
		}
		if (allowEmptyLast && i == n - 1 && *p == '\0')
		{
			values[i] = 0;
			break;
		}
		if (*p == '+')
		{
			p++;
		}
		if (*p < '0' || *p > '9')
		{
			return false;
		}
		int	value	= 0;
		while (*p >= '0' && *p <= '9')
		{
			const int	digit	= *p - '0';
			if (value > (INT_MAX - digit) / 10)
			{
				return false;
			}
			value = value * 10 + digit;
			p++;
		}
		values[i] = value;
		while (*p == ' ' || *p == '\t')
		{
			p++;
		}
		if (i == n - 1)
		{
			if (*p != '\0')
			{
				return false;
			}
		}
		else
		{
			if (*p != '/' && *p != ',')
			{
				return false;
			}
			p++;
		}
	}
	for (int i = 0; i < n; i++)
	{
		out[i] = values[i];
	}
	return true;
}

// [関数] ValidateContinuousRunConfig
// [機能] CONTINUOUSの確定日時と有効期間を検証する
// [引数] CFG:検証する実行設定。変更しない
// [戻値] 0:正常または対象外、-1:不正
// [備考] 日数優先の変換後に呼ぶ。値の補正は行わない
int ValidateContinuousRunConfig(const ConfigRun& CFG)
{
	if (CFG.nRunMode != RUN_MODE_CONTINUOUS)
	{
		return 0;
	}
	if (CFG.nStartYear < 1976 || CFG.nStartYear > 2100 ||
		CFG.nStartMonth < 1 || CFG.nStartMonth > 12 ||
		CFG.nStartDay < 1 || CFG.nStartDay > DaysOfMonth(CFG.nStartYear, CFG.nStartMonth) ||
		CFG.nStartHour < 0 || CFG.nStartHour > 23)
	{
		PRINTF("Error: RUN.CONT_START invalid date/time=%d/%d/%d/%d\n",
			CFG.nStartYear, CFG.nStartMonth, CFG.nStartDay, CFG.nStartHour);
		return -1;
	}
	if (CFG.nRunDays < 0 || CFG.nRunDays > INT_MAX / 24 || CFG.nRunCount <= 0)
	{
		PRINTF("Error: RUN.CONT_DUR invalid hours=%d days=%d\n", CFG.nRunCount, CFG.nRunDays);
		return -1;
	}
	if (CFG.nRunDays > 0 && (CFG.nRunCount != CFG.nRunDays * 24 || CFG.nStartHour != 0))
	{
		PRINTF("Error: RUN.CONT_DUR inconsistent normalized days/hours\n");
		return -1;
	}
	return 0;
}

// [関数] LoadContinuousRunConfig
// [機能] CONT_START/CONT_DURを検証して安全に反映する
// [引数] ReadINI:読込済みINI、CFG:入出力設定
// [戻値] 0:成功または対象外、-1:不正。失敗時CFGを変更しない
// [備考] 日数優先。補正前の開始時刻も検証する
static int LoadContinuousRunConfig(CHsIniFile& ReadINI, ConfigRun& CFG)
{
	if (CFG.nRunMode != RUN_MODE_CONTINUOUS)
	{
		return 0;
	}
	ConfigRun	tmp		= CFG;
	char		text[128]	= {};
	int			start[4]	= {};
	int			duration[2]	= {};
	GetIniString(ReadINI, "RUN", "CONT_START", text, (int)sizeof(text));
	if (text[0] != '\0')
	{
		if (strlen(text) >= sizeof(text) - 1 || !ParseContinuousIntList(text, start, 4, false))
		{
			PRINTF("Error: RUN.CONT_START invalid integer list\n");
			return -1;
		}
		tmp.nStartYear	= start[0];
		tmp.nStartMonth	= start[1];
		tmp.nStartDay	= start[2];
		tmp.nStartHour	= start[3];
	}
	// 日数優先で開始時刻を上書きする前に、生の日時を検証する。
	ConfigRun	dateCheck	= tmp;
	dateCheck.nRunDays	= 0;
	dateCheck.nRunCount	= 1;
	if (ValidateContinuousRunConfig(dateCheck) < 0)
	{
		return -1;
	}
	GetIniString(ReadINI, "RUN", "CONT_DUR", text, (int)sizeof(text));
	if (text[0] != '\0')
	{
		if (strlen(text) >= sizeof(text) - 1 || !ParseContinuousIntList(text, duration, 2, true))
		{
			PRINTF("Error: RUN.CONT_DUR invalid integer list\n");
			return -1;
		}
		tmp.nRunCount	= duration[0];
		tmp.nRunDays		= duration[1];
	}
	if (tmp.nRunDays < 0 || tmp.nRunDays > INT_MAX / 24)
	{
		PRINTF("Error: RUN.CONT_DUR days out of range=%d\n", tmp.nRunDays);
		return -1;
	}
	if (tmp.nRunDays > 0)
	{
		tmp.nRunCount	= tmp.nRunDays * 24;
		tmp.nStartHour	= 0;
	}
	if (ValidateContinuousRunConfig(tmp) < 0)
	{
		return -1;
	}
	CFG = tmp;
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	ValidateConfigRun
// [機能]	ConfigRun読込後の整合性を検証する
// [引数]	CFG	: 検証対象の実行設定
// [戻値]	0=正常、-1=エラー
// [備考]	LoadConfigRun末尾に組み込み、月/日/時刻/評価手法リストの正本検証点とする
//			CONTINUOUSの実在日時と正規化済み期間も検証する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int ValidateConfigRun(const ConfigRun& CFG)
{
	if (!IsValidRunModeValue(CFG.nRunMode) || CFG.nRunMode == RUN_MODE_COMPARE_DEPRECATED)
	{
		PRINTF("Error: invalid RUN.MODE internal value=%d\n", CFG.nRunMode);
		return -1;
	}
	if (ValidateContinuousRunConfig(CFG) < 0)
	{
		return -1;
	}
	if ((CFG.nRunMode == RUN_MODE_EVAL_INTERP || CFG.nRunMode == RUN_MODE_OPTIM_PARAMS) &&
		CFG.nStartDay > DaysOfMonth(CFG.nStartYear, CFG.nStartMonth))
	{
		PRINTF("Error: RUN.CONT_START invalid date=%d/%d/%d\n", CFG.nStartYear, CFG.nStartMonth, CFG.nStartDay);
		return -1;
	}
	if (ValidateIntConfigListRange("RUN.MULTI_MONTH", CFG.nTargetMonthList, CFG.nTargetMonths, 1, 12) < 0)	{	return -1;	}
	if (ValidateIntConfigListRange("RUN.DAYS", CFG.nTargetDayList, CFG.nTargetDays, 1, 31) < 0)				{	return -1;	}
	if (ValidateIntConfigListRange("RUN.HOURS", CFG.nTargetHourList, CFG.nTargetHours, 0, 23) < 0)			{	return -1;	}
	WarnDuplicateConfigList("RUN.MULTI_MONTH", CFG.nTargetMonthList, CFG.nTargetMonths);
	WarnDuplicateConfigList("RUN.DAYS", CFG.nTargetDayList, CFG.nTargetDays);
	WarnDuplicateConfigList("RUN.HOURS", CFG.nTargetHourList, CFG.nTargetHours);
	if ((CFG.nRunMode == RUN_MODE_MULTI_YEAR || CFG.nRunMode == RUN_MODE_ST_NBR_EVAL) && CFG.nTargetMonths < 1)
	{
		PRINTF("Error: %s mode requires at least one target month in MULTI_MONTH\n", GetRunModeName(CFG.nRunMode));
		return -1;
	}
	if (CFG.nRunMode == RUN_MODE_ST_NBR_EVAL)
	{
		if (CFG.nTargetDays < 1)
		{
			PRINTF("Error: ST_NBR_EVAL mode requires DAYS\n");
			return -1;
		}
		if (CFG.nTargetHours < 1)
		{
			PRINTF("Error: ST_NBR_EVAL mode requires HOURS\n");
			return -1;
		}
	}
	for (int i = 0; i < CFG.nEvalMethodCount; i++)
	{
		const int nMethod = CFG.nEvalMethods[i];
		if (InterpMethodFromInt(nMethod) == INTERP_UNKNOWN || !IsSupportedInterpMethod(nMethod))
		{
			PRINTF("Error: EVAL_METHODS entry=%d is invalid or unsupported\n", nMethod);
			return -1;
		}
	}
	WarnDuplicateConfigList("RUN.EVAL_METHODS", CFG.nEvalMethods, CFG.nEvalMethodCount);
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	LoadConfigRun
// [機能]	実行動作定義構造体（ConfigRun）の設定からの読込
//			未記載項目はデフォルト値を維持
// [引数]	ReadINI	: 読込済み設定ファイル（LoadConfigCore と共有。アクセス記録の一元化のため、P2-5）
//			CFG		: 格納先設定情報
// [戻値]	0:正常 -1:失敗
// [備考]	なし
// [作成]	2026/03/22	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int LoadConfigRun(CHsIniFile& ReadINI, ConfigRun& CFG)
{
	char szTmp[128] = {};

	// [RUN]
	if (GetIniString(ReadINI, "RUN", "MODE", szTmp, 100) && szTmp[0] != '\0')
	{
		const RunModeDef* pModeDef = FindRunModeDef(szTmp);
		if (!pModeDef)
		{
			PRINTF("Error: unknown RUN.MODE=%s\n", szTmp);
			return -1;
		}
		if (pModeDef->deprecated)
		{
			if (!strcmp(pModeDef->name, "COMPARE"))
			{
				// mode3（COMPARE）は VER.0.4.6.413 で廃止。手法別LOOCV比較は EVAL_INTERP、coast_L等のパラメータ比較は OPTIM_PARAMS に統合
				PRINTF("Error: MODE=COMPARE は廃止されました（VER.0.4.6.413）。MODE=EVAL_INTERP または OPTIM_PARAMS を使用してください\n");
			}
			else if (!strcmp(pModeDef->name, "PARAM_SCAN"))
			{
				PRINTF("Error: MODE=PARAM_SCAN は雨量評価機能の削除に伴い廃止されました。気温解析目的の MODE を使用してください\n");
			}
			else
			{
				PRINTF("Error: MODE=%s は廃止されました\n", pModeDef->name);
			}
			return -1;
		}
		CFG.nRunMode = pModeDef->mode;
	}
	if (CFG.nRunMode == RUN_MODE_CONTINUOUS)
	{
		if (LoadContinuousRunConfig(ReadINI, CFG) < 0)
		{
			return -1;
		}
	}
	else
	{
		const bool	bPointMode	= (CFG.nRunMode == RUN_MODE_EVAL_INTERP || CFG.nRunMode == RUN_MODE_OPTIM_PARAMS);
		{
			GetIniString(ReadINI, "RUN", "CONT_START", szTmp, 100);
			double	dvDT[4];
			if (SplitValueList(szTmp, dvDT, 4) >= 4)
			{
				CFG.nStartYear		= HsClip((int)dvDT[0], 1976, 2100);
				CFG.nStartMonth		= HsClip((int)dvDT[1], 1, 12);
				CFG.nStartDay		= HsClip((int)dvDT[2], 1, 31);
				CFG.nStartHour		= HsClip((int)dvDT[3], 0, 23);
				// 単一時刻を評価するモードでは、範囲外の値を黙って別日時に置き換えない
				if (bPointMode &&
					((double)CFG.nStartYear != dvDT[0] || (double)CFG.nStartMonth != dvDT[1] ||
					 (double)CFG.nStartDay != dvDT[2] || (double)CFG.nStartHour != dvDT[3]))
				{
					PRINTF("Error: RUN.CONT_START invalid date/time=%s\n", szTmp);
					return -1;
				}
			}
			else if (szTmp[0] != '\0')
			{
				// 値はあるが要素数不足。設定が静かに無視されるのを防ぐ（P2-5）
				PRINTF("WARNING: RUN CONT_START は「年/月/日/時」の4値が必要です（指定=%s）。既定値で継続します\n", szTmp);
			}
		}
		{
			GetIniString(ReadINI, "RUN", "CONT_DUR", szTmp, 100);
			double	dvDUR[2];
			if (SplitValueList(szTmp, dvDUR, 2) >= 2)
			{
				CFG.nRunCount		= (int)dvDUR[0];
				CFG.nRunDays		= (int)dvDUR[1];
				if (CFG.nRunDays > 0)
				{
					// 日数指定時は日単位で揃える（開始時刻は0時へ強制リセット。時刻指定を生かす場合は日数部を0にする）
					CFG.nRunCount = CFG.nRunDays * 24;
					// EVAL_INTERP / OPTIM_PARAMS は CONT_START の1時刻だけを評価するため時刻を維持する
					if (!bPointMode)
					{
						CFG.nStartHour = 0;
					}
				}
			}
			else if (szTmp[0] != '\0')
			{
				// 値はあるが要素数不足。設定が静かに無視されるのを防ぐ（P2-5）
				PRINTF("WARNING: RUN CONT_DUR は「時/日」の2値が必要です（指定=%s）。既定値で継続します\n", szTmp);
			}
		}
	}
	{
		GetIniString(ReadINI, "RUN", "MULTI_YEAR", szTmp, 100);
		double	dvY[2];
		if (SplitValueList(szTmp, dvY, 2) >= 2)
		{
			CFG.nYearStart		= HsClip((int)dvY[0], 1976, 2100);
			CFG.nYearEnd		= HsClip((int)dvY[1], CFG.nYearStart, 2100);
		}
		else if (szTmp[0] != '\0')
		{
			// 値はあるが要素数不足。設定が静かに無視されるのを防ぐ（P2-5）
			PRINTF("WARNING: RUN MULTI_YEAR は「開始年/終了年」の2値が必要です（指定=%s）。既定値で継続します\n", szTmp);
		}
	}
	{
		ReadINI.GetIntList("RUN", "MULTI_MONTH", CFG.nTargetMonthList, CFG.nTargetMonths, 12, 1, 12, true, false);
	}
	if (CFG.nRunMode == RUN_MODE_MULTI_YEAR && CFG.nTargetMonths < 1)
	{
		PRINTF("Error: MULTI_YEAR mode requires at least one target month in MULTI_MONTH\n");
		return -1;
	}
	{
		ReadINI.GetIntList("RUN", "DAYS", CFG.nTargetDayList, CFG.nTargetDays, 31, 1, 31, true, false);
	}
	{
		ReadINI.GetIntList("RUN", "HOURS", CFG.nTargetHourList, CFG.nTargetHours, 24, 0, 23, true, false);
	}
	if (CFG.nRunMode == RUN_MODE_ST_NBR_EVAL)
	{
		if (CFG.nTargetMonths < 1)
		{
			PRINTF("Error: ST_NBR_EVAL mode requires at least one target month in MULTI_MONTH\n");
			return -1;
		}
		if (CFG.nTargetDays < 1)
		{
			PRINTF("Error: ST_NBR_EVAL mode requires DAYS\n");
			return -1;
		}
		if (CFG.nTargetHours < 1)
		{
			PRINTF("Error: ST_NBR_EVAL mode requires HOURS\n");
			return -1;
		}
	}
	// [EVAL_INTERP] 評価補間手法番号リスト（「/」区切り）
	{
		int vMethods[8] = {};
		int nMethodNum = 0;
		ReadINI.GetIntList("RUN", "EVAL_METHODS", vMethods, nMethodNum, 8,
							InterpMethodToInt(INTERP_IDW), InterpMethodToInt(INTERP_KRIGING_OK), false, false);
		CFG.nEvalMethodCount = 0;
		for (int i = 0; i < nMethodNum && CFG.nEvalMethodCount < 8; i++)
		{
			const int nMethod = vMethods[i];
			if (nMethod < InterpMethodToInt(INTERP_IDW) || nMethod > InterpMethodToInt(INTERP_KRIGING_OK))
			{
				PRINTF("Error: unsupported EVAL_METHODS entry=%d (valid range: 0-%d)\n", nMethod, InterpMethodToInt(INTERP_KRIGING_OK));
				return -1;
			}
			if (!IsSupportedInterpMethod(nMethod))
			{
				PRINTF("Error: EVAL_METHODS entry=%d (%s) is not implemented yet\n",
					nMethod, GetInterpMethodName(nMethod));
				return -1;
			}
			CFG.nEvalMethods[CFG.nEvalMethodCount++] = nMethod;
		}
		if (CFG.nRunMode == RUN_MODE_EVAL_INTERP && CFG.nEvalMethodCount == 0)
		{
			// 未指定時はBarnes（3）をデフォルトとする
			CFG.nEvalMethods[0]  = InterpMethodToInt(INTERP_BARNES);
			CFG.nEvalMethodCount = 1;
		}
	}
	return ValidateConfigRun(CFG);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
