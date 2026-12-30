#pragma once
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	装置		:	AMT(Advanced Mesh Temperature）解析システム
//	ファイル名	:	AMTCore.h
//	目的		:	AMT共通構造体、定数、インライン関数定義
//	作成		:	2026/03/21	渡辺　裕朗
//	修正		:	2026/03/22	渡辺　裕朗
//						DataAnal.mBoundMask[SHTEMP_SLOTS_MAX][THR_DEF_MAX]（uint8_t）
//						→ mBoundPacked[SHTEMP_SLOTS_MAX]（uint16_t ビットパック）に変更
//						WriteGRD.hのHSS_GRD_TYPE_B16対応
//	備考		:	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#include <immintrin.h>
#include <omp.h>
#include <cstdint>
#include <cfloat>
#include <cmath>
#include <vector>
#include "TMD.h"
#include "ConvMatrix.h"					// floatマトリクス変換用
#include "Constants.h"					// PI_F / K_LAT_TO_M / EPS_* 等の共通定数

// HSS_GRD タグ関連定数（ConfigCore.szGrdChTags 等で参照、WriteGRD.h と共有）
#ifndef GRD_CH_TAGS_MAX
#define GRD_CH_TAGS_MAX		32				// 出力タグ最大数
#define GRD_CH_TAGNAME_LEN	16				// タグ名最大長
#endif

//---------------------------------------------------------------------------------------------------------------------
//	目的:	環境定数
//---------------------------------------------------------------------------------------------------------------------
// PROJのデータ（proj.db）の場所。Makefileがビルド時の場所を渡す。実行時の探索順は SetProjDataPath を参照
#define HS_TO_STR_(x)			#x
#define HS_TO_STR(x)			HS_TO_STR_(x)
#ifdef BUILD_PROJ_DIR
#define PATH_CPL_PRJ			HS_TO_STR(BUILD_PROJ_DIR)	// 引用符なしで渡された場所を文字列にする
#else
#define PATH_CPL_PRJ			""
#endif
#define SHTEMP_SLOTS_MAX	9			// mShtTemp/mBoundPacked/idx_orderの最大スロット数（並列最大8+1）
static_assert(SHTEMP_SLOTS_MAX >= 2, "SHTEMP_SLOTS_MAX must be >= 2 (need t0+t1 for flow analysis)");
#define USE_CalcBoundaryMaskAndCollectMulti		1	// 1:CalcBoundaryMaskAndCollectMulti、
													// 0:CalcBoundaryMaskAndCollect

//---------------------------------------------------------------------------------------------------------------------
//	目的:	パス精製用初期文字列
//---------------------------------------------------------------------------------------------------------------------
#define AMeDAS_PATH_FMT_DATA	"%s%d" HS_SEP "AMD%d.%02d"
#define AMeDAS_PATH_FMT_IDX 	"%s%d" HS_SEP "STNIDX" HS_SEP "IDX" HS_SEP "IDX%d.%02d"
#define AMeDAS_PATH_FMT_STN 	"%s%d" HS_SEP "STNIDX" HS_SEP "STN" HS_SEP "STN%d.%02d"
#define AMeDAS_PATH_FMT_ADS 	"%s%d" HS_SEP "STNIDX" HS_SEP "ADS" HS_SEP "ADS%d.%02d"

//---------------------------------------------------------------------------------------------------------------------
//	目的:	 補間手法 選択定数（VER.0.4.6.202 で enum class へ移行、5-B-11対応）
//			INI由来のConfigCore/ConfigRunはint保持、補間コア内部はInterpMethodで扱う。
//---------------------------------------------------------------------------------------------------------------------
enum class InterpMethod : int
{
	UNKNOWN			= -1,
	IDW				= 0,			// IDW（Inverse Distance Weighted、逆距離加重）法
	RBF_GAUSS		= 1,			// ガウシアンRBF(Radial Basis Function Interpolation) 法
	SHEPARD			= 2,			// Shepard修正IDW（べき乗可変）
	BARNES			= 3,			// Barnes法（1Pass）
	BARNES2PASS		= 4,			// Barnes法（2Pass）　⇒　観測点密度不足で逆効果
	TPS				= 5,			// TPS（Thin Plate Spline）法　⇒　演算時間の関係で不適
	KRIGING_S		= 6,			// 簡易クリギング（定常・球形バリオグラム由来の共分散重み）
	KRIGING_OK		= 7,			// Ordinary Kriging近似（近傍点固定・球形共分散）
};

static constexpr InterpMethod INTERP_UNKNOWN		= InterpMethod::UNKNOWN;
static constexpr InterpMethod INTERP_IDW			= InterpMethod::IDW;
static constexpr InterpMethod INTERP_RBF_GAUSS		= InterpMethod::RBF_GAUSS;
static constexpr InterpMethod INTERP_SHEPARD		= InterpMethod::SHEPARD;
static constexpr InterpMethod INTERP_BARNES			= InterpMethod::BARNES;
static constexpr InterpMethod INTERP_BARNES2PASS	= InterpMethod::BARNES2PASS;
static constexpr InterpMethod INTERP_TPS			= InterpMethod::TPS;
static constexpr InterpMethod INTERP_KRIGING_S		= InterpMethod::KRIGING_S;
static constexpr InterpMethod INTERP_KRIGING_OK		= InterpMethod::KRIGING_OK;

inline int InterpMethodToInt(InterpMethod method)
{
	return static_cast<int>(method);
}

inline InterpMethod InterpMethodFromInt(int method)
{
	return (method >= InterpMethodToInt(INTERP_IDW) && method <= InterpMethodToInt(INTERP_KRIGING_OK))
		? static_cast<InterpMethod>(method)
		: INTERP_UNKNOWN;
}

// 補間手法メタデータ（VER.0.4.6.172、8-8対応）。手法名文字列の重複定義を排除しテーブル駆動化。
// CalcWeight の重み計算 switch は性能ホットパスのため対象外（名前文字列のみ集約）。
typedef struct {
	InterpMethod	method;			// INTERP_* 定数
	const char*	szShortName;	// 短縮名（解析概要・ファイル等。例 "BARNES_2PASS"）
	const char*	szJaName;		// 日本語名（ログ表示用。例 "Barnes 2Pass法"）
} InterpMethodInfo;

const char* GetInterpMethodName(InterpMethod method);	// 短縮名を返す（不正値は "UNKNOWN"）
const char* GetInterpMethodName(int method);
const char* GetInterpMethodJaName(InterpMethod method);	// 日本語名を返す（不正値は "Unknown interpolation method"）
const char* GetInterpMethodJaName(int method);

//---------------------------------------------------------------------------------------------------------------------
//	目的:	 ベクトル解析選択定数
//---------------------------------------------------------------------------------------------------------------------
#define HS_ALPHA_SQ 		0.1f
#define HS_ITER 			32

//---------------------------------------------------------------------------------------------------------------------
//	目的:	エリア定義用の定数
//---------------------------------------------------------------------------------------------------------------------
#define AREA_DEF_MAX			32					// エリア最大数（uint32_tビットマスク対応）
#define OBTAIN_AREA				33					// 集計情報確保数（AREA_DEF_MAXアクセスで全領域）
#define AREA_NAME_LEN			32					// エリア名最大長
#define POI_MAX					16					// POI最大数
#define POI_NAME_LEN			64					// POI名最大長
//---------------------------------------------------------------------------------------------------------------------
//	目的:	閾値気温定義用の定数
//---------------------------------------------------------------------------------------------------------------------
#define THR_DEF_MAX		16					// 閾値最大数

// HOURLY_BUF_MAX: 確保上限（最大月長 31日×24時間=744、VER.0.4.6.171 で 800→744、1-6対応）
// 実行時の蓄積上限は AreaStats.nHourlyCapacity = DaysOfMonth(y,m)×24 を使う（月毎に更新）
#define HOURLY_BUF_MAX			744 				// 31日×24時間
// pHourlyBuf列構成: datetime(4) + 閾値別px(THR_DEF_MAX×OBTAIN_AREA)  ※ratio出力時は出力側でfloat計算
#define HOURLY_COLS_MAX	(4 + THR_DEF_MAX * OBTAIN_AREA)

//---------------------------------------------------------------------------------------------------------------------
//	目的:	確率マップ・ヒストグラム定数
//
//	[出力レイヤ設計思想 5-B-5/8-10対応、VER.0.4.6.171]
//	* TEMP_HIST_* / THIST_* 系定数は temp_hist_hourly.nc のビン定義であり、
//	  以下3者すべてで厳密一致が必須:
//		① 本ヘッダ (AMTCore.h) の定数定義
//		② HourlyStatNetCDF.h:CTempHistHourNC のスキーマ
//		③ tools/cnv_thist_nc2tsv.py 冒頭の同名定数
//	* 値変更時は3者連動更新必須（不一致で NC 解釈が崩れ、利用者目視の数値も食い違う）。
//	* 利用者は「同じデータ→同じ数値」を要求（丸目誤差の説明では納得しない）ため、
//	  集計式・ビン定義・書式の3者完全同期が大前提。
//---------------------------------------------------------------------------------------------------------------------
#define PROB_U16_SCALE			500.0f				// 確率マップスケール（uint16_t格納時: 0.002精度、0～500）
#define HIST_BINS				21					// ヒストグラムビン数（0.0～1.0を0.05刻み）
#define TEMP_HIST_BINS			1000				// 気温ヒストグラムビン数（-50.0～+50.0℃、0.1℃刻み）中央値導出用
#define TEMP_HIST_MIN			(-50.0f)			// 気温ヒストグラム下限（両用）/ Python 同名定数と一致必須
#define TEMP_HIST_RES			(0.1f)				// 気温ヒストグラム分解能（℃/bin）/ Python 同名定数と一致必須
#define THIST_BINS				200					// 気温ヒストグラム（出力用）ビン数（-50.0～+50.0℃、0.5℃刻み）/ Python 同名定数と一致必須
#define THIST_RES				(0.5f)				// 気温ヒストグラム（出力用）分解能（℃/bin）/ Python 同名定数と一致必須
#define HIST_STEP				0.05f				// ヒストグラムビン幅

//---------------------------------------------------------------------------------------------------------------------
//	目的:	動作モード定数（mode/dir/flag 引数の意図明示）
//			既存int境界の mode/dir は呼出側で enum 名を使い、P2-2対象のboolフラグはシグネチャも enum 受けにする。
//---------------------------------------------------------------------------------------------------------------------
// CalcProbMonthStat の mode（集計スコープ）
typedef enum {
	PROB_SCOPE_MONTHLY	= 0,				// 月次集計（pCountsM のみ）
	PROB_SCOPE_ANNUAL	= 1,				// 全期間集計（pCountsA も使用）
} ProbStatScope;
// CalcProbMonthStat の dir（閾値方向）
typedef enum {
	PROB_DIR_LO			= 0,				// 閾値以下（pCountsM/pCountsA）
	PROB_DIR_HI			= 1,				// 閾値以上（nAnalProb=3では「有効回数－閾値未満の回数」で求める）
} ProbDir;
// OutputTempStatHour / OutputTempHistHour の mode（テキスト出力可否）
typedef enum {
	TEXT_OUT_ON			= 0,				// テキスト出力あり（通常）
	TEXT_OUT_SKIP		= 1,				// テキスト出力スキップ（THINNING間引き時、NCのみ出力）
} TextOutMode;
// CalcBoundaryMaskAndCollect の mode（境界マスク生成有無）
typedef enum {
	BOUNDARY_COLLECT_WITH_MASK	= 0,		// 境界マスク生成＋集計
	BOUNDARY_COLLECT_STATS_ONLY	= 1,		// 集計のみ（境界マスクは別経路で生成）
} BoundaryCollectMode;
// FlushAllTextOut の nHistMode（時別ヒストグラムNetCDFの書き方）
typedef enum {
	NC_HIST_FLUSH_SYNC	= 0,				// 書き終わるまで待つ
	NC_HIST_FLUSH_ASYNC	= 1,				// 別スレッドで書く（次のFlushAllTextOutで完了を待つ）
	NC_HIST_FLUSH_SKIP	= 2					// 書かない（直後にもう一度呼ぶ場合）
} NcHistFlushMode;

// FlushMonth / FlushMonthProbability の mode（月別確率画像出力有無）
typedef enum {
	PROB_IMAGE_SKIP		= 0,				// 月別確率画像を出力しない
	PROB_IMAGE_OUTPUT	= 1,				// 月別確率画像を出力する
} ProbImageMode;

//---------------------------------------------------------------------------------------------------------------------
//	目的:	RUN.MODE 定数（設定文字列と実行分岐の単一対応、VER.0.4.6.444、8-3対応）
//			mode3 は旧 COMPARE の欠番として保持し、再採番しない。
//---------------------------------------------------------------------------------------------------------------------
typedef enum {
	RUN_MODE_CONTINUOUS			= 0,		// CONTINUOUS
	RUN_MODE_MULTI_YEAR			= 1,		// MULTI_YEAR
	RUN_MODE_PARAM_SCAN_DEPRECATED	= 2,	// 旧 PARAM_SCAN（雨量評価機能削除に伴い廃止、ロードエラー）
	RUN_MODE_COMPARE_DEPRECATED	= 3,		// 旧 COMPARE（廃止、ロードエラー）
	RUN_MODE_VALUE_SURVEY		= 4,		// VALUE_SURVEY
	RUN_MODE_EVAL_INTERP		= 5,		// EVAL_INTERP
	RUN_MODE_OPTIM_PARAMS		= 6,		// OPTIM_PARAMS
	RUN_MODE_AREA_CHAR			= 7,		// AREA_CHAR
	RUN_MODE_ST_NBR_EVAL		= 8,		// ST_NBR_EVAL
} RunMode;

//---------------------------------------------------------------------------------------------------------------------
//	目的:	標準Runのプロセス終了状態
//---------------------------------------------------------------------------------------------------------------------
enum AMTExitCode
{
	AMT_EXIT_COMPLETE	= 0,
	AMT_EXIT_FAILED		= 1,
	AMT_EXIT_PARTIAL	= 2,
};

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	IsValidRunModeValue
// [機能]	RUN.MODE内部値が実行可能な現行モードかを判定する
// [引数]	nRunMode	: RUN_MODE_* 内部値
// [戻値]	true:実行可能 / false:廃止値または範囲外
// [備考]	RUN_MODE_PARAM_SCAN_DEPRECATED / RUN_MODE_COMPARE_DEPRECATED は欠番として保持するが実行不可
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline bool IsValidRunModeValue(int nRunMode)
{
	return (nRunMode == RUN_MODE_CONTINUOUS ||
			nRunMode == RUN_MODE_MULTI_YEAR ||
			(nRunMode >= RUN_MODE_VALUE_SURVEY && nRunMode <= RUN_MODE_ST_NBR_EVAL));
}

static inline bool IsAuxiliaryRunMode(int nRunMode)
{
	return nRunMode >= RUN_MODE_VALUE_SURVEY && nRunMode <= RUN_MODE_ST_NBR_EVAL;
}

//---------------------------------------------------------------------------------------------------------------------
//	目的:	テキスト出力ファイルインデックス（OutputContext内部）
//			VER.0.4.6.170 で #define から typedef enum へ移行（5-B-11対応）。
//			型名 TOutIdx を関数引数や変数宣言で使うと型安全性が向上する。
//			既存マクロ名 TOUT_PROV_DAY 等は enum 定数として保持し、Output.cpp内の出力スロット指定に使用。
//---------------------------------------------------------------------------------------------------------------------
typedef enum {
	TOUT_PROV_DAY			= 0,				// 日別実行時間
	TOUT_PROV_MTH			= 1,				// 月別実行時間・月別統計サマリ
	TOUT_PROV_ANL			= 2,				// 月別統計解析結果
	TOUT_PROV_HST			= 3,				// ヒストグラム
	TOUT_PROV_ANL_H			= 4,				// 月別統計解析結果（nAnalProb=3実行時）
	TOUT_PROV_HST_H			= 5,				// ヒストグラム（nAnalProb=3実行時）
	TOUT_BOUND_CEN			= 6,				// 気温境界面重心移動
	TOUT_AREA_STAT_MTH_HI	= 7,				// 月別エリア統計（T≥閾値側）
	TOUT_AREA_STAT_HR		= 8,				// 時間別エリア統計
	TOUT_AREA_STAT_MTH		= 9,				// 月別エリア統計（T<閾値側）
	TOUT_TEMP_STAT_HR		= 10,				// 時間別気温統計（平均/最低/最高/中央値）
	TOUT_TEMP_STAT_DAY		= 11,				// 日別気温統計
	TOUT_TEMP_STAT_MTH		= 12,				// 月別気温統計
	TOUT_TEMP_STAT_ALL		= 13,				// 全期間気温統計
	TOUT_AREA_LAND_PX		= 14,				// エリア別陸地ピクセル数（初期化時1回）
	TOUT_TEMP_HIST_HR		= 15,				// 時別気温ヒストグラム生データ（1℃刻み）
	TOUT_TEMP_HIST_DAY		= 16,				// 日別気温ヒストグラム生データ
	TOUT_TEMP_HIST_MTH		= 17,				// 月別気温ヒストグラム生データ
	TOUT_TEMP_HIST_ALL		= 18,				// 全期間気温ヒストグラム生データ
	TOUT_POI_CEN			= 19,				// POI別境界面重心移動
} TOutIdx;
#define	TOUT_MAX_CNT			20 					// テキストファイル出力最大（配列サイズ用に #define で保持）

//---------------------------------------------------------------------------------------------------------------------
//	目的:	実行時間計測関連の定数設定
//---------------------------------------------------------------------------------------------------------------------
#define PROC_TM_CHS							34		// 計測チャンネル数（0-33使用）
#define PROC_TM_AnalyzeDateTime				0
#define PROC_TM_Analyze1Step				1
#define PROC_TM_TemperatureInterpolation	2
// 3 は欠番（旧 PROC_TM_TemperatureSetInt16。VER.0.4.6.499 で TemperatureSetInt16 削除。番号は再利用しない）
#define PROC_TM_CalcBoundaryMaskAndCollect	4
#define PROC_TM_AreaStatics					5		// 計算のみ
#define PROC_TM_OutputThrStatHour			6		// テキスト出力のみ
#define PROC_TM_CalcProb					7		// 計算のみ
#define PROC_TM_Centroid					8		// 計算とテキスト出力
#define PROC_TM_AnayzeFlow					9
#define PROC_TM_OutputTempDistPNG			10
#define PROC_TM_OutputBoundContourPNG		11
#define PROC_TM_OutputBoundMaskGeoTIFF		12
#define PROC_TM_OutputProbText				13
#define PROC_TM_OutputProbImagePNG			14
#define PROC_TM_OutputProbImageGeoTIFF		15
#define PROC_TM_OutputAnalyzeBinary			16
#define PROC_TM_OutputGeoTIFF				17
#define PROC_TM_OutputTempStatHour			18		// 時間別気温統計出力
#define PROC_TM_OutputMergedContourPNG		19		// マージ気温等温線PNG出力
#define PROC_TM_OutputTempStatDay			20		// 日別気温統計出力
#define PROC_TM_OutputTempStatMth			21		// 月別気温統計出力
#define PROC_TM_OutputTempHistHour			22		// 時別気温ヒストグラム出力
#define PROC_TM_OutputTempHistDay			23		// 日別気温ヒストグラム出力
#define PROC_TM_OutputTempHistMth			24		// 月別気温ヒストグラム出力
#define PROC_TM_OutputTempHistAll			25		// 全期間気温ヒストグラム出力
#define PROC_TM_OutputBoundCentroid			26		// POI別境界面重心移動出力
#define PROC_TM_TemperatureGeoTIFF			27		// TemperatureGeoTIFF出力
#define PROC_TM_FlowUGeoTIFF				28		// FlowUGeoTIFF出力
#define PROC_TM_FlowVGeoTIFF				29		// FlowVGeoTIFF出力
#define PROC_TM_DivergGeoTIFF				30		// DivergGeoTIFF出力
#define PROC_TM_VorticityGeoTIFF			31		// VorticityGeoTIFF出力
#define PROC_TM_VectorGPKG					32		// VectorGPKG出力
#define PROC_TM_ChangeAltParam				33		// TemperatureInterpolation*内

//---------------------------------------------------------------------------------------------------------------------
//	目的:	構造体の定義（1byteアラインメント）
//---------------------------------------------------------------------------------------------------------------------
#pragma pack(1)
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	AMeDAS_STDT構造体：観測所のデータフォーマット
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	char			Number[5];						//	観測所番号
	char			Name1[14];						//	観測所名称（漢字）
	char			Name2[11];						//	観測所名称（カタカナ）
	char			Name3[7];						//	観測所略称（カタカナ）
	char			Latitude1[2];					//	緯度（北緯） [度]
	char			Latitude2[3];					//	緯度（北緯） [0.1分]
	char			Longitude1[3];					//	経度（東経） [度]
	char			Longitude2[3];					//	経度（東経） [0.1分]
	char			Altitude[4];					//	海抜高度 [m]
	char			res[2]; 						//	改行コード
} AMeDAS_STDT;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	AMeDAS_TMDT構造体：時別値のデータフォーマット
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	int16_t			Rain;							//	降水量 [0.1mm単位、×0.1でmm]	32767:欠測
	uint8_t			WndDirect;						//	風向 [16方位]		255:欠測
	uint8_t			WndSpeed;						//	風速 [m/s]			255:欠測
	int16_t			Sun;							//	日照時間 [0.1h] 32767:欠測
	int16_t			Temp;							//	気温 [0.1℃]		32767:欠測
} AMeDAS_TMDT;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	AMeDAS_DYDT構造体：日別値のデータフォーマット
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	int16_t			RainTotal;						//	日合計降水量 [mm]	32767:欠測
	int16_t			RainRMK;						//	降水量リマーク：0:正常値 1:推定値＆準正常値 9:欠測
	int16_t			RainMax;						//	降水量１時間最大値 [mm] 32767:欠測
	int16_t			res1;							//	予備
	int16_t			WndAvg; 						//	平均風速 [0.1m/s]	32767:欠測
	int16_t			WndRMK; 						//	風速リマーク：0:正常値 1:推定値＆準正常値 9:欠測
	int16_t			WndMax; 						//	最大風速 [m/s]	32767:欠測
	int16_t			res2;							//	予備
	int16_t			WndDirect;						//	風向 [16方位]	32767:欠測
	int16_t			TempAvg;						//	平均気温 [0.1℃]	32767:欠測
	int16_t			TempRMK;						//	気温リマーク：0:正常値 1:推定値＆準正常値 9:欠測
	int16_t			TempMax;						//	最高気温 [0.1℃]	32767:欠測
	int16_t			res3;							//	予備
	int16_t			TempMin;						//	最低気温 [0.1℃]	32767:欠測
	int16_t			res4;							//	予備
	int16_t			Sun;							//	日照時間 [0.1h] 32767:欠測
	int16_t			SunRMK; 						//	日照時間リマーク：0:正常値 1:推定値＆準正常値 9:欠測
} AMeDAS_DYDT;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	AMeDAS_DAY構造体：１日分のデータフォーマット
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	int16_t 		Size;							//	構造体サイズ（256）
	int32_t 		STNumber;						//	観測所番号
	int16_t 		STType; 						//	観測所種別：1:雨量観測所 4:４要素観測所
	int16_t 		Year;							//	年
	int16_t 		Month;							//	月
	int16_t 		Day;							//	日
	AMeDAS_TMDT 	TimeData[24];					//	時刻別データ。添字規約: TimeData[h] = 解析時刻h（0..23）のデータ
													//	（SetCalcTemp/SetCalcTempToSlot が TimeData[hour] を直接参照。
													//	  原典の1:00～24:00表記との対応付けはデータ生成側で吸収する前提）
	AMeDAS_DYDT 	DayData;						//	日別データ
	uint8_t 		res[16];						//	予備
} AMeDAS_DAY;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	年月日時の管理と繰り上がり計算（DateTime）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	int				year;							// 年
	int				month;							// 月
	int				day;							// 日
	int				hour;							// 時刻（0～23）
} DateTime;
#pragma pack()

//---------------------------------------------------------------------------------------------------------------------
//	目的:	構造体の定義
//---------------------------------------------------------------------------------------------------------------------

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	DEMデータを格納する構造体（DataDEM）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	// DEMファイル名=================================================================================
	char			szFileName[2048];				// 読み込みファイル名
	char			szTerrainFileName[2048];		// 地形補正用DEMファイル名

	// 主DEM格子情報=================================================================================
	double			dLonOrigin;						// 左上（起点）経度
	double			dResX;							// 1ピクセルあたりの経度幅
	double			dLatOrigin;						// 左上（起点）緯度
	double			dResY;							// 1ピクセルあたりの緯度幅（通常は負の値）
	int 			nWidth; 						// マトリクス横サイズ
	int 			nHeight;						// マトリクス縦サイズ

	// 主DEMデータ・確保情報・派生面==================================================================
	float*			pElevation; 					// DEM高度
	uint8_t*		pSeaMask;						// 1:陸地, 0:海
	int 			nAlignedWidth;					// 64bit境界を考慮した1行要素数
	size_t			total_allocated_pix;			// 総確保数
	float*			pCoastDist;						// 全ピクセルの海岸距離 [m]

	// 地形補正用DEM格子情報==========================================================================
	double			terrain_dLonOrigin;				// 地形補正用DEM 左上経度
	double			terrain_dResX;					// 地形補正用DEM 経度幅
	double			terrain_dLatOrigin;				// 地形補正用DEM 左上緯度
	double			terrain_dResY;					// 地形補正用DEM 緯度幅
	int 			terrain_nWidth;					// 地形補正用DEM 横サイズ
	int 			terrain_nHeight;				// 地形補正用DEM 縦サイズ
	int 			terrain_nAlignedWidth;			// 地形補正用DEM 64byte境界幅
	size_t			terrain_total_allocated_pix;	// 地形補正用DEM 総確保数

	// 地形補正用DEMデータ============================================================================
	float*			pTerrainElevation;				// 地形補正用DEM高度
	uint8_t*		pTerrainMask;					// 地形補正用DEM 1:有効, 0:NoData
} DataDEM;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	AMeDAS情報を保持する構造体（DataAMeDAS、1か月分の観測所データと観測データ）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	int 			count;							// 観測所数
	char			szPath[2048];					// 読込パスのルート
	int 			year;							// 年
	int 			month;							// 月
	int 			Days;							// 日数
	int 			alignedNum; 					// アライメント数
	int32_t*		numbers;						// 観測所番号
	float*			lats;							// 緯度(degree)
	float*			lons;							// 経度(degree)
	float*			alts;							// 海抜(meter)
	int32_t*		pixX;							// マトリクス内座標X
	int32_t*		pixY;							// マトリクス内座標Y
	AMeDAS_DAY* 	DT; 							// 観測データ（観測点×日のフラット配列、[si*Days + day]でアクセス）
	float*			fTemps; 						// 解析用気温配列（観測所順）＝ pfTempsArr[0] エイリアス
	float*			pTerrainFeature;				// 地形補正特徴量 [alignedNum]（center - p10_alt）
	// 複数時刻並列補間用気温バッファ（LoadAMeDAS で確保、nParallelSlices × alignedNum）
	float*			pfTempsPool;					// 全スロット連続確保バッファ
	float*			pfTempsArr[SHTEMP_SLOTS_MAX];	// スロット別ポインタ（[0]=fTemps）
	char			(*szKNames)[16];				// 観測点漢字名（Shift-JIS、LoadAMeDASで確保）[count]×[16]
} DataAMeDAS;

struct EvalStation
{
	int		si;
	float	fObs;
	int		px, py;
	size_t	fullIdx;
};

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	エリア定義（AreaDef）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	char			szName[AREA_NAME_LEN];			// エリア名
	int				nType;							// 0:矩形指定, 1:SHPポリゴン指定
	// 矩形指定（nType==0）
	float			lat_s;							// 緯度南端 [degree]
	float			lat_n;							// 緯度北端 [degree]
	float			lon_w;							// 経度西端 [degree]
	float			lon_e;							// 経度東端 [degree]
	// SHPポリゴン指定（nType==1）
	char			szShpPath[512];					// SHPファイルパス
	char			szFieldName[64];				// フィールド名（例: "N03_007"）
	char			szFieldValue[256];				// 値指定: 単値"13100" / 範囲"01000-01999" / 複数"[13101,13102]"（範囲も可）
} AreaDef;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	POI定義（LocPoint）
//			特定地点の緯経度とグリッドピクセル座標を保持する
//			ConfigCore側は設定値を保持し、ピクセル座標はInitAnal()でDataAnal側へ解決
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	char	szName[POI_NAME_LEN];					// 地点名
	double	dLat;									// 緯度 [degree]
	double	dLon;									// 経度 [degree]
	int		nPx;									// ピクセルX（DataAnal側の解決済みPOIで使用、グリッド外=-1）
	int		nPy;									// ピクセルY（DataAnal側の解決済みPOIで使用、グリッド外=-1）
} LocPoint;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	エリア別月次統計（AreaMonthStat）
//			月末にTSVへ書き出し後リセット
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	// T<閾値 側（lo）
	uint32_t		exist_h[THR_DEF_MAX];			// 境界点が1点以上存在したステップ数（boundCntベース）
	uint64_t		area_sum[THR_DEF_MAX];			// T<thr ピクセル数の月積算
	uint32_t		area_max[THR_DEF_MAX];			// T<thr 最大ピクセル数
	uint32_t		vanish[THR_DEF_MAX]; 			// lo側 存在→消滅回数
	uint32_t		appear[THR_DEF_MAX]; 			// lo側 消滅→出現回数
	uint16_t		prev_exist_bits;				// lo側 前ステップ存在ビット（VANISH/APPEAR検出用）
	// T≥閾値 側（hi）
	uint32_t		exist_h_hi[THR_DEF_MAX];		// T≥thr ピクセルが1点以上存在したステップ数
	uint64_t		area_sum_hi[THR_DEF_MAX];		// T≥thr ピクセル数の月積算
	uint32_t		area_max_hi[THR_DEF_MAX];		// T≥thr 最大ピクセル数
	uint32_t		vanish_hi[THR_DEF_MAX];			// hi側 存在→消滅回数
	uint32_t		appear_hi[THR_DEF_MAX];			// hi側 消滅→出現回数
	uint16_t		prev_exist_bits_hi;				// hi側 前ステップ存在ビット
	uint32_t		nSteps;							// ステップ数（平均面積計算用）
} AreaMonthStat;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	補間設定パラメータ（InterpConfig）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	InterpMethod	method; 						// INTERP_*
	float			idw_power;						// IDW: べき乗値（デフォルト1.5）
	float			rbf_sigma;						// RBF: バンド幅[m]（デフォルト80000）
	float			barnes_kappa;					// Barnes: 収束パラメータ（CalcInterpParamsで自動計算）
	float			barnes_kappa_fac;				// Barnes: kappa = d_nn² × この値（デフォルト2.0、文献値5.052）
	float			barnes_gamma;					// Barnes: スキャン間収縮率（デフォルト0.3）
	float			coast_L;						// 海岸距離補正スケール実効値[m]（ConfigCore.interp.fCoastL由来、評価時は一時上書き）
	float			tps_lambda;						// 正則化パラメータ（0で完全補間、大きいほど滑らか）
} InterpConfig;

//---------------------------------------------------------------------------------------------------------------------
//	目的:	近傍点テーブルの定数
//---------------------------------------------------------------------------------------------------------------------
#define NBR_MAX							16			// 1ピクセルあたりの最大近傍観測点数（AVX-512レーン幅と一致）
#define COAST_U16_SCALE					10.0f		// 海岸距離uint16化スケール [m/unit]（max=655350m）
#define ALTW_I16_SCALE					500.0f		// pNbrAltW int16化スケール [unit/°C]（0.002°C精度）
#define ALTDIFF_I16_SCALE				5.0f		// pNbrAltDiff int16化スケール [unit/m]（0.2m精度）
#define W_U16_SCALE						10000.0f	// pNbrW uint16化スケール [unit]（0.0001精度）
#define TERRAIN_FEATURE_RADIUS_M		2000.0f		// 地形補正特徴量算出半径 [m]
#define TERRAIN_FEATURE_SAMPLE_STEP		2			// 地形補正特徴量算出サンプリング間隔 [px]

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	計算用情報（DataAnal）
//
//	等温線境界マスクの設計:
//		mBoundPacked[SHTEMP_SLOTS_MAX]: uint16_t ビットパック
//			bit c = 閾値 nvThresholds[c] の境界（0=境界なし, 1=境界あり）
//			c が nCntThresholds 以上のビットは常に0
//			WriteGRD.h の HSS_GRD_TYPE_B16 チャンネルとして出力
//		CalcBoundaryMaskOnly()/CalcBoundaryMaskAndCollect() が TemperatureInterpolation() 完了後に更新する
//		RotateTimeSlice() でリングバッファとして管理（mShtTempと同期）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// インラインヘルパ（GetTimeBand/IsMultiBatchBoundary/GetLapseRate）が定義前に ConfigCore_t を参照するための前方宣言（pCFG は VER.0.4.6.413 廃止）
struct ConfigCore_t;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [構造体] NbrTable: 近傍点 SoA テーブル + AltW キャッシュ + 補間手法状態（DataAnal 機能別分割 Phase 6）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	// 近傍点テーブル（SoA構造、BuildNbrTable()で月1回構築）========================================
	//	 インデックス規則: base = landIdx * NBR_MAX
	uint8_t*		pNbrN;							// 有効近傍点数 		 [nLandCount]
	uint16_t*		pNbrIdx;						// 観測点インデックス	 [nLandCount * NBR_MAX]
	float*			pNbrD2;							// 距離² [m²]			 [nLandCount * NBR_MAX]
	float*			pLandLapse;						// 全補間手法共通の陸地ピクセル別lapse [°C/m] [nLandCount]。通常は必須、確保失敗時のみnullptr
	// nNbrFloatMode: 0=全整数, 1=SRCのみfloat(bit0), 2=Wのみfloat(bit1), 3=全float
	int				nNbrFloatMode;					// pNbr*型切り替えステート（CFG.exec.nNbrFloatModeから設定）
	// Src int版（NBR_MODE_SRC_FLOAT=0）
	int16_t*		pNbrAltDiff;					// 標高差(px_alt-stn_alt)[×ALTDIFF_I16_SCALE, int16] [nLandCount * NBR_MAX]
	uint16_t*		pNbrCoastPx;					// ピクセル海岸距離 [×COAST_U16_SCALE m] [nLandCount]
	uint16_t*		pNbrCoastStn;					// 観測点海岸距離 [×COAST_U16_SCALE m] [nLandCount * NBR_MAX]
	// Src float版（NBR_MODE_SRC_FLOAT=1）
	float*			pNbrAltDiffF;					// 標高差(px_alt-stn_alt)[m, float]  [nLandCount * NBR_MAX]
	float*			pNbrCoastPxF;					// ピクセル海岸距離 [m, float]       [nLandCount]
	float*			pNbrCoastStnF;					// 観測点海岸距離 [m, float]         [nLandCount * NBR_MAX]
	// W int版（NBR_MODE_W_FLOAT=0）
	uint16_t*		pNbrW;							// 重み（CalcWeight×CoastFactor）[×W_U16_SCALE, uint16]	[nLandCount * NBR_MAX]
	int16_t*		pNbrAltW;						// lapse_rate×altDiff [×ALTW_I16_SCALE, int16]	[nLandCount * NBR_MAX]
	// W float版（NBR_MODE_W_FLOAT=1）
	float*			pNbrWF;							// 重み（CalcWeight×CoastFactor）[float]   [nLandCount * NBR_MAX]
	float*			pNbrAltWF;						// lapse_rate×altDiff [float]              [nLandCount * NBR_MAX]
	// AltW キャッシュ
	int				nAltWCache;						// 高度補正重みの時刻帯キャッシュ（0:無効、1:有効）
	int				nAltWCacheBands;				// pNbrAltW/pNbrAltWFキャッシュ面数（既存面を含む）
	int				nAltWCacheHourBand[24];			// hour -> cache band
	int				nAltWCacheLapseBand[8];			// cache band -> lapse band
	int				nAltWCacheTerrainBand[8];		// cache band -> terrain band
	int16_t*		pNbrAltWCache;					// pNbrAltW追加キャッシュ [band1..][nLandCount*NBR_MAX]
	int16_t*		pCurNbrAltW;					// 現在時刻で参照するpNbrAltW面。未確保時はnullptr可、参照側でpNbrAltWへfallback
	float*			pNbrAltWFCache;					// pNbrAltWF追加キャッシュ [band1..][nLandCount*NBR_MAX]
	float*			pCurNbrAltWF;					// 現在時刻で参照するpNbrAltWF面。未確保時はnullptr可、参照側でpNbrAltWFへfallback
	int				nCurAltWCacheBand;				// 現在参照中のpNbrAltW/pNbrAltWFキャッシュ面
	InterpMethod	nPreMethod;						// 前回の補間手法（手法変更検出用、INTERP_UNKNOWN=未設定）
} NbrTable;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [構造体] TempStats: 気温統計（時/日/月/全期間）+ ヒストグラム
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	// 時間別気温統計（nAnalAreaStat>0 時のみ有効、1ステップ毎にCalcBoundaryMaskAndCollectで集計）==
	float			fTempMin [OBTAIN_AREA];			// 最低気温 [全域+各エリア]
	float			fTempMax [OBTAIN_AREA];			// 最高気温
	double			dTempSum [OBTAIN_AREA];			// 合計（平均算出用）
	int				nTempCnt [OBTAIN_AREA];			// 有効ピクセル数
	// 日別気温統計（通常はFinalizeTempStatStep、Multiは一括集計で累積。ResetTempStatDayでリセット）
	float			fTempMinDay[OBTAIN_AREA];		// 最低気温
	float			fTempMaxDay[OBTAIN_AREA];		// 最高気温
	double			dTempSumDay[OBTAIN_AREA];		// 合計
	int64_t			nTempCntDay[OBTAIN_AREA];		// 有効ピクセル数
	// 月別気温統計（通常はFinalizeTempStatStep、Multiは一括集計で累積。ResetTempStatMonthでリセット）
	float			fTempMinMth[OBTAIN_AREA];		// 最低気温
	float			fTempMaxMth[OBTAIN_AREA];		// 最高気温
	double			dTempSumMth[OBTAIN_AREA];		// 合計
	int64_t			nTempCntMth[OBTAIN_AREA];		// 有効ピクセル数
	// 全期間気温統計（通常はFinalizeTempStatStep、Multiは一括集計で累積。期間終了時まで保持）
	float			fTempMinAll[OBTAIN_AREA];		// 最低気温
	float			fTempMaxAll[OBTAIN_AREA];		// 最高気温
	double			dTempSumAll[OBTAIN_AREA];		// 合計
	int64_t			nTempCntAll[OBTAIN_AREA];		// 有効ピクセル数
	// 気温ヒストグラム=============================================================================
	alignas(64) uint32_t	aTempHistBuf[OBTAIN_AREA * TEMP_HIST_BINS];	// pTempHistBuf固定バッファ
	uint32_t*		pTempHistBuf;					// [OBTAIN_AREA × TEMP_HIST_BINS] 時別ヒストグラム 0.1℃精度（中央値導出用）
	uint32_t*		pTHistHourBuf;					// [OBTAIN_AREA × THIST_BINS] 時別ヒストグラム 0.5℃精度（出力用・毎ステップリセット）
	uint64_t*		pTHistDayBuf;					// [OBTAIN_AREA × THIST_BINS] 日別累積ヒストグラム（64bit件数）
	uint64_t*		pTHistMthBuf;					// [OBTAIN_AREA × THIST_BINS] 月別累積ヒストグラム（64bit件数）
	uint64_t*		pTHistAllBuf;					// [OBTAIN_AREA × THIST_BINS] 全期間累積ヒストグラム（64bit件数）
} TempStats;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [構造体] ProbMap: 閾値確率マップ集計（nAnalProb>0 時のみ使用）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	// 確率マップ集計
	//	 インデックス規則: [pixel * nCntThresholds + threshold]（pixel-majorレイアウト）
	//	 nAnalProb=1: 閾値以下のみ（pCountsA/pCountsM）
	//	 nAnalProb=2: 閾値以上のみ（pCountsA/pCountsMをhi用途で兼用）
	//	 nAnalProb=3: 以下/以上の両方（pCountsA/pCountsMはlo。hiは画素ごとの有効回数pValidA/pValidMから引いて求める）
	uint32_t*		pCountsA;						// 全期間カウント(lo)      PROB_ANNUAL=1時のみ確保。未確保nullptrは正常
	uint32_t		nValidA;						// 全期間有効ステップ数
	uint16_t*		pCountsM;						// 月次カウント(lo)。nAnalProb==0では未確保nullptrが正常
	uint32_t		nValidM;						// 月次有効ステップ数
	uint32_t*		pValidA;						// 画素別の全期間有効回数 [total_allocated_pix] nAnalProb=3かつPROB_ANNUAL=1時のみ。未確保nullptrは正常
	uint16_t*		pValidM;						// 画素別の月次有効回数 [total_allocated_pix]   nAnalProb=3時のみ。未確保nullptrは正常
	uint64_t		nTotalSteps;					// 累積ステップ数
	uint32_t		nvLandCount[OBTAIN_AREA];		// 陸地点数（0:全エリア、1～17:エリアINDEX+1）
	// 月別統計値（ProvInitMonth()で初期化）========================================================
	float			fmAvg[OBTAIN_AREA][THR_DEF_MAX];				// 平均値
	float			fmMax[OBTAIN_AREA][THR_DEF_MAX];				// 最大値
	double			fmSum[OBTAIN_AREA][THR_DEF_MAX];				// 合計値
	int				nmSumCnt[OBTAIN_AREA][THR_DEF_MAX];				// 合計値カウント
	uint32_t		nmOvrCnt[OBTAIN_AREA][THR_DEF_MAX];				// 0より大きいカウント
	uint32_t		nmHistCnt[OBTAIN_AREA][THR_DEF_MAX];			// ヒストグラムカウント値
	uint32_t		ntHist[OBTAIN_AREA][THR_DEF_MAX][HIST_BINS];	// ヒストグラム件数
} ProbMap;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [構造体] AreaStats: エリア統計集計（マスク・月次バッファ・スレッドローカルプール・POI）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	// エリアマスク・月次集計
	uint32_t*		pAreaMask;										// エリアマスク[total_allocated_pix]（bit[a]=1→エリアa所属、最大32エリア）
	uint8_t			fgAreaMaskInitialized;							// エリアマスク初期化済フラグ（0:未, 1:初回完了, 2:初期化出力済）
	AreaMonthStat	vAreaStat[OBTAIN_AREA];							// 月次統計バッファ、[AREA_DEF_MAX]=全域
	uint32_t		nAreaLandPx[OBTAIN_AREA];						// エリア別陸地ピクセル数、[AREA_DEF_MAX]=全域陸px数
	uint32_t*		pHourlyBuf; 									// 閾値時別統計 [HOURLY_BUF_MAX×HOURLY_COLS_MAX]
	int 			nHourlySteps;									// 蓄積ステップ数
	int				nHourlyCapacity;								// 現月の蓄積上限（DaysOfMonth(y,m)×24、VER.0.4.6.171、1-6対応）
	// InterpolationMain用スレッドローカルヒストグラムプール（ヒープフラグメンテーション防止）
	uint32_t*		pTlHistPool;									// [nTlHistThreads × (nAreas+1) × TEMP_HIST_BINS]
	int				nTlHistThreads;									// 確保時のスレッド数
	int				nTlHistAreas;									// 確保時のnAreas
	// InterpolationMain→CalcAreaStat間のareaCnt受け渡しバッファ
	alignas(64) uint32_t	aAreaCntBuf[OBTAIN_AREA * THR_DEF_MAX];	// pAreaCntBuf固定バッファ
	uint32_t*		pAreaCntBuf;									// [OBTAIN_AREA × THR_DEF_MAX]
	// POI別境界面重心追跡用ワークバッファ
	int				nPOIs;											// 解決済みPOI数
	LocPoint		poiDefs[POI_MAX];								// 解決済みPOI定義（nPx/nPyはDEMグリッド座標）
	uint16_t*		pPoiVisit;										// BFS訪問済みマーク [total_allocated_pix]（bit c=閾値c）
} AreaStats;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [構造体] MultiPool: CalcBoundaryMaskAndCollectMulti 用並列プール + マルチスライス状態機械
//
// VER.0.4.6.167 (8-12対応): バッチ管理状態 (nBatchNext / batchSlots[] / nBatchN) と
//	状態遷移メソッド (IsActive / SubStep / Reset / Activate / Advance / Deactivate) を追加。
//	従来 RunOneMonth のローカル変数 `multiBatchNext` と AN.multi.nMultiSubStep 直接操作で
//	散在していたバッチ状態を集約。
//	pPool 等の生バッファは引き続き直接アクセス（プール参照側の書き換え範囲を抑制するため）。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct MultiPool_t {
	// 並列プール群（CalcBoundaryMaskAndCollectMulti 用）
	uint32_t*		pMultiTlHistPool;				// [N × nThr × (nAreas+1) × TEMP_HIST_BINS]
	uint32_t*		pMultiTempHistPool;				// [N × OBTAIN_AREA × TEMP_HIST_BINS]
	uint32_t*		pMultiTHistHourPool;			// [N × OBTAIN_AREA × THIST_BINS]
	uint32_t*		pMultiAreaCntPool;				// [N × OBTAIN_AREA × 16]
	float*			pMultiTempMinPool;				// [N × OBTAIN_AREA] 時別最低気温
	float*			pMultiTempMaxPool;				// [N × OBTAIN_AREA] 時別最高気温
	double*			pMultiTempSumPool;				// [N × OBTAIN_AREA] 時別合計
	int*			pMultiTempCntPool;				// [N × OBTAIN_AREA] 時別ピクセル数
	int				nMultiParallelSlices;			// 確保時のN
	// マルチスライス状態機械（VER.0.4.6.167、8-12対応）---------------------------------------------
	int				nMultiSubStep;					// >=0: アクティブサブステップ番号; -1: 非アクティブ
	int				nBatchNext;						// 次にバッチ処理を開始すべき step 番号
	int				batchSlots[SHTEMP_SLOTS_MAX];	// 現バッチで使用する mShtTemp/mBoundPacked のスロット番号
	int				nBatchN;						// 現バッチ実サイズ（1..nParallelSlices）
	int				nBatchPos;						// 現バッチ内の位置（0=先頭、-1=複数時刻並列処理ではない）。集計の有無によらず更新
	// エリア統計用（CalcBoundaryMaskAndCollectMulti で集計し、CalcAreaStat で使う）-----------------
	bool			bAreaBitsReady;					// 現バッチの下2つが有効か
	uint16_t		aBoundBits[SHTEMP_SLOTS_MAX][OBTAIN_AREA];	// 時刻×エリア別: 境界がある閾値のビット
	uint32_t		aMissCnt[SHTEMP_SLOTS_MAX][OBTAIN_AREA];	// 時刻×エリア別: 欠測ピクセル数

	// 状態アクセサ・遷移メソッド（C++ inline。C互換POD構造は保持）------------------------------
	inline bool IsActive()    const { return nMultiSubStep >= 0; }
	inline int  SubStep()     const { return nMultiSubStep; }
	inline void Reset()             { nMultiSubStep = -1; nBatchNext = 0; nBatchN = 0; nBatchPos = -1; bAreaBitsReady = false; }
	inline void Activate()          { nMultiSubStep = 0; }
	inline void Advance()           { nMultiSubStep++; }
	inline void Deactivate()        { nMultiSubStep = -1; }
} MultiPool;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [構造体] LapseState: lapse推定・時刻帯カーソルの実行時状態（DataAnal から分離、神構造体分割フェーズ4）
//			設定値ではなく実行中に更新される現在/前回の時刻帯インデックスと推定lapseを集約する。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	int				nCurHour;						// 現在の時刻（0-23、lapse推定モード用）
	int				nPrevHour;						// 前回の時刻（EST_MODE=2の帯変化検出用）
	int				nCurTimeBand;					// 現在の時刻帯インデックス
	int				nPrevTimeBand;					// 前回の時刻帯インデックス（帯変化検出用）
	int				nCurTerrainBand;				// 現在の地形補正時刻帯インデックス
	int				nPrevTerrainBand;				// 前回の地形補正時刻帯インデックス
	int				nLapseEstMonthValid;			// 月別推定lapse有効フラグ
	float			fLapseEstMonth;					// 月別推定lapse [℃/m]
	uint8_t			nLapseEstHourValid[24];			// 時刻別推定lapse有効フラグ
	float			fLapseEstHour[24];				// 時刻別推定lapse [℃/m]
} LapseState;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [構造体] PixCtxParam: 近傍点探索パラメータ（InitAnal で既定値設定、BuildNbrTable で参照、11-2-1で DataAnal から分離）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	int				min_station;					// 最小観測点数（可能な限り）、デフォルト16
	float			radius_init;					// 探索半径初期値[m]、デフォルト2000m(2km)
	float			radius_max;						// 探索半径最大値[m]、デフォルト250000m(250km)
	float			extent_range;					// 探索半径拡大閾値半径[m]、デフォルト30000m(30km)
	float			extent_step1;					// 探索半径拡大ステップ（extent_range未満）[m]、デフォルト2000m(2km)
	float			extent_step2;					// 探索半径拡大ステップ（extent_range以上）[m]、デフォルト10000m(10km)
	int 			extent_min_station;				// 探索半径拡大時の最小近傍点数、デフォルト16
} PixCtxParam;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [構造体] TpsWork: TPS（Thin Plate Spline）補間の作業領域（CalcTPSCoeff/InterpolationTPS、11-2-1で DataAnal から分離）
//			※ 正則化パラメータ tps_lambda は InterpConfig 側（AN.interp.tps_lambda）。本構造体には含めない。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	double* 		w;								// 重み係数 [count]
	double 			a[3];							// アフィン係数 [a0, a1, a2]
	double* 		stLon;							// 観測点経度（メートル換算）[alignedNum]
	double*			stLat;							// 観測点緯度（メートル換算）[alignedNum]
	bool			valid;							// 係数計算済みフラグ
	int				n;								// CalcTPSCoeffで使用した有効観測点数
	int				nCapacity;						// w/stLon/stLatの確保要素数（月替わりの観測点増加で不足したら再確保）
} TpsWork;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [構造体] RingBuffer: 気温int16リングバッファ + 等温線境界マスク + スロット管理（11-2-1で DataAnal から分離）
//			idx_order[0]=書込先(最新)、idx_order[1]=1ステップ前(t0)。mShtTemp/mBoundPacked は同一 idx_order で管理。
//			RotateTimeSlice() でローテート。pShtTempPool は mShtTemp 全スロットの連続確保元。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	int16_t*		pShtTempPool;					// mShtTemp全スロット連続確保バッファ（nShtTempSlots面分）
	int16_t*		mShtTemp[SHTEMP_SLOTS_MAX];		// [timeSlice][total_allocated_pix]
	int				idx_order[SHTEMP_SLOTS_MAX];	// 格納時系列順（[0]=最新書込先, [1]=1ステップ前t0）
	uint16_t*		mBoundPacked[SHTEMP_SLOTS_MAX];	// bit c = 閾値c の境界マスク。WriteGRD.h HSS_GRD_TYPE_B16 として出力
	int16_t			nvThresholdsScaled[THR_DEF_MAX];// 閾値リスト（CFG.threshold.nvThresholds[] から SyncThresholdsScaled() で生成する派生値。HSS_GRD_FAC_TEMP倍、SIMD内ループ用）
	int				nParallelSlices;				// 補間並列時刻数（1=逐次、CFG.exec.nParallelSlicesから設定、SHTEMP_SLOTS_MAX-1へクランプ済）
	int				nShtTempSlots;					// 実行時スロット数（= nParallelSlices + 1）
} RingBuffer;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [構造体] DataAnal: 計算用情報（機能別サブ構造体に分割、VER.0.4.6.157／lapse は LapseState へ分離）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	// 設定由来の実効値・実行時状態=================================================================
	// VER.0.4.6.413: pCFG（ConfigCore* 二重参照）を廃止。設定は全関数が引数 ConfigCore で受け取る。
	// 設定値（lapse_*, terrain_*, areaDefs[] 等）は AN 側に複製せず、呼出側から CFG を引き回す。
	PixCtxParam		pixctx;							// 近傍点探索パラメータ（PixCtxParamへ分離、11-2-1）
	// lapse_*/terrain_* 設定値は引数 ConfigCore 経由で参照（pCFG 廃止、VER.0.4.6.413）
	LapseState		lapse;							// lapse推定・時刻帯カーソルの実行時状態（LapseStateへ分離）
	InterpConfig	interp;							// 補間計算用の実効値・キャッシュ（正本は引数ConfigCore、評価時は一時上書きあり）
	// 手法固有ワーク（TpsWorkへ分離、11-2-1）=====================================================
	TpsWork			tps;							// TPS補間の作業領域（w/a/stLon/stLat/valid/n）
	// 陸地圧縮インデックス（トップレベル維持、P2-4方針）===========================================
	// 現メンバ数では GridIndex 等へ束ねず、landIdx/fullIdx 対応をここで明示する。
	int 			nLandCount;						// 陸地ピクセル数（landIdxの有効範囲）
	uint32_t*		pLandToFull;					// landIdx -> fullIdx 変換表（uint32_t化で280MB→140MB）
	float*			pTerrainFeatureLand;			// 陸地ピクセル別地形補正特徴量 [landIdx]。TERRAIN_CORR無効/確保失敗時はnullptr正常
	int*			pLandIdxMap;					// fullIdx -> landIdx 変換表。海域/解析対象外は-1
	// 主要機能別サブ構造体（Phase 6 で分割）=======================================================
	NbrTable		nbr;							// 近傍点 SoA テーブル + AltW キャッシュ + 補間手法状態
	// 補間結果一時面（トップレベル維持、P2-4方針）=================================================
	float*			pAnalTemp;						// Barnes2Pass/TPS用float一時面。通常Barnes等ではringへ直接格納するためnullptr正常
	// 主要機能別サブ構造体（リング/集計/確率/統計）================================================
	// 気温int16リングバッファ + 等温線境界マスク + スロット管理（RingBufferへ分離、11-2-1）=========
	// 閾値数 nCntThresholds は引数 ConfigCore.nCntThresholds で参照（pCFG 廃止、VER.0.4.6.413）
	RingBuffer		ring;							// 旧 pShtTempPool/mShtTemp/idx_order/mBoundPacked/nvThresholds(→Scaled)/nParallelSlices/nShtTempSlots
	AreaStats		area;							// エリアマスク + 月次集計 + スレッドローカルプール + POI
	ProbMap			prob;							// 確率マップ + 月別統計値
	TempStats		stats;							// 気温統計（時/日/月/全期間）+ ヒストグラム
	MultiPool		multi;							// CalcBoundaryMaskAndCollectMulti 用並列プール

	// 完了フラグ（トップレベル維持、P2-4方針）=====================================================
	int				nFgFlow;						// ベクトル解析済みフラグ。出力側は1以上になった後だけDataFlow面を参照
} DataAnal;

// nNbrFloatModeビット定数
#define NBR_MODE_SRC_FLOAT	1						// bit0: AltDiff/CoastPx/CoastStn をfloat使用
#define NBR_MODE_W_FLOAT	2						// bit1: pNbrW/pNbrAltW をfloat使用
#define ST_NBR_DUMP_MAX		24						// 観測点近傍ダンプ日時指定数

// pNbr*読み取りヘルパー（nNbrFloatModeによりfloat/int版を自動選択）================================
inline float NbrGetCoastPx (const DataAnal&  AN, int i)
	{ return (AN.nbr.nNbrFloatMode & NBR_MODE_SRC_FLOAT) ? AN.nbr.pNbrCoastPxF [i]        : (float)AN.nbr.pNbrCoastPx [i]        * COAST_U16_SCALE; }
inline float NbrGetCoastStn(const DataAnal&  AN, int base, int k)
	{ return (AN.nbr.nNbrFloatMode & NBR_MODE_SRC_FLOAT) ? AN.nbr.pNbrCoastStnF[base + k] : (float)AN.nbr.pNbrCoastStn[base + k] * COAST_U16_SCALE; }
inline float NbrGetAltDiff (const DataAnal&  AN, int base, int k)
	{ return (AN.nbr.nNbrFloatMode & NBR_MODE_SRC_FLOAT) ? AN.nbr.pNbrAltDiffF [base + k] : (float)AN.nbr.pNbrAltDiff [base + k] * (1.0f / ALTDIFF_I16_SCALE); }

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	ベクトル解析計算用情報（DataFlow）
//	出力: 	pFlowU[全ピクセル], pFlowV[全ピクセル]
//			単位: pixel/step （ピクセル/時間ステップ）
//			物理速度換算: u[m/s] = pFlowU × dx_m / dt_s
//						dx_m = dResX * 91000 [m]（北緯35度付近）
//						dy_m = |dResY| * 111000 [m]
//						dt_s = 3600 [s]（1時間ステップの場合）
//			海・外周はNaN
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	float*			pFlowU; 					// 経度方向速度 [pixel/step]
	float*			pFlowV; 					// 緯度方向速度 [pixel/step]
	float*			pMagnitude; 				// |∇T|
	float*			pDiverg;					// 発散: ∂u/∂x + ∂v/∂y
	float*			pVorticity; 				// 渦度: ∂v/∂x - ∂u/∂y
	// 【流用注意】CalcHornSchunckFlow 実行中は pMagnitude/pDiverg/pVorticity を Ix/Iy/It 作業面として流用する。
	// 関数が正常終了し AN.nFgFlow=1 になった後だけ、これら3面を出力値として参照してよい。
	// 途中参照禁止と最終復元を前提にした省メモリ設計（CCレビューP3-1）。
} DataFlow;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	共通解析条件設定構造体（ConfigCore）サブ構造体群
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	char		szType[32];						// 実行タイプ識別文字列（例: "main"）
} ConfigMeta;

typedef struct {
	char		szDemPath[512];					// DEMデータのフルパス
	char		szTerrainDemPath[512];			// 地形特徴量抽出用DEMデータのフルパス（ST_NBR_EVAL後段用）
	char		szResultPath[512];				// 解析結果格納先パス（末尾「\」）
	char		szFileKey[64];					// GeoTIFF、バイナリデータファイル名プレフィックス
	char		szStatFileKey[64];				// 静的分析結果、ログファイル名プレフィックス
	char		szAMeDASPath[512];				// AMeDASデータ格納先パス（末尾「\」）
} ConfigPath;

typedef struct {
	int			nParallelSlices;				// 補間並列時刻数（1=逐次、2以上で複数時刻同時処理）
	int			nNbrFloatMode;					// pNbr*精度ステート（0=全整数, 1=SRCのみfloat, 2=Wのみfloat, 3=全float）
	int			nAltWCache;						// 高度補正重みの時刻帯キャッシュ（0:無効、1:有効）
} ConfigExec;

typedef struct {
	int			nAnalProb;						// 閾値気温確率分析(0:無効、1:閾値以下、2:閾値以上、3:両方）
	int			nAnalCentroid;					// 気温境界面重心分析（0:無効、1:有効）
	int			nAnalAreaStat;					// エリア統計分析（0:無効、1:有効）
	int			nAnalAreaHist;					// エリアヒストグラム分析（0:無効、1:有効）
	int			nAnalOptFlow;					// オプティカルフロー（0:なし、1：勾配法ベクトル解、2:Horn-Schunck法）
	int			nProbAnnual;					// 確率分析の全期間バッファ確保（0=無効/省メモリ、1=有効）
} ConfigAnalysis;

typedef struct {
	int			nInterpMethod;					// 気温補間方法
	float		fCoastL;						// 海岸減衰スケール設定正本[m]（InterpConfig.coast_Lへ実効値としてコピー）
	float		fIdwPower;						// IDW/Shepard 距離減衰指数
	float		fRbfSigma;						// RBF バンド幅 [m]
	float		fBarnesKappaFac;				// Barnes: kappa = d_nn² × この値
	float		fBarnesGamma;					// Barnes2Pass: スキャン間収縮率
} ConfigInterpSettings;

typedef struct {
	int			nOutLog_Debug;					// デバッグレベルの出力（0:無効、1:有効）
	int			nOutLog_Comment;				// コメントレベルの出力（0:無効、1:有効）
	int			nOutLog_Time;					// 実行時間表示（0:無効、1:有効）
	int			nOutLog_KeyTime;				// キー項目実行時間表示（0:無効、1:有効）
	int			nOutLog_StDat;					// 観測点別気温ログNetCDF出力（0:無効、1:有効）
	int			nStNbrDumpCount;				// 観測点近傍ダンプ日時数
	int64_t		nStNbrDumpDT[ST_NBR_DUMP_MAX];	// 観測点近傍ダンプ日時（yyyymmddhh）
} ConfigOutputLog;

typedef struct {
	int			nOutGPKG_Flow;					// フロー解析結果（Vector）出力（0:無効、1:有効）
	int			nCfgGPKG_Thinning;	 			// GPKG時間間引き率
	int			nCfgGPKG_ThinningXY; 			// GPKG空間間引き率
} ConfigOutputGPKG;

typedef struct {
	int			nOutGeoTIFF_Base;				// 陸マスクなど確認用（0:無効、1:有効）
	int			nOutGeoTIFF_Temp;				// 気温解析結果GeoTIFF（0:無効、1:有効）
	int			nOutGeoTIFF_Flow;				// フロー解析結果GeoTIFF（0:無効、1:有効）
	int			nOutGeoTIFF_Prob;				// 気温閾値確率分析結果GeoTIFF出力（0:無効、1:有効）
	int			nOutGeoTIFF_Cont;				// 気温境界面マスクGeoTIFF出力（0:無効、1:有効）
	int			nCfgGeoTIFF_Thinning;			// GeoTIFF時間間引きステップ
	int			nCfgGeoTIFF_ThinningXY;			// GeoTIFF空間間引き率
} ConfigOutputGeoTIFF;

typedef struct {
	int			nOutPNG_Temp;					// 気温補間PNG出力（0:無効、1:気温PNGと等温線PNGを別出力、2:気温+等温線マージ出力）
	int			nCfgPNG_TempMin;				// 気温補間PNG画像最低気温
	int			nCfgPNG_TempMax;				// 気温補間PNG画像最高気温
	int			nOutPNG_Prob;					// 気温閾値確率分析結果画像出力
	int			nOutPNG_Cont;					// 等温線PNG出力（0:無効、1:有効、nOutPNG_Temp==1時のみ有効）
	int			nCfgPNG_UseSIMD;				// PNG出力のSIMD使用（0:非SIMD、1:SIMD、VER.0.4.6.174、2-5対応）
	int			nCfgPNG_Engine;					// PNG出力エンジン（0:libpng、1:並列zlib）
} ConfigOutputPNG;

typedef struct {
	int			nGrdChNum;						// GRD出力チャンネル数
	char		szGrdChTags[GRD_CH_TAGS_MAX][GRD_CH_TAGNAME_LEN];
	int			nOutGRD; 						// GRDバイナリ出力（0:無効、1:有効）
	int			nCfgGRD_Thinning;				// GRD時間間引きステップ
} ConfigOutputGRD;

typedef struct {
	int			nTempStatOutHour;				// 気温統計hourly出力（0:無効、1:TXT、2:NC、3:TXT+NC）
	int			nTempStatOutDay;				// 気温統計daily TXT出力（0:無効、1:有効）
	int			nTempStatOutMth;				// 気温統計monthly TXT出力（0:無効、1:有効）
	int			nTempStatOutAll;				// 気温統計total TXT出力（0:無効、1:有効）
	int			nTempStatNumDec;				// 気温統計出力小数点以下桁数（1 or 2）
	int			nThinningTPS;					// 気温統計情報時間間引きステップ
} ConfigTempStat;

typedef struct {
	int			nTempHistBin;					// 気温ヒストグラム出力BIN幅[℃]（デフォルト1）
	int			nTempHistMin;					// 気温ヒストグラム出力BIN最低気温[℃]（デフォルト-50）
	int			nTempHistMax;					// 気温ヒストグラム出力BIN最高気温[℃]（デフォルト+50）
	int			nTempHistCntFg;					// ピクセルカウント出力（0:無効、1:有効）
	int			nThinningTPH;					// 気温ヒストグラム時間間引きステップ
	int			nTempHistOutHour;				// 気温ヒストグラムhourly出力（0:無効、1:TXT、2:NC、3:TXT+NC）
	int			nTempHistOutDay;				// 気温ヒストグラムdaily出力（0:無効、1:有効）
	int			nTempHistOutMth;				// 気温ヒストグラムmonthly出力（0:無効、1:有効）
	int			nTempHistOutAll;				// 気温ヒストグラムtotal出力（0:無効、1:有効）
	int			nTempHistNumDec;				// 気温ヒストグラム小数点以下桁数（1 or 2）
} ConfigTempHist;

typedef struct {
	int			nThrCntFg;						// ピクセル数ブロック出力（0:無効、1:有効）
	int			nThrNumDec;						// 比率小数点以下桁数（1 or 2）
	int			nThrHourOut;					// 閾値分析hourly出力（0:無効、1:TXT、2:NC、3:TXT+NC）
	int			nThrLoOut;						// 月別T<閾値出力（0:無効、1:有効）
	int			nThrHiOut;						// 月別T≥閾値出力（0:無効、1:有効）
	int			nThinningTHR;					// 閾値分析時間間引き率
} ConfigThresholdOutput;

typedef struct {
	int			nCntThresholds;					// 有効なnvThresholds数
	int16_t		nvThresholds[THR_DEF_MAX];		// 最大16閾値
} ConfigThreshold;

typedef struct {
	int			nAreas;							// エリア数
	AreaDef		areaDefs[AREA_DEF_MAX];			// エリア定義配列
} ConfigArea;

typedef struct {
	int			nPOIs;							// POI数
	LocPoint	poiDefs[POI_MAX];				// POI定義
	int			nPoiSearchR;					// 最近傍境界ピクセル探索半径[px]（デフォルト50）
} ConfigPOI;

typedef struct {
	int			nLapseEstMode;					// 0=既存TABLE, 1=月別推定, 2=月別×時刻別推定
	float		lapse_lat_zone[4];				// 緯度ゾーン境界 [0～3]（昇順）
	int			lapse_spring_month;				// 春開始月（デフォルト3）
	int			lapse_summer_month;				// 夏開始月（デフォルト6）
	int			lapse_autumn_month;				// 秋開始月（デフォルト9）
	int			lapse_n_bands;					// 時刻帯数（1=時刻帯なし / 4=4区分）
	int			lapse_hour_th[4];				// 時刻帯閾値[0..3]（例: 6/11/17/22）
	float		lapse_rate_table[5][4][4];		// [緯度帯5][季節4][時刻帯4]
} ConfigLapse;

typedef struct {
	int			nTerrainCorr;					// 地形補正（0:無効、1:値補正、2:重み補正）
	int			terrain_spring_month;			// 地形補正 春開始月
	int			terrain_summer_month;			// 地形補正 夏開始月
	int			terrain_autumn_month;			// 地形補正 秋開始月
	int			terrain_n_bands;				// 地形補正 時刻帯数（1 or 4）
	int			terrain_hour_th[4];				// 地形補正 時刻帯閾値
	float		terrain_corr_table[4][4];		// 地形補正係数 [季節4][時刻帯4]
	float		fTerrainCorrClip;				// 地形補正項クリップ幅[℃]（0以下で無効）
	float		fTerrainCorrCoastMin;			// 地形補正適用最小海岸距離[m]（0以下で無効）
	float		fTerrainCorrL;					// 地形類似度重みスケール（TERRAIN_CORR=2）
} ConfigTerrain;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	共通解析条件設定構造体（ConfigCore）
//	備考:	struct タグ ConfigCore_t を付与し、定義前参照するインラインヘルパ用の前方宣言を可能にする（pCFG は VER.0.4.6.413 廃止）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct ConfigCore_t {
	ConfigMeta				meta;					// [MAIN]
	ConfigPath				path;					// [PATH]
	ConfigExec				exec;					// [RUN] 実行制御
	ConfigAnalysis			anal;					// [EXT_ANAL]
	ConfigInterpSettings	interp;					// [INTERP]
	ConfigOutputLog			log;					// [OUTPUT]
	ConfigOutputGPKG		gpkg;					// [OUTPUT_VECTOR]
	ConfigOutputGeoTIFF		geotiff;				// [OUTPUT_GEOTIFF]
	ConfigOutputPNG			png;					// [OUTPUT_PNG]
	ConfigOutputGRD			grd;					// [OUTPUT_GRD]
	ConfigTempStat			tempStat;				// [TEMP_STAT]
	ConfigTempHist			tempHist;				// [TEMP_HIST]
	ConfigThresholdOutput	thrOut;					// [THRESHOLD_ANAL]
	ConfigThreshold			threshold;				// [THRESHOLD]
	ConfigArea				area;					// [AREA]
	ConfigPOI				poi;					// [POI]
	ConfigLapse				lapse;					// [LAPSE]
	ConfigTerrain			terrain;				// [AREA_CONFIG]
} ConfigCore;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	実行動作定義構造体（ConfigRun）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	// [RUN]
	int			nRunMode;						// RunMode定数（RUN_MODE_*）
	int			nStartYear;						// 解析開始年（RUN_MODE_CONTINUOUS）
	int			nStartMonth;					// 解析開始月（RUN_MODE_CONTINUOUS）
	int			nStartDay;						// 解析開始日（RUN_MODE_CONTINUOUS）
	int			nStartHour;						// 解析開始時（RUN_MODE_CONTINUOUS）
	int			nRunDays;						// 解析実施日数（RUN_MODE_CONTINUOUS）
	int			nRunCount;						// 解析実施ステップ数（RUN_MODE_CONTINUOUS）
	// [MULTI_YEAR]
	int			nYearStart;						// 解析開始年（RUN_MODE_MULTI_YEAR/ST_NBR_EVAL）
	int			nYearEnd;						// 解析終了年（RUN_MODE_MULTI_YEAR/ST_NBR_EVAL）
	int			nTargetMonths;					// 解析月数（RUN_MODE_MULTI_YEAR/ST_NBR_EVAL）
	int			nTargetMonthList[12];			// 解析対象月（配列）（RUN_MODE_MULTI_YEAR/ST_NBR_EVAL）
	int			nTargetDays;					// ST_NBR_EVAL対象日数
	int			nTargetDayList[31];				// ST_NBR_EVAL対象日（配列）
	int			nTargetHours;					// ST_NBR_EVAL対象時刻数
	int			nTargetHourList[24];			// ST_NBR_EVAL対象時刻（配列）
	// [EVAL_INTERP]（RUN_MODE_EVAL_INTERP）
	int			nEvalMethods[8];				// 評価する補間手法番号（INTERP_*定数）
	int			nEvalMethodCount;				// 評価手法数
} ConfigRun;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	設定ファイルから読み込んだ実行設定）構造体（AppConfig）
//			defineの代替として全実行パラメータを保持
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// AppConfig は ConfigCore + ConfigRun のペアラッパ。
// [INTERP] 5floatと [OUTPUT_GRD] チャンネル配列は ConfigCore 側へ統合済（VER.0.4.6.155）。
// 【引数規約（3-3、VER.0.4.6.178 明文化）】
//   ・Run* エントリ関数（RunContinuous/RunMultiYear 等）と main 直下の設定処理は AppConfig を取る
//     （実行範囲 R と解析設定 C の両方が必要なため）。
//   ・補間/出力などのリーフ計算・出力関数は ConfigCore（CFG.C）のみを取る（実行範囲に非依存）。
//   ・ConfigCore の既定値/読込は InitConfigCore/LoadConfigCore に一元化し、AppConfig 側
//     （InitAppConfig/LoadConfig）は C と R の Init/Load を束ねるだけに保つ。
typedef struct
{
	ConfigCore	C;								// 解析用共通設定
	ConfigRun	R;								// 実行範囲制御設定
} AppConfig;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	月内チャンク実行範囲設定（RunChunkConfig）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	DateTime	startDT;						// 開始日時
	int			nSteps;							// 実行ステップ数
} RunChunkConfig;

//---------------------------------------------------------------------------------------------------------------------
//	目的:	インライン関数定義
//---------------------------------------------------------------------------------------------------------------------

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	数値変換用ヘルパー（固定長CHARを安全に数値化）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int parse_fixed_int(const char* pSrc, int len
)
{
	char	buf[16]		= {0};
	memcpy(buf, pSrc, len);
	return atoi(buf);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	固定長CHARを安全にセット
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline void parse_fixed_char(const char* pSrc, int len, char* pOUT
)
{
	memcpy(pOUT, pSrc, len);
	pOUT[len]		= 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	関数:	IsLeapYear
//	目的:	うるう年の判定
//	引数:	year	: 年
//	戻値:	1=うるう年 0=平年
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int IsLeapYear(int year)
{
	return (year % 4 == 0 && year % 100 != 0) || (year % 400 == 0);
}
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	関数:	DaysOfMonth
//	目的:	年月の日数
//	引数:	year	: 年
//			month	: 月
//	戻値:	日数
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int DaysOfMonth(int year, int month)
{
	static int days[12] = { 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31 };
	if (month < 1 || month > 12)
	{
		return 0;
	}
	if (month == 2)
	{
		return days[1] + IsLeapYear(year);
	}
	return days[month - 1];
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	DateTimeAdvance
// [機能]	1時間進める（繰り上がり処理込み）
// [引数]	なし
// [戻値]	なし
// [備考]	なし
// [作成]	2026/03/19	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline void DateTimeAdvance(DateTime* pDT)
{
	pDT->hour++;
	if (pDT->hour >= 24)
	{
		pDT->hour = 0;
		pDT->day++;
		if (pDT->day > DaysOfMonth(pDT->year, pDT->month))
		{
			pDT->day = 1;
			pDT->month++;
			if (pDT->month > 12)
			{
				pDT->month = 1;
				pDT->year++;
			}
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	DateTimeRetreatDay
// [機能]	1日戻す（月/年境界の繰り下がり処理込み）。hourは変更しない
// [引数]	pDT	: 対象DateTime
// [戻値]	なし
// [備考]	pDT->day==1 のとき、前月末日に正しく繰り下がる（day=0等の不正値を防止）
// [作成]	2026/05/17
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline void DateTimeRetreatDay(DateTime* pDT)
{
	pDT->day--;
	if (pDT->day < 1)
	{
		pDT->month--;
		if (pDT->month < 1)
		{
			pDT->month = 12;
			pDT->year--;
		}
		pDT->day = DaysOfMonth(pDT->year, pDT->month);
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	DateTimeYearMonthEqual
// [機能]	年月が一致するか（LoadAMeDASの要否判定用）
// [引数]	a,b	: 比較対象
// [戻値]	1:一致 0:不一致
// [備考]	なし
// [作成]	2026/03/19	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int DateTimeYearMonthEqual(const DateTime* a, const DateTime* b)
{
	return (a->year == b->year && a->month == b->month);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	RotateTimeSlice
// [機能]	mShtTemp/mBoundPackedのリングバッファをローテート
// [引数]	pAN	: 解析情報
// [戻値]	なし
// [備考]	idx_order[0]が常に「書き込み先（最新）」
//			idx_order[1]が「1ステップ前（t0）」
//			mShtTempとmBoundPackedは同一idx_orderで管理される
// [作成]	2026/03/19	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline void RotateTimeSlice(DataAnal* pAN)
{
	// InitAnal 完了後は nShtTempSlots >= 2 が保証される（SHTEMP_SLOTS_MAX 制約）
	const int n = (pAN->ring.nShtTempSlots >= 2) ? pAN->ring.nShtTempSlots : 2;
	int tmp = pAN->ring.idx_order[n - 1];
	for (int i = n - 1; i > 0; i--)
	{
		pAN->ring.idx_order[i] = pAN->ring.idx_order[i - 1];
	}
	pAN->ring.idx_order[0] = tmp;
}

inline int GetCurrentTempSlot(const DataAnal& AN)
{
	return AN.ring.idx_order[0];
}

inline int GetPrevTempSlot(const DataAnal& AN)
{
	return AN.ring.idx_order[1];
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	HasTextOutput
// [機能]	時間別出力モードにTXT出力が含まれるかを判定する
// [引数]	nMode	: 出力モード（0:無効、1:TXT、2:NC、3:TXT+NC）
// [戻値]	true:TXT出力あり / false:TXT出力なし
// [備考]	TextOutMode（TEXT_OUT_ON/TEXT_OUT_SKIP）ではなくCFGの *_OUT 設定値を対象にする
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool HasTextOutput(int nMode)
{
	return (nMode == 1 || nMode == 3);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	HasNcOutput
// [機能]	時間別出力モードにNC出力が含まれるかを判定する
// [引数]	nMode	: 出力モード（0:無効、1:TXT、2:NC、3:TXT+NC）
// [戻値]	true:NC出力あり / false:NC出力なし
// [備考]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool HasNcOutput(int nMode)
{
	return (nMode == 2 || nMode == 3);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	HasAnyOutput
// [機能]	時間別出力モードにTXTまたはNC出力が含まれるかを判定する
// [引数]	nMode	: 出力モード（0:無効、1:TXT、2:NC、3:TXT+NC）
// [戻値]	true:何らかの出力あり / false:出力なし
// [備考]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool HasAnyOutput(int nMode)
{
	return (HasTextOutput(nMode) || HasNcOutput(nMode));
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	HasFloatTempSurface
// [機能]	float気温補間面が確保済みかを判定する
// [引数]	AN	: 解析バッファ
// [戻値]	true:確保済み / false:未確保
// [備考]	Barnes2Pass/TPSの一時気温面の有無判定に使用する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool HasFloatTempSurface(const DataAnal& AN)
{
	return (AN.pAnalTemp != nullptr);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	HasBoundaryMaskSurface
// [機能]	気温境界マスク面が確保済みかを判定する
// [引数]	AN	: 解析バッファ
// [戻値]	true:確保済み / false:未確保
// [備考]	mBoundPackedは全スロット同時確保のためスロット0で代表判定する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool HasBoundaryMaskSurface(const DataAnal& AN)
{
	return (AN.ring.mBoundPacked[0] != nullptr);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	AddAreaBits
// [機能]	1画素の「境界がある閾値のビット」と「欠測」を、全域と所属エリアへ加える
// [引数]	pBits		: [in/out] エリア別の境界ビット [OBTAIN_AREA]
//			pMiss		: [in/out] エリア別の欠測ピクセル数 [OBTAIN_AREA]
//			areaBits	: エリア所属ビットマスク
//			boundBits	: 境界ビット（bit c=閾値c）。欠測の画素では使わない
//			bMiss		: true=欠測の画素
// [戻値]	なし
// [備考]	CalcAreaStat と CalcBoundaryMaskAndCollectMulti で共用する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline void AddAreaBits(uint16_t* pBits, uint32_t* pMiss, uint32_t areaBits, uint16_t boundBits, bool bMiss)
{
	const uint16_t	nOr		= bMiss ? 0 : boundBits;
	const uint32_t	nAdd	= bMiss ? 1 : 0;
	pBits[AREA_DEF_MAX]	|= nOr;
	pMiss[AREA_DEF_MAX]	+= nAdd;
	while (areaBits)
	{
		const int	ai	= __builtin_ctz(areaBits);
		pBits[ai]	|= nOr;
		pMiss[ai]	+= nAdd;
		areaBits	&= areaBits - 1;
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	HasMonthlyProbCounts
// [機能]	月別確率カウント面が確保済みかを判定する
// [引数]	AN	: 解析バッファ
// [戻値]	true:確保済み / false:未確保
// [備考]	nAnalProb==2ではpCountsMをhi用途で兼用するためpCountsMのみで代表判定する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool HasMonthlyProbCounts(const DataAnal& AN)
{
	return (AN.prob.pCountsM != nullptr);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	HasMultiAreaCntPool
// [機能]	複数時刻並列用のエリア別閾値カウントプールが確保済みかを判定する
// [引数]	AN	: 解析バッファ
// [戻値]	true:確保済み / false:未確保
// [備考]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool HasMultiAreaCntPool(const DataAnal& AN)
{
	return (AN.multi.pMultiAreaCntPool != nullptr);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	HasMultiTempHistPool
// [機能]	複数時刻並列用の気温ヒストグラムプールが確保済みかを判定する
// [引数]	AN	: 解析バッファ
// [戻値]	true:確保済み / false:未確保
// [備考]	スレッドローカル集計プールとステップ別ヒストグラムプールの両方を確認する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool HasMultiTempHistPool(const DataAnal& AN)
{
	return (AN.multi.pMultiTlHistPool != nullptr && AN.multi.pMultiTempHistPool != nullptr);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	HasMultiTempStatPool
// [機能]	複数時刻並列用の気温統計プールが確保済みかを判定する
// [引数]	AN	: 解析バッファ
// [戻値]	true:確保済み / false:未確保
// [備考]	最低/最高/合計/件数の4面を同時に確認する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool HasMultiTempStatPool(const DataAnal& AN)
{
	return (AN.multi.pMultiTempMinPool != nullptr &&
			AN.multi.pMultiTempMaxPool != nullptr &&
			AN.multi.pMultiTempSumPool != nullptr &&
			AN.multi.pMultiTempCntPool != nullptr);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	NeedStepTempStatAggregation
// [機能]	1ステップごとの気温統計集計が必要かを判定する
// [引数]	CFG	: 共通設定
// [戻値]	true:必要 / false:不要
// [備考]	日/月/全期間統計も時間別集計の累積に依存するため出力単位をまとめて判定する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool NeedStepTempStatAggregation(const ConfigCore& CFG)
{
	return (CFG.anal.nAnalAreaStat > 0 &&
			(HasAnyOutput(CFG.tempStat.nTempStatOutHour) ||
			 CFG.tempStat.nTempStatOutDay > 0 ||
			 CFG.tempStat.nTempStatOutMth > 0 ||
			 CFG.tempStat.nTempStatOutAll > 0));
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	NeedStepTempHistAggregation
// [機能]	1ステップごとの気温ヒストグラム集計が必要かを判定する
// [引数]	CFG	: 共通設定
// [戻値]	true:必要 / false:不要
// [備考]	気温統計の中央値算出にも0.1℃ヒストグラムを使用するため統計集計要否を含める
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool NeedStepTempHistAggregation(const ConfigCore& CFG)
{
	return (NeedStepTempStatAggregation(CFG) ||
			(CFG.anal.nAnalAreaHist > 0 &&
			 (HasAnyOutput(CFG.tempHist.nTempHistOutHour) ||
			  CFG.tempHist.nTempHistOutDay > 0 ||
			  CFG.tempHist.nTempHistOutMth > 0 ||
			  CFG.tempHist.nTempHistOutAll > 0)));
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	NeedStepAreaCntAggregation
// [機能]	1ステップごとのエリア別閾値カウント集計が必要かを判定する
// [引数]	CFG	: 共通設定
// [戻値]	true:必要 / false:不要
// [備考]	AREA.NUM=0でも全域スロットは集計対象とするためエリア定義数では判定しない
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool NeedStepAreaCntAggregation(const ConfigCore& CFG)
{
	return (CFG.anal.nAnalAreaStat > 0 &&
			CFG.threshold.nCntThresholds > 0 &&
			(HasAnyOutput(CFG.thrOut.nThrHourOut) ||
			 CFG.thrOut.nThrLoOut > 0 ||
			 CFG.thrOut.nThrHiOut > 0));
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	NeedStepProbAggregation
// [機能]	1ステップごとの閾値確率カウント集計が必要かを判定する
// [引数]	CFG	: 共通設定
// [戻値]	true:必要 / false:不要
// [備考]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool NeedStepProbAggregation(const ConfigCore& CFG)
{
	return (CFG.anal.nAnalProb > 0 && CFG.threshold.nCntThresholds > 0);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	NeedBoundaryMaskGeneration
// [機能]	気温境界マスクの生成が必要かを判定する
// [引数]	CFG	: 共通設定
// [戻値]	true:必要 / false:不要
// [備考]	境界系PNG/GeoTIFF/GRD/重心/閾値統計で使用する。閾値未定義時は不要とする
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool NeedBoundaryMaskGeneration(const ConfigCore& CFG)
{
	if (CFG.threshold.nCntThresholds < 1)
	{
		return false;
	}
	return (NeedStepAreaCntAggregation(CFG) ||
			CFG.anal.nAnalCentroid > 0 ||
			CFG.geotiff.nOutGeoTIFF_Cont > 0 ||
			CFG.png.nOutPNG_Cont > 0 ||
			CFG.png.nOutPNG_Temp == 2 ||
			CFG.grd.nOutGRD > 0);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	NeedStepAggregation
// [機能]	補間後にステップ集計または境界マスク生成処理が必要かを判定する
// [引数]	CFG	: 共通設定
// [戻値]	true:必要 / false:不要
// [備考]	複数時刻並列パスでCalcBoundaryMaskAndCollect系を呼ぶかどうかの代表判定
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool NeedStepAggregation(const ConfigCore& CFG)
{
	return (NeedStepTempStatAggregation(CFG) ||
			NeedStepTempHistAggregation(CFG) ||
			NeedStepAreaCntAggregation(CFG) ||
			NeedStepProbAggregation(CFG) ||
			NeedBoundaryMaskGeneration(CFG));
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	NeedMultiAggregationPools
// [機能]	複数時刻並列集計用プールの確保が必要かを判定する
// [引数]	CFG	: 共通設定
// [戻値]	true:必要 / false:不要
// [備考]	確率カウントと境界マスクは専用プールを使わないため対象外とする
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool NeedMultiAggregationPools(const ConfigCore& CFG)
{
	return (NeedStepTempHistAggregation(CFG) ||
			NeedStepAreaCntAggregation(CFG));
}


//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	GetDateTime
// [機能]	DateTimeの日時をdouble化する
// [引数]	なし
// [戻値]	double化した数値
// [備考]	なし
// [作成]	2026/03/24	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline double GetDateTime(const DateTime& DTH)
{
	// 読み取り専用のため const 参照（P3-6）。リテラルも double に統一（値は従来と同一）
	return	(double)DTH.year * 1000000.0 +
			(double)DTH.month * 10000.0 +
			(double)DTH.day * 100.0 +
			(double)DTH.hour;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CoastDistToU16
// [機能]	海岸距離[m]を近傍テーブル格納用の uint16 へ変換する
// [引数]	fDist	: 海岸距離[m]
// [戻値]	fDist / COAST_U16_SCALE の四捨五入値（0～65535で飽和）
// [備考]	格納上限（655350m）を超える距離が小さい値へ回り込まないよう飽和させる
// [作成]	2026/12/29	Claude（VER.0.4.8.000）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline uint16_t CoastDistToU16(float fDist)
{
	const float	fVal	= fDist / COAST_U16_SCALE + 0.5f;
	if (!(fVal > 0.0f))
	{
		return 0;
	}
	return (fVal >= 65535.0f) ? (uint16_t)65535 : (uint16_t)fVal;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	GetCoastFactor
// [機能]	ピクセルと観測点の海岸距離差から重み補正係数を返す
//			ピクセルが内陸で観測点が海岸寄りの場合に重みを下げる
// [引数]	coastDist_pixel  : 補間先ピクセルの海岸距離 [m]
//			coastDist_station: 観測点の海岸距離 [m]
//			L_coast 		 : スケール距離 [m]（CFG.COAST_L 由来、現行デフォルト20000m=20km）
// [戻値]	0.0～1.0の補正係数
// [備考]	なし
// [作成]	2026/03/20	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline float GetCoastFactor(
	float	coastDist_pixel,
	float	coastDist_station,
	float	L_coast
)
{
	// 距離差の絶対値：ピクセルと観測点の海岸距離の乖離度
	float	delta	= fabsf(coastDist_pixel - coastDist_station);
	// ガウス型減衰：乖離が大きいほど重みを下げる
	return expf(-(delta * delta) / (2.0f * L_coast * L_coast));
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	GetTimeBand
// [機能]	時刻から時刻帯インデックスを返す
// [引数]	AN   : DataAnal（lapse_n_bands / lapse_hour_th を参照）
//			hour : 時刻（0～23）
// [備考]	lapse_n_bands==1 の場合は常に 0 を返す（時刻帯なし）
//			lapse_n_bands==4 の場合: th=[h0,h1,h2,h3] で4区分
//			  band0(夜間): hour<h0 or hour>=h3
//			  band1(昇温): h0<=hour<h1
//			  band2(高温): h1<=hour<h2
//			  band3(降温): h2<=hour<h3
// [作成]	2026/05/03
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int GetTimeBand(const struct ConfigCore_t& CFG, int hour)
{
	if (CFG.lapse.lapse_n_bands <= 1)
	{
		return 0;
	}
	// 4区分: th[0]=昇温開始, th[1]=高温開始, th[2]=降温開始, th[3]=夜間開始（翌朝帰還）
	// band0(夜間): hour < th[0] or hour >= th[3]
	// band1(昇温): th[0] <= hour < th[1]
	// band2(高温): th[1] <= hour < th[2]
	// band3(降温): th[2] <= hour < th[3]
	if (hour >= CFG.lapse.lapse_hour_th[3])	{ return 0; }	// 夜間帯（22時以降）
	if (hour >= CFG.lapse.lapse_hour_th[2])	{ return 3; }	// 降温帯
	if (hour >= CFG.lapse.lapse_hour_th[1])	{ return 2; }	// 高温帯
	if (hour >= CFG.lapse.lapse_hour_th[0])	{ return 1; }	// 昇温帯
	return 0;											// 夜間帯（6時前）
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	GetTimeBandFromThreshold
// [機能]	時刻帯閾値から時刻帯インデックスを返す
// [作成]	2026/05/05
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int GetTimeBandFromThreshold(int n_bands, const int hour_th[4], int hour)
{
	if (n_bands <= 1)
	{
		return 0;
	}
	if (hour >= hour_th[3])	{ return 0; }
	if (hour >= hour_th[2])	{ return 3; }
	if (hour >= hour_th[1])	{ return 2; }
	if (hour >= hour_th[0])	{ return 1; }
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	GetTerrainBand
// [機能]	地形補正の時刻帯インデックスを返す
// [引数]	CFG		: 共通設定（TERRAIN_CORR と地形補正時刻帯を参照）
//			hour	: 時刻（0～23）
// [戻値]	時刻帯インデックス。TERRAIN_CORR=0 の場合は常に0
// [備考]	ALTW_CACHE の面登録側と検索側で同じ値になるよう、地形帯の取得は必ず本関数を使う
// [作成]	2026/12/29	Claude（VER.0.4.8.000）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int GetTerrainBand(const struct ConfigCore_t& CFG, int hour)
{
	if (CFG.terrain.nTerrainCorr <= 0)
	{
		return 0;
	}
	return GetTimeBandFromThreshold(CFG.terrain.terrain_n_bands, CFG.terrain.terrain_hour_th, hour);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	IsMultiBatchBoundary
// [機能]	マルチスライス並列バッチをここで分割すべきかを判定（VER.0.4.6.167、8-12対応）
// [引数]	b               : バッチ内オフセット（0=先頭）
//			AN              : DataAnal（lapse.nCurTimeBand / lapse.nCurTerrainBand 参照）
//			C               : ConfigCore
//			bDT             : 検査中スライス日時（バッチ追加候補）
//			dt0             : バッチ先頭スライス日時
//			loadedYM        : 現在ロード中の AMeDAS の年月
//			bNeedDailyBound : 日別直接出力有効性（true で日境界も分割）
// [戻値]	true = このスライスはバッチに含めず分割（呼出側で break）
// [備考]	バッチ分割制約4条件:
//			  1. 月境界           : loadedYMと不一致 → 再ロード必須（b 関係なく評価）
//			  2. 日境界           : 日別出力有効時、Day/Mth/All累積の前日混入防止（b>0 のみ）
//			  3. lapse 時刻帯境界 : pNbrAltW がバッチ全スライスで共有のため帯混在不可（b>0 のみ）
//			  4. terrain 時刻帯境界: 同上（b>0 のみ）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool IsMultiBatchBoundary(
	int								b,
	const DataAnal&					AN,
	const struct ConfigCore_t&		C,
	const DateTime&					bDT,
	const DateTime&					dt0,
	const DateTime&					loadedYM,
	bool							bNeedDailyBound)
{
	// 月境界（b 関係なく評価）
	if (!DateTimeYearMonthEqual(&bDT, &loadedYM))
	{
		return true;
	}
	if (b == 0)
	{
		return false;
	}
	// 日境界（日別直接出力有効時）
	if (bNeedDailyBound &&
		(bDT.year != dt0.year || bDT.month != dt0.month || bDT.day != dt0.day))
	{
		return true;
	}
	// lapse 時刻帯境界
	if (C.lapse.lapse_n_bands > 1 &&
		GetTimeBand(C, bDT.hour) != AN.lapse.nCurTimeBand)
	{
		return true;
	}
	// 時刻別lapse推定時は pNbrAltW を時刻ごとに変えるため、複数時刻バッチに混在させない。
	if (C.lapse.nLapseEstMode == 2 && bDT.hour != AN.lapse.nCurHour)
	{
		return true;
	}
	// terrain_corr 時刻帯境界
	if (C.terrain.nTerrainCorr > 0 && C.terrain.terrain_n_bands > 1 &&
		GetTerrainBand(C, bDT.hour) != AN.lapse.nCurTerrainBand)
	{
		return true;
	}
	return false;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	GetSeasonBand
// [機能]	月から季節インデックスを返す
// [引数]	month        : 月 (1～12)
//			spring_month : 春開始月
//			summer_month : 夏開始月
//			autumn_month : 秋開始月
// [戻値]	0=冬、1=春、2=夏、3=秋
// [作成]	2026/05/05
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int GetSeasonBand(int month, int spring_month, int summer_month, int autumn_month)
{
	if (month == 12 && spring_month > 1)	{	return 0;	}
	if      (month >= autumn_month)			{	return 3;	}
	else if (month >= summer_month)			{	return 2;	}
	else if (month >= spring_month)			{	return 1;	}
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	HasValidTempSurface
// [機能]	指定スロットの気温面に有効値が1点以上あるかを判定する
// [引数]	AN		: 解析バッファ（ring.mShtTemp、pLandToFull 参照）
//			nSlot	: mShtTemp のスロット番号
// [戻値]	true:有効値あり、false:全陸地ピクセルが欠測
// [備考]	最初の有効値で戻るため、通常データでの負荷はほぼない
// [作成]	2026/12/29	Claude（VER.0.4.8.000）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool HasValidTempSurface(const DataAnal& AN, int nSlot)
{
	if (nSlot < 0 || nSlot >= SHTEMP_SLOTS_MAX || !AN.ring.mShtTemp[nSlot] || !AN.pLandToFull)
	{
		return false;
	}
	const int16_t*	pSht	= AN.ring.mShtTemp[nSlot];
	for (int i = 0; i < AN.nLandCount; i++)
	{
		if (pSht[AN.pLandToFull[i]] != (int16_t)INT16_MIN)
		{
			return true;
		}
	}
	return false;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	GetLapseRate
// [機能]	緯度・月・現在時刻帯から lapse_rate テーブルを引いて返す
// [引数]	AN	 : DataAnal（lapse_rate_table / lapse_lat_zone / lapse_*_month / lapse.nCurTimeBand を参照）
//			lat   : ピクセルまたは観測点の緯度 [degree]
//			month : 月 (1～12)
// [備考]	lapse_lat_zone[0～3]で5ゾーンに分割（昇順境界）
//			季節境界は lapse_spring_month / lapse_summer_month / lapse_autumn_month で決定
//			時刻帯は AN.lapse.nCurTimeBand を使用（GetTimeBandで設定済みであること）
// [作成]	2026/03/20	渡辺　裕朗
// [修正]	2026/04/01	5ゾーン・可変季節境界に拡張
// [修正]	2026/05/03	時刻帯4区分対応
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline float GetLapseRate(const DataAnal&  AN, const struct ConfigCore_t& CFG, float lat, int month)
{
	if (CFG.lapse.nLapseEstMode == 1 && AN.lapse.nLapseEstMonthValid)
	{
		return AN.lapse.fLapseEstMonth;
	}
	if (CFG.lapse.nLapseEstMode == 2)
	{
		int h = HsClip(AN.lapse.nCurHour, 0, 23);
		if (AN.lapse.nLapseEstHourValid[h])
		{
			return AN.lapse.fLapseEstHour[h];
		}
		if (AN.lapse.nLapseEstMonthValid)
		{
			return AN.lapse.fLapseEstMonth;
		}
	}

	// 緯度ゾーン（lapse_lat_zone[0～3]の昇順境界で5分割）
	int latBand = 0;
	for (int i = 0; i < 4; i++)
	{
		if (lat >= CFG.lapse.lapse_lat_zone[i]) latBand = i + 1;
		else break;
	}

	// 季節（春夏秋冬の開始月で判定）
	int season = GetSeasonBand(month, CFG.lapse.lapse_spring_month, CFG.lapse.lapse_summer_month, CFG.lapse.lapse_autumn_month);

	return CFG.lapse.lapse_rate_table[latBand][season][AN.lapse.nCurTimeBand];
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [機能]	CHsImageLegendクラスの宣言、画像への追加凡例管理
// [備考]	なし
// [作成]	2026/04/15	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
class CHsImageLegend {
public:
	int			nWidthBarBIN	= 1;				// バーのINDEX幅
	int			nHeightBar		= 20;				// バー高さ
	int			nImgFontHeight	= 0;				// フォント高さ（ピクセル）、0で出力なし
	int			nImgPosX		= 0;				// インポーズ位置起点X座標
	int			nImgPosY		= 0;				// インポーズ位置起点Y座標
	int			nWidth			= 0;				// 凡例画像幅
	int			nHeight			= 0;				// 凡例画像高
	uint8_t*	pImg			= nullptr;			// 画像バッファ
	char		szFontPath[512];					// フォントファイル
public:
	CHsImageLegend()	{ }
	~CHsImageLegend()
		{
			Free();
		}
	bool	Init(const ConfigCore&  CFG, int mode);
	void	Free()
		{
			if (pImg)		{ free(pImg);	}
			pImg		= nullptr;
			nWidth		= nHeight	= 0;
		}
	int		get_text_width(const stbtt_fontinfo* font, const char* text, float scale);
};

class CHsIniFile;

//---------------------------------------------------------------------------------------------------------------------
//	目的:	グローバル変数参照用
//---------------------------------------------------------------------------------------------------------------------
#ifndef FG_AMTCORE_OWN
extern CHsTMD				g_TML;					// 処理速度計測
extern CHsLog 				g_LF;					// ログファイル出力
#define PRINTF g_LF.Print
extern	uint8_t				g_PseudoPAL[768];		// 疑似カラーパレット
extern	uint8_t				g_IsothermPAL[768];		// 等温線用カラーパレット
extern	uint8_t				g_MergedPAL[768];		// マージ画像用パレット
#endif		// FG_OWN

//---------------------------------------------------------------------------------------------------------------------
//	目的:	 関数宣言
//---------------------------------------------------------------------------------------------------------------------
void NanInitFloatAVX512(float* p, size_t n);
// 出力ディレクトリ組立ヘルパー（VER.0.4.6.162 追加）
// MakeYearDir: "{szResultPath}{szSubdir}\YYYY" を返し、存在しなければ作成
// MakeSubDir : "{szResultPath}{szSubdir}" を返し、存在しなければ作成
// 戻値: 末尾 `\` なしのディレクトリパス（ファイル名は呼出側で `\` 付与で連結）
CHsString MakeYearDir(const ConfigCore& CFG, const char* szSubdir, int year);
CHsString MakeSubDir (const ConfigCore& CFG, const char* szSubdir);
void InitOutputRenderDefaults();
int LoadOutputRenderConfig(CHsIniFile& ReadINI);
void InitOutputLegends(const ConfigCore& CFG);
// CFG読込関連======================================================================================
// LoadConfigCore/LoadConfigRun は LoadConfig が生成した単一の CHsIniFile を共有する
// （アクセス記録を一元化し、cfg未知キー検出を可能にするため、P2-5）
void InitAppConfig(AppConfig& CFG);
void PrintCFG(const AppConfig& CFG);
void InitConfigCore(ConfigCore&  CFG);
int LoadConfigCore(CHsIniFile& ReadINI, ConfigCore&  CFG);
void InitConfigRun(ConfigRun& CFG);
int LoadConfigRun(CHsIniFile& ReadINI, ConfigRun& CFG);
// [関数] ValidateContinuousRunConfig
// [機能] CONTINUOUSの確定日時と有効期間を検証する
// [引数] CFG:検証する実行設定。変更しない
// [戻値] 0:正常または対象外、-1:不正
// [備考] 日数優先の変換後に呼ぶ。値の補正は行わない
int ValidateContinuousRunConfig(const ConfigRun& CFG);
const char* GetRunModeName(int nMode);					// モード番号→RUN.MODE名（可読表示用、7-11）
void ApplyRunModeFixedConfig(AppConfig& CFG);
bool LoadConfig(const char* pszPath, AppConfig& CFG);
// CFG派生文字列生成================================================================================
CHsString GetRunMonthString(const ConfigRun& RCFG);
CHsString GetRunStemName(const ConfigCore& CFG, const ConfigRun& RCFG);	// 出力名共通ステム（Phase7-C3d）
// 一括呼び出し関数=================================================================================
void InitProcTimeMeas(const ConfigCore&  CFG, const ConfigRun& RCFG);
int FlushAllTextOut(NcHistFlushMode nHistMode = NC_HIST_FLUSH_SYNC);
void InitAllTextOut(const ConfigCore& CFG, const ConfigRun& RCFG);
void InitHourlyStatNC(const ConfigCore& CFG, const ConfigRun& RCFG, const DataAnal& AN);
void OutputAnalysisSummary(const DataDEM& DEM, const DataAMeDAS& AMD, const DataAnal& AN, const ConfigCore& CFG, const ConfigRun& RCFG);
void InitOutputStationTemperature(const DataDEM&  DEM, const DataAMeDAS& DT, const ConfigCore&  CFG, const ConfigRun& RCFG);
void OutputStDatHour(const DataDEM&  DEM, const DataAMeDAS& DT, const DataAnal&  AN, const ConfigCore&  CFG, const DateTime& dt);
// AMeDASデータ関連=================================================================================
void FreeAMeDAS(DataAMeDAS& DT);
int LoadAMeDAS(const char* path, int year,int month, const DataDEM&  DEM, DataAMeDAS& DT, const ConfigCore&  CFG);
void SetCalcTemp(DataAMeDAS& DT, const DateTime& dt);
// DEMSデータ関連===================================================================================
void FreeDEM(DataDEM&  DEM);
int InitDEM(DataDEM&  DEM, const char* pPath);
void FreeTerrainDEM(DataDEM&  DEM);
int InitTerrainDEM(DataDEM&  DEM, ConfigCore& CFG);
float CalcTerrainFeatureAtLonLat(const DataDEM& DEM, double lon, double lat);
void CalcCoastDist(DataDEM&  DEM);
// 解析用データ構造体（DataAnal）関連===============================================================
void FreeAnal(DataAnal&  AN);
int InitAnal(const DataDEM&  DEM, DataAnal&  AN, const ConfigCore&  CFG);
// ベクトル解析関連=================================================================================
void FreeFlow(DataFlow&  FL);
int InitFlow(const DataDEM&  DEM, DataFlow&  FL, const ConfigCore&  CFG);
void CalcGradientFlow(const DataDEM&  DEM, DataAnal&  AN, DataFlow&  FL, float alpha_sq );
void Calc3PointGradientFlow(const DataDEM&  DEM, DataAnal&  AN, DataFlow&  FL, float alpha_sq);
void CalcHornSchunckFlow(const DataDEM&  DEM, DataAnal&  AN, DataFlow&  FL, float alpha_sq,int nIter);
// エリア分析関連===================================================================================
void BuildAreaMask(const DataDEM&  DEM, DataAnal& AN, const ConfigCore& CFG);
void CalcAreaStat(const DataDEM&  DEM, DataAnal&  AN, const DateTime& dtCurDT, const ConfigCore&  CFG);
void InitOutputAreaLandPx(const ConfigCore&  CFG, const ConfigRun& RCFG, const DataAnal&  AN);
void InitOutputThrStatHour(const ConfigCore&  CFG, const ConfigRun& RCFG);
void OutputThrStatHour(DataAnal&  AN, const ConfigCore&  CFG);
// TempStat/TempHist の Init ラッパー8関数はテーブル駆動化（AnalCore.cpp 内 g_TempTextDefs）により廃止 (VER.0.4.6.165)
void OutputTempStatHour(DataAnal&  AN, const ConfigCore&  CFG, const DateTime& dt, int step);	// Phase7-B: mode→step（関数内THINNING判定）
void OutputTempStatDay(DataAnal&  AN, const ConfigCore&  CFG, const DateTime& dt);
void OutputTempStatMth(DataAnal&  AN, const ConfigCore&  CFG, const DateTime& dt);
void OutputTempStatAll(DataAnal&  AN, const ConfigCore&  CFG, const ConfigRun& RCFG);
void OutputTempHistHour(DataAnal&  AN, const ConfigCore&  CFG, const DateTime& dt, int step);	// Phase7-B: mode→step（関数内THINNING判定）
void OutputTempHistDay(DataAnal&  AN, const ConfigCore&  CFG, const DateTime& dt);
void OutputTempHistMth(DataAnal&  AN, const ConfigCore&  CFG, const DateTime& dt);
void OutputTempHistAll(DataAnal&  AN, const ConfigCore&  CFG, const ConfigRun& RCFG);
// 全期間気温統計・ヒストグラムの集約Flush（VER.0.4.6.174、8-9対応）。順序制約込み
void FlushAllTempStat(DataAnal&  AN, const ConfigCore&  CFG, const ConfigRun& RCFG);
int FlushRunFinalOutputs(DataAnal&  AN, const ConfigCore&  CFG, const ConfigRun& RCFG);
int SetupForMonth(const DataDEM& DEM, DataAnal& AN, DataAMeDAS& AMD,
				  const ConfigCore& CFG, const ConfigRun& RCFG, const DateTime& dt, double& init_time_msec);	// AppConfig一括受けを層別に分解（3-2-1）
void ResetAnalBuffers(DataAnal&  AN, const ConfigCore&  CFG);
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	FinalizeTempStatStep
// [機能]	通常経路の時別直接統計を期間累積し、時別ヒストグラムをクリアする
// [引数]	AN	: 解析バッファ。期間累積値と時別ヒストグラムを更新する
//			CFG	: 共通設定。直接統計の集計要否の判定に使用する
// [戻値]	なし
// [備考]	共通出力後に1ステップ1回だけ呼ぶ。Multi有効時は累積済みのため何もしない
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void FinalizeTempStatStep(DataAnal& AN, const ConfigCore& CFG);
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	FlushTempStatDay
// [機能]	日別気温ヒストグラムと統計の出力後、日別領域をリセットする
// [引数]	AN	: 解析バッファ。日別領域を出力後にリセットする
//			CFG	: 共通設定。各出力関数に渡す
//			dt	: 出力対象日。翌日の日時ではなく、集計を終了する日を指定する
// [戻値]	なし
// [備考]	出力可否は各出力関数が判断する。出力OFFや空データでもリセットする
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void FlushTempStatDay(DataAnal& AN, const ConfigCore& CFG, const DateTime& dt);
int FlushMonth(const DataDEM& DEM, DataAnal& AN, const ConfigCore& CFG,
	const DateTime& dtMonth, const DateTime& dtPrev, ProbImageMode nProbImageMode);
void InitOutputThrStatMonthLo(const ConfigCore&  CFG, const ConfigRun& RCFG);
void InitOutputThrStatMonthHi(const ConfigCore&  CFG, const ConfigRun& RCFG);
void OutputThrStatMonth(DataAnal&  AN, const ConfigCore&  CFG, const DateTime& dt);
void FlushProvMonthToAccum(const DataDEM&  DEM, DataAnal&  AN, const ConfigCore&  CFG, const DateTime& dt);
void CalcProbMonthStat(const DataDEM&  DEM, DataAnal&  AN, const ConfigCore&  CFG, int mode, int dir);	// mode=PROB_SCOPE_*、dir=PROB_DIR_*（デフォルト引数は呼び忘れ隠しのため廃止、3-2-5）
void InitOutputProbText(const ConfigCore&  CFG, const ConfigRun& RCFG);
void OutputProbText(const DataDEM&  DEM, DataAnal&  AN, const ConfigCore&  CFG, const DateTime& dt, int dir);
void OutputProbImage(const DataDEM&  DEM, DataAnal&  AN, const ConfigCore&  CFG, const DateTime& dt);
void InitOutputBoundCentroid(const ConfigCore&  CFG, const ConfigRun& RCFG);
void OutputBoundCentroid(const DataDEM&  DEM, DataAnal&  AN, const ConfigCore&  CFG, const DateTime& dt);
// OutputBoundCentroidMulti は VER.0.4.6.170 で削除（dead code、bound_centroid TXT 出力は廃止済）
void OutputBoundMaskGeoTIFF(const DataDEM&  DEM, const DataAnal&  AN, const ConfigCore&  CFG, const DateTime& dt);
void OutputBoundContourPNG(const DataDEM&  DEM, const DataAnal&  AN, const ConfigCore&  CFG, const DateTime& dt);
// 以下4関数は VER.0.4.6.175 で amt.cpp から移動（Phase7-A、汎用出力をライブラリ側に集約）
void OutputTempGeoTIFF(const DataDEM&  DEM, const DataAnal&  AN, const ConfigCore&  CFG, const DateTime& dt, int nShtSlot);
void OutputFlowGeoTIFF(const DataDEM&  DEM, const DataAnal&  AN, const DataFlow& FL, const ConfigCore&  CFG, const DateTime& dt);
void OutputFlowGPKG(const DataDEM&  DEM, const DataAnal&  AN, const DataFlow& FL, const ConfigCore&  CFG, const DateTime& dt);
void OutputAnalyzeBinary(const DataDEM&  DEM, const DataAnal&  AN, const DataFlow& FL, const ConfigCore&  CFG, const DateTime& dtWr);
void OutputMergedTempContourPNG(const DataDEM&  DEM, const DataAnal&  AN, const ConfigCore&  CFG, const DateTime& dt);
void OutputTempDistPNG(const DataDEM&  DEM, const DataAnal&  AN, const ConfigCore&  CFG, const DateTime& dt);
// PNG保存関連======================================================================================
// PNG出力本体は CHsOutputPNG（HsOutputPNG.h）＋ AMT派生 COutputPNG（Output.cpp）へ移設（VER.0.4.6.491）。
// 旧 SavePNG8/16(w/woSIMD・ディスパッチャ) 自由関数は廃止。
// 気温のINT16化と気温境界面作成====================================================================
// TemperatureSetInt16 は VER.0.4.6.499 で削除（呼び出し0のデッドコード。int16化は各補間関数が直接実施）
void CalcBoundaryMaskOnly(const DataDEM&  DEM, DataAnal&  AN, const ConfigCore&  CFG);	// CalcBoundaryMaskのみ更新（既存集計は変更しない）
void CalcBoundaryMaskAndCollect(const DataDEM&  DEM, DataAnal&  AN, const ConfigCore&  CFG,
								BoundaryCollectMode nCollectMode = BOUNDARY_COLLECT_WITH_MASK);	// CollectAreaCnt+CollectTempHist（+WITH_MASK時のみ境界マスク）1パス
void CalcBoundaryMaskAndCollectMulti(const DataDEM&  DEM, DataAnal&  AN, const ConfigCore&  CFG, const int* pBatchSlots, int nBatch);	// N時刻同時処理版
// 近傍点探索関連====================================================================================
void CalcInterpParams(const DataDEM&  DEM, DataAMeDAS& DT, InterpConfig& ITR_CFG, const ConfigCore&  CFG);
void BuildNbrTable(const DataDEM&  DEM, DataAMeDAS& DT, DataAnal&  AN, const ConfigCore& CFG);
void BuildPixelContext(const DataDEM&  DEM, DataAMeDAS& AMD, DataAnal&  AN, const ConfigCore&  CFG);	// VER.0.4.6.175 で Interpolation.cpp へ移動
int PrepareEvalModeData(const DataDEM&  DEM, DataAnal&  AN, DataAMeDAS& AMD, const ConfigCore& CFG, const DateTime& dt);
int CollectValidEvalStations(const DataDEM&  DEM, const DataAMeDAS& AMD, std::vector<EvalStation>& stations);
void BuildWeightTable(const DataDEM&  DEM, const DataAMeDAS& DT, DataAnal&  AN, const ConfigCore& CFG);
InterpMethod ChgInterpMethod(const DataDEM&  DEM, const DataAMeDAS& DT, DataAnal&  AN, InterpMethod nNewMode);
void EstimateLapseRateForMonth(const DataDEM&  DEM, const DataAMeDAS& DT, DataAnal&  AN, const ConfigCore& CFG);
// 気温補間関連=====================================================================================
void TemperatureInterpolation(const DataDEM&  DEM, DataAMeDAS& DT, DataAnal&  AN, const ConfigCore&  CFG, const DateTime& dt);
void TemperatureInterpolationMulti(const DataDEM&  DEM, DataAMeDAS& DT, DataAnal&  AN, const ConfigCore&  CFG, const int* pSlots, int nBatch);
void SetCalcTempToSlot(DataAMeDAS& DT, const DateTime& dt, int slot);
// CollectAreaCntFromShtTemp は VER.0.4.6.413 で削除（呼び出し0・デッドコード）
void InterpolationBarnes2Pass(const DataDEM&  DEM, DataAMeDAS& DT, DataAnal&  AN, const ConfigCore& CFG, const DateTime& dt);
void InterpolationTPS(const DataDEM&  DEM, DataAMeDAS& DT, DataAnal&  AN, const ConfigCore& CFG, const DateTime& dt);
// InitTPS は VER.0.4.6.172 で InitInterpTPSWork（Interpolation.cpp 内 static）に統合（5-B-6）
void CalcTPSCoeff(DataAMeDAS& DT, DataAnal&  AN, const float* pTempOverride = nullptr);
