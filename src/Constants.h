#pragma once
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	装置		:	AMT(Advanced Mesh Temperature）解析システム
//	ファイル名	:	Constants.h
//	目的		:	プロジェクト共通の named constant（散在マジック定数集約）
//	作成		:	2026/05/17	VER.0.4.6.164
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

// 円周率（C++17 では <numbers> ヘッダの std::numbers::pi_v が使えるが互換性のため独自定義）
#ifndef PI_F
#define PI_F		3.14159265f
#define PI_D		3.14159265358979323846
#endif

// 度 → ラジアン変換係数
#define DEG_TO_RAD_F	(PI_F / 180.0f)
#define DEG_TO_RAD_D	(PI_D / 180.0)

// 地球関連: 緯度1度 ≒ 111km / メートル換算
//	経度方向は緯度に依存するので cos(lat) 補正が必要
#define K_LAT_TO_M	111000.0f
#define K_LAT_TO_KM	111.0

// 補間計算用の極小値（ゼロ除算回避エプシロン）
#define EPS_D2		1e-5f		// 距離² の最小値（pixel重ねによる d²=0 対策）
#define EPS_W		1e-10f		// 重み合計の最小値（無効な補間判定用）
#define DEN_MIN_STD		1.0e-12f	// 補間ループの重み合計の最小値（Shepard以外）
#define DEN_MIN_SHEPARD	1.0e-30f	// 同（Shepard。高べき乗・遠距離では重みが正常でも極小になるため別に設ける）
#define SHEPARD_D2_SCALE	1.0e6f		// Shepard重みの距離単位換算（m² → km²。重みの比は変わらない）
#define IDW_POWER_MAX	6.0f		// IDW_POWERの上限（floatの重みが溢れない範囲）

// Ordinary Kriging近似（INTERP_KRIGING_OK）用パラメータ
#define KRIGING_OK_NBR					8			// 使用近傍点数（NBR_MAX以下）
#define KRIGING_OK_NUGGET				1.0e-6f		// 対角安定化項
#define KRIGING_OK_FALLBACK_DEN			0.05f		// 有効重み和が小さい場合はKrigingSへ退避

// 観測値からの高度補正係数推定（[LAPSE] EST_MODE）用パラメータ
#define LAPSE_EST_MIN_SAMPLE			200			// 推定に必要な最低サンプル数
#define LAPSE_EST_MIN_ZVAR				10000.0f	// 標高分散の最低値 [m^2]
#define LAPSE_EST_MIN_RATE				-0.009f		// 推定lapse下限 [℃/m]
#define LAPSE_EST_MAX_RATE				-0.003f		// 推定lapse上限 [℃/m]

// 補間評価用サンプル上限
#define EVAL_LAP_MAX_SAMPLE		1000000		// CalcLaplacianSmoothness ラプラシアン 95th percentile 計算サンプル数

// 標高帯境界（LOOCVゾーン分類 ZoneClassifier と AREA_CHAR の標高帯区分で共用、P3-3）
//	低地: alt < ELEV_ZONE_LOW_M / 中高地: LOW <= alt < MID / 高山: alt >= ELEV_ZONE_MID_M
#define ELEV_ZONE_LOW_M			200.0f		// 低地/中高地 境界 [m]
#define ELEV_ZONE_MID_M			600.0f		// 中高地/高山 境界 [m]
