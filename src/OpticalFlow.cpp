//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	装置		:	AMT(Advanced Mesh Temperature）解析システム
//	ファイル名	:	OpticalFlow.cpp
//	目的		:	気温空間補間情報のオプティカルフロー分析
//	作成		:	2026/03/19	渡辺　裕朗
//=====================================================================================================================
//	修正		:	dummy
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#include <immintrin.h>					// AVX-512
#include <gdal_priv.h>

#pragma warning(disable:4996)	// fopen warning停止
#pragma clang diagnostic ignored "-Wunused-value"

#include "HsCommon.h"					// 共通クラス関連
#include "AMTCore.h"					// AMT共通構造体・定数・関数宣言
#include "WriteGRD.h"					// AMeDAS分析における独自バイナリフォーマット

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	FreeFlow
// [機能]	DataFlowの開放
// [引数]	FL	: 対象
// [戻値]	なし
// [備考]	なし
// [作成]	2026/03/19	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void FreeFlow(DataFlow& FL)
{
	if (FL.pFlowU)	   { _mm_free(FL.pFlowU);	  }
	if (FL.pFlowV)	   { _mm_free(FL.pFlowV);	  }
	if (FL.pMagnitude) { _mm_free(FL.pMagnitude); }
	if (FL.pDiverg)    { _mm_free(FL.pDiverg);	  }
	if (FL.pVorticity) { _mm_free(FL.pVorticity); }
	memset(&FL, 0, sizeof(DataFlow));
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitFlow
// [機能]	DataFlow の確保・解放
// [引数]	FL		: 対象
//			DEM		: メモリサイズ取得用
// [戻値]	0:成功 / -1:失敗
// [備考]	フロー面は NanInitFloatAVX512 で NaN 初期化する
// [作成]	2026/03/19	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int InitFlow(const DataDEM& DEM, DataFlow& FL, const ConfigCore& CFG)
{
	memset(&FL, 0, sizeof(DataFlow));

	// 条件チェック=================================================================================
	if (CFG.anal.nAnalOptFlow < 1)
	{
		return 0;
	}

	// メモリ確報===================================================================================
	size_t total_pix = DEM.total_allocated_pix;
	FL.pFlowU	  = (float*)_mm_malloc(total_pix * sizeof(float), 64);
	FL.pFlowV	  = (float*)_mm_malloc(total_pix * sizeof(float), 64);
	FL.pMagnitude = (float*)_mm_malloc(total_pix * sizeof(float), 64);
	FL.pDiverg	  = (float*)_mm_malloc(total_pix * sizeof(float), 64);
	FL.pVorticity = (float*)_mm_malloc(total_pix * sizeof(float), 64);

	if (!FL.pFlowU || !FL.pFlowV || !FL.pMagnitude ||
		!FL.pDiverg || !FL.pVorticity)
	{
		FreeFlow(FL);
		PRINTF("Allocate Memory Failed(InitFlow)\n");
		return -1;
	}
	// NaNで初期化（未計算領域を明示）==============================================================
	NanInitFloatAVX512(FL.pFlowU		, total_pix);
	NanInitFloatAVX512(FL.pFlowV		, total_pix);
	NanInitFloatAVX512(FL.pMagnitude	, total_pix);
	NanInitFloatAVX512(FL.pDiverg		, total_pix);
	NanInitFloatAVX512(FL.pVorticity	, total_pix);

	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CalcDivergVorticitySIMD（static ヘルパー、VER.0.4.6.167 追加）
// [機能]	pFlowU / pFlowV から発散 (∂u/∂x + ∂v/∂y) と渦度 (∂v/∂x - ∂u/∂y) を中心差分で計算
//			AVX-512 で 16px ずつ処理（pDiverg / pVorticity に書き込み）
// [備考]	CalcGradientFlow / Calc3PointGradientFlow / CalcHornSchunckFlow の末尾で共通使用
//			y は画面上方=北（dResY<0）、x は画面右方=東。V は北向き正のため、
//			南北微分は「北側の行（iu）－南側の行（id）」で求める
//			端 1px は走査外（事前 NaN 初期化のままで残る）
// [作成]	2026/05/17	旧3箇所コピペを統合
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void CalcDivergVorticitySIMD(const DataDEM& DEM, DataFlow& FL)
{
	const int		W	= DEM.nAlignedWidth;
	const int		H	= DEM.nHeight;
	const int		nW	= DEM.nWidth;
	const __m512	vHalf = _mm512_set1_ps(0.5f);

	#pragma omp parallel for schedule(static)
	for (int y = 1; y < H - 1; y++)
	{
		int x;
		for (x = 1; x < nW - 16; x += 16)
		{
			const size_t ic = (size_t)y * W + x;
			const size_t il = ic - 1,  ir = ic + 1;
			const size_t iu = ic - W,  id = ic + W;

			__m512 vUr = _mm512_loadu_ps(&FL.pFlowU[ir]);
			__m512 vUl = _mm512_loadu_ps(&FL.pFlowU[il]);
			__m512 vVd = _mm512_loadu_ps(&FL.pFlowV[id]);
			__m512 vVu = _mm512_loadu_ps(&FL.pFlowV[iu]);
			__m512 vVr = _mm512_loadu_ps(&FL.pFlowV[ir]);
			__m512 vVl = _mm512_loadu_ps(&FL.pFlowV[il]);
			__m512 vUd = _mm512_loadu_ps(&FL.pFlowU[id]);
			__m512 vUu = _mm512_loadu_ps(&FL.pFlowU[iu]);

			// div  = (∂u/∂x + ∂v/∂y) = ((Ur-Ul) + (Vu-Vd)) * 0.5
			_mm512_storeu_ps(&FL.pDiverg[ic],
				_mm512_mul_ps(_mm512_add_ps(
					_mm512_sub_ps(vUr, vUl),
					_mm512_sub_ps(vVu, vVd)), vHalf));
			// vort = (∂v/∂x - ∂u/∂y) = ((Vr-Vl) - (Uu-Ud)) * 0.5
			_mm512_storeu_ps(&FL.pVorticity[ic],
				_mm512_mul_ps(_mm512_sub_ps(
					_mm512_sub_ps(vVr, vVl),
					_mm512_sub_ps(vUu, vUd)), vHalf));
		}
		// 末端残部スカラーフォールバック（VER.0.4.6.167、7-7対応）
		for (; x < nW - 1; x++)
		{
			const size_t	ic = (size_t)y * W + x;
			const float		Ur = FL.pFlowU[ic + 1], Ul = FL.pFlowU[ic - 1];
			const float		Vd = FL.pFlowV[ic + W], Vu = FL.pFlowV[ic - W];
			const float		Vr = FL.pFlowV[ic + 1], Vl = FL.pFlowV[ic - 1];
			const float		Ud = FL.pFlowU[ic + W], Uu = FL.pFlowU[ic - W];
			FL.pDiverg[ic]		= ((Ur - Ul) + (Vu - Vd)) * 0.5f;
			FL.pVorticity[ic]	= ((Vr - Vl) - (Uu - Ud)) * 0.5f;
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CalcGradientFlow
// [機能]	勾配法ベクトル解析（空間勾配＋時間差分）
//	 入力: mShtTemp[idx_order[1]]→mShtTemp[idx_order[0]] の時間変化を解析
//	 出力: pFlowU[全ピクセル], pFlowV[全ピクセル] (float, [℃/pixel])
//
//	 空間勾配 (中心差分):
//	   Ix(x,y) = (T[x+1,y] - T[x-1,y]) / 2
//	   Iy(x,y) = (T[x,y+1] - T[x,y-1]) / 2
//	 時間差分:
//	   It(x,y) = T1[x,y] - T0[x,y]
//
//	 拘束方程式: Ix*u + Iy*v + It = 0
//	 最小二乗（Horn-Schunck後の局所解）:
//	   u = -It * Ix / (Ix² + Iy² + alpha²)
//	   v = -It * Iy / (Ix² + Iy² + alpha²)
//	 alpha²: 正則化パラメータ（ノイズ感度を制御）
// [引数]	DEM	 : DEMデータ（グリッドサイズ参照）
//			AN 	 : DataAnal（mShtTemp, idx_orderを参照）
//			FL	 : 出力先（InitFlow済み）
//			alpha_sq : 正則化パラメータ（推奨: 0.01～1.0）
// [備考]	nShtTempSlots >= 2 が前提（SHTEMP_SLOTS_MAX で保証）
//			idx_order[0] = 最新スライス（t1）
//			idx_order[1] = 1ステップ前（t0）
// [作成]	2026/03/21	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void CalcGradientFlow(
	const DataDEM&	DEM,
	DataAnal&		AN,
	DataFlow&		FL,
	float			alpha_sq
)
{
	// idx_orderからt0/t1を取得=====================================================================
	const int16_t* pT0 = AN.ring.mShtTemp[AN.ring.idx_order[1]]; // 1ステップ前
	const int16_t* pT1 = AN.ring.mShtTemp[AN.ring.idx_order[0]]; // 最新

	const int	  W 	 = DEM.nAlignedWidth;
	const int	  H 	 = DEM.nHeight;
	const int	  nW	 = DEM.nWidth;
	const float   scl	 = HSS_GRD_RES_TEMP;
	const int16_t NODATA = SHRT_MIN;

	// フロー計算（AVX-512、16要素ずつ）============================================================
	#pragma omp parallel for schedule(static)
	for (int y = 1; y < H - 1; y++)
	{
		int x;
		for (x = 1; x < nW - 16; x += 16)  // 端部の16要素未満はSIMDからスキップ
		{
			// 全国グリッド（7329x12057）でも int は溢れないが、添字型として size_t に統一（P3-6、レビュー7-6）
			size_t	ic		= (size_t)y	    * W + x;
			size_t	il		= (size_t)y	    * W + (x - 1);
			size_t	ir		= (size_t)y	    * W + (x + 1);
			size_t	iu		= (size_t)(y-1) * W + x;
			size_t	id		= (size_t)(y+1) * W + x;

			// ロード-------------------------------------------------------------------------------
			__m256i		vT0c16	= _mm256_loadu_si256((__m256i*)&pT0[ic]);
			__m256i		vT0l16	= _mm256_loadu_si256((__m256i*)&pT0[il]);
			__m256i		vT0r16	= _mm256_loadu_si256((__m256i*)&pT0[ir]);
			__m256i		vT0u16	= _mm256_loadu_si256((__m256i*)&pT0[iu]);
			__m256i		vT0d16	= _mm256_loadu_si256((__m256i*)&pT0[id]);
			__m256i		vT1c16	= _mm256_loadu_si256((__m256i*)&pT1[ic]);

			// INT16→float-------------------------------------------------------------------------
			__m512		vscl	= _mm512_set1_ps(scl);
			__m512		vT0c	= _mm512_mul_ps(_mm512_cvtepi32_ps(_mm512_cvtepi16_epi32(vT0c16)), vscl);
			__m512		vT0l	= _mm512_mul_ps(_mm512_cvtepi32_ps(_mm512_cvtepi16_epi32(vT0l16)), vscl);
			__m512		vT0r	= _mm512_mul_ps(_mm512_cvtepi32_ps(_mm512_cvtepi16_epi32(vT0r16)), vscl);
			__m512		vT0u	= _mm512_mul_ps(_mm512_cvtepi32_ps(_mm512_cvtepi16_epi32(vT0u16)), vscl);
			__m512		vT0d	= _mm512_mul_ps(_mm512_cvtepi32_ps(_mm512_cvtepi16_epi32(vT0d16)), vscl);
			__m512		vT1c	= _mm512_mul_ps(_mm512_cvtepi32_ps(_mm512_cvtepi16_epi32(vT1c16)), vscl);

			// NODATAマスク-------------------------------------------------------------------------
			__m512i		vND		= _mm512_set1_epi32((int32_t)NODATA);
			__mmask16	mValid	=
				_mm512_cmpneq_epi32_mask(_mm512_cvtepi16_epi32(vT0c16), vND) &
				_mm512_cmpneq_epi32_mask(_mm512_cvtepi16_epi32(vT0l16), vND) &
				_mm512_cmpneq_epi32_mask(_mm512_cvtepi16_epi32(vT0r16), vND) &
				_mm512_cmpneq_epi32_mask(_mm512_cvtepi16_epi32(vT0u16), vND) &
				_mm512_cmpneq_epi32_mask(_mm512_cvtepi16_epi32(vT0d16), vND) &
				_mm512_cmpneq_epi32_mask(_mm512_cvtepi16_epi32(vT1c16), vND);

			// 空間勾配（中心差分）-----------------------------------------------------------------
			__m512	vHalf	= _mm512_set1_ps(0.5f);
			__m512	vIx 	= _mm512_mul_ps(_mm512_sub_ps(vT0r, vT0l), vHalf);
//			__m512	vIy 	= _mm512_mul_ps(_mm512_sub_ps(vT0d, vT0u), vHalf);
			__m512	vIy 	= _mm512_mul_ps(_mm512_sub_ps(vT0u, vT0d), vHalf);
			//										  ↑北側  ↑南側  北向き正に修正

			// 時間差分-----------------------------------------------------------------------------
			__m512	vIt 	= _mm512_sub_ps(vT1c, vT0c);

			// 分母：|∇T|² + α²-------------------------------------------------------------------
			__m512	vDenom	= _mm512_fmadd_ps(vIx, vIx,
									_mm512_fmadd_ps(vIy, vIy,
									_mm512_set1_ps(alpha_sq)));

			// フローベクトル-----------------------------------------------------------------------
			__m512	vNegIt	= _mm512_mul_ps(vIt, _mm512_set1_ps(-1.0f));
			__m512	vU		= _mm512_div_ps(_mm512_mul_ps(vNegIt, vIx), vDenom);
			__m512	vV		= _mm512_div_ps(_mm512_mul_ps(vNegIt, vIy), vDenom);

			// 勾配強度-----------------------------------------------------------------------------
			__m512	vMag	= _mm512_sqrt_ps(
								_mm512_fmadd_ps(vIx, vIx, _mm512_mul_ps(vIy, vIy)));

			// NODATAをNaNで埋める------------------------------------------------------------------
			__m512 vNaN = _mm512_set1_ps(NAN);
			vU	 = _mm512_mask_mov_ps(vNaN, mValid, vU);
			vV	 = _mm512_mask_mov_ps(vNaN, mValid, vV);
			vMag = _mm512_mask_mov_ps(vNaN, mValid, vMag);

			_mm512_storeu_ps(&FL.pFlowU[ic],	 vU);
			_mm512_storeu_ps(&FL.pFlowV[ic],	 vV);
			_mm512_storeu_ps(&FL.pMagnitude[ic], vMag);
		}
		// 末端残部スカラーフォールバック（VER.0.4.6.167、7-7対応）
		for (; x < nW - 1; x++)
		{
			const size_t ic = (size_t)y * W + x;
			const size_t il = ic - 1, ir = ic + 1;
			const size_t iu = ic - W, id = ic + W;
			const int16_t t0c = pT0[ic], t0l = pT0[il], t0r = pT0[ir];
			const int16_t t0u = pT0[iu], t0d = pT0[id];
			const int16_t t1c = pT1[ic];
			if (t0c == NODATA || t0l == NODATA || t0r == NODATA ||
				t0u == NODATA || t0d == NODATA || t1c == NODATA)
			{
				FL.pFlowU[ic]		= NAN;
				FL.pFlowV[ic]		= NAN;
				FL.pMagnitude[ic]	= NAN;
				continue;
			}
			const float fT0l = t0l * scl, fT0r = t0r * scl;
			const float fT0u = t0u * scl, fT0d = t0d * scl;
			const float fT0c = t0c * scl, fT1c = t1c * scl;
			const float Ix = (fT0r - fT0l) * 0.5f;
			const float Iy = (fT0u - fT0d) * 0.5f;	// 北向き正（SIMD版と同方向）
			const float It = fT1c - fT0c;
			const float denom = Ix * Ix + Iy * Iy + alpha_sq;
			FL.pFlowU[ic]		= -It * Ix / denom;
			FL.pFlowV[ic]		= -It * Iy / denom;
			FL.pMagnitude[ic]	= sqrtf(Ix * Ix + Iy * Iy);
		}
	}

	// 発散・渦度（共通 SIMD ヘルパーへ委譲、VER.0.4.6.167）
	CalcDivergVorticitySIMD(DEM, FL);
	AN.nFgFlow	= 1;			// ベクトル解析完了
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	Calc3PointGradientFlow
// [機能]	3時間平面を使った勾配法オプティカルフロー
//			時間差分を2次精度中心差分で計算
//
//	使用スライス:
//	  idx_order[0] = t+1（最新）
//	  idx_order[1] = t	 （中間）
//	  idx_order[2] = t-1 （最古）
//
//	空間勾配（3スライス平均で精度向上）:
//	  Ix = ((T1[x+1]-T1[x-1]) + (T0[x+1]-T0[x-1]) + (Tm[x+1]-Tm[x-1])) / 6
//	  Iy = 同様
//
//	時間差分（2次精度中心差分）:
//	  It = (T[t+1] - T[t-1]) / 2 = (t+1スライス - t-1スライス) / 2
//
//	拘束方程式: Ix*u + Iy*v + It = 0
//	解:
//	  u = -It * Ix / (Ix² + Iy² + α²)
//	  v = -It * Iy / (Ix² + Iy² + α²)
//
// [引数]	DEM	 : DEMデータ
//			AN 	 : DataAnal（mShtTemp, idx_order参照）
//			FL	 : 出力先（InitFlow済み）
//			alpha_sq : 正則化パラメータ
// [備考]	nShtTempSlots >= 3 が前提（PARALLEL_SLICES>=2 設定時）
//			2時間平面版(CalcGradientFlow)より時間差分が高精度
//			※ 現在無効化（評価上2点法が優勢）— 有効化は amt.cpp 内の false ガードを変更
// [作成]	2026/03/21	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void Calc3PointGradientFlow(
	const DataDEM&	DEM,
	DataAnal&		AN,
	DataFlow&		FL,
	float	  		alpha_sq
)
{
	// 3スライス取得
	const int16_t* pT1	= AN.ring.mShtTemp[AN.ring.idx_order[0]]; // t+1（最新）
	const int16_t* pT0	= AN.ring.mShtTemp[AN.ring.idx_order[1]]; // t  （中間）
	const int16_t* pTm1 = AN.ring.mShtTemp[AN.ring.idx_order[2]]; // t-1（最古）

	const int	  W    = DEM.nAlignedWidth;
	const int	  H    = DEM.nHeight;
	const int	  nW   = DEM.nWidth;
	const float   scl  = HSS_GRD_RES_TEMP;
	const int16_t ND   = SHRT_MIN;

	#pragma omp parallel for schedule(static)
	for (int y = 1; y < H - 1; y++)
	{
		int x;
		for (x = 1; x < nW - 16; x += 16)
		{
			size_t ic = (size_t)y * W + x;
			size_t il = ic - 1;
			size_t ir = ic + 1;
			size_t iu = ic - W;
			size_t id = ic + W;

			// 3スライス分ロード（各6本）
			__m256i vT1c16	= _mm256_loadu_si256((__m256i*)&pT1 [ic]);
			__m256i vT1l16	= _mm256_loadu_si256((__m256i*)&pT1 [il]);
			__m256i vT1r16	= _mm256_loadu_si256((__m256i*)&pT1 [ir]);
			__m256i vT1u16	= _mm256_loadu_si256((__m256i*)&pT1 [iu]);
			__m256i vT1d16	= _mm256_loadu_si256((__m256i*)&pT1 [id]);

			__m256i vT0c16	= _mm256_loadu_si256((__m256i*)&pT0 [ic]);
			__m256i vT0l16	= _mm256_loadu_si256((__m256i*)&pT0 [il]);
			__m256i vT0r16	= _mm256_loadu_si256((__m256i*)&pT0 [ir]);
			__m256i vT0u16	= _mm256_loadu_si256((__m256i*)&pT0 [iu]);
			__m256i vT0d16	= _mm256_loadu_si256((__m256i*)&pT0 [id]);

			__m256i vTm1c16 = _mm256_loadu_si256((__m256i*)&pTm1[ic]);
			__m256i vTm1l16 = _mm256_loadu_si256((__m256i*)&pTm1[il]);
			__m256i vTm1r16 = _mm256_loadu_si256((__m256i*)&pTm1[ir]);
			__m256i vTm1u16 = _mm256_loadu_si256((__m256i*)&pTm1[iu]);
			__m256i vTm1d16 = _mm256_loadu_si256((__m256i*)&pTm1[id]);

			// NODATAマスク（全15点）
			__m512i vND = _mm512_set1_epi32((int32_t)ND);
			auto neq = [&](__m256i v) -> __mmask16 {
				return _mm512_cmpneq_epi32_mask(
					_mm512_cvtepi16_epi32(v), vND);
			};
			__mmask16 mValid =
				neq(vT1c16)  & neq(vT1l16)	& neq(vT1r16)  &
				neq(vT1u16)  & neq(vT1d16)	&
				neq(vT0l16)  & neq(vT0r16)	&
				neq(vT0u16)  & neq(vT0d16)	&
				neq(vTm1c16) & neq(vTm1l16) & neq(vTm1r16) &
				neq(vTm1u16) & neq(vTm1d16);

			// INT16→float変換
			const __m512 vscl = _mm512_set1_ps(scl);
			auto toF = [&](__m256i v) -> __m512 {
				return _mm512_mul_ps(
					_mm512_cvtepi32_ps(_mm512_cvtepi16_epi32(v)), vscl);
			};

			__m512 fT1c  = toF(vT1c16);
			__m512 fT1l  = toF(vT1l16);  __m512 fT1r  = toF(vT1r16);
			__m512 fT1u  = toF(vT1u16);  __m512 fT1d  = toF(vT1d16);
			__m512 fT0l  = toF(vT0l16);  __m512 fT0r  = toF(vT0r16);
			__m512 fT0u  = toF(vT0u16);  __m512 fT0d  = toF(vT0d16);
			__m512 fTm1c = toF(vTm1c16);
			__m512 fTm1l = toF(vTm1l16); __m512 fTm1r = toF(vTm1r16);
			__m512 fTm1u = toF(vTm1u16); __m512 fTm1d = toF(vTm1d16);

			// 空間勾配（3スライス平均、1/6スケール）
			const __m512 v1_6 = _mm512_set1_ps(1.0f / 6.0f);
			__m512 vIx = _mm512_mul_ps(
				_mm512_add_ps(
					_mm512_add_ps(
						_mm512_sub_ps(fT1r,  fT1l),
						_mm512_sub_ps(fT0r,  fT0l)),
					_mm512_sub_ps(fTm1r, fTm1l)),
				v1_6);
			__m512 vIy = _mm512_mul_ps(
				_mm512_add_ps(
					_mm512_add_ps(
						_mm512_sub_ps(fT1u,  fT1d),
						_mm512_sub_ps(fT0u,  fT0d)),	// ← 北向き正
					_mm512_sub_ps(fTm1u, fTm1d)),
				v1_6);

			// 時間差分（2次精度中心差分）
			// It = (T[t+1] - T[t-1]) / 2
			__m512 vIt = _mm512_mul_ps(
				_mm512_sub_ps(fT1c, fTm1c),
				_mm512_set1_ps(0.5f));

			// フローベクトル
			__m512 vDenom = _mm512_fmadd_ps(vIx, vIx,
							_mm512_fmadd_ps(vIy, vIy,
							_mm512_set1_ps(alpha_sq)));
			__m512 vNegIt = _mm512_mul_ps(vIt, _mm512_set1_ps(-1.0f));
			__m512 vU = _mm512_div_ps(_mm512_mul_ps(vNegIt, vIx), vDenom);
			__m512 vV = _mm512_div_ps(_mm512_mul_ps(vNegIt, vIy), vDenom);
			__m512 vMag = _mm512_sqrt_ps(
				_mm512_fmadd_ps(vIx, vIx, _mm512_mul_ps(vIy, vIy)));

			// NODATAをNaNで埋める
			__m512 vNaN = _mm512_set1_ps(NAN);
			vU	 = _mm512_mask_mov_ps(vNaN, mValid, vU);
			vV	 = _mm512_mask_mov_ps(vNaN, mValid, vV);
			vMag = _mm512_mask_mov_ps(vNaN, mValid, vMag);

			_mm512_storeu_ps(&FL.pFlowU[ic],	 vU);
			_mm512_storeu_ps(&FL.pFlowV[ic],	 vV);
			_mm512_storeu_ps(&FL.pMagnitude[ic], vMag);
		}
		// 末端残部スカラーフォールバック（VER.0.4.6.167、7-7対応）
		for (; x < nW - 1; x++)
		{
			const size_t ic = (size_t)y * W + x;
			const size_t il = ic - 1, ir = ic + 1;
			const size_t iu = ic - W, id = ic + W;
			// 3スライス×5点 + t-1/t+1中央 = 15点
			const int16_t t1c = pT1 [ic], t1l = pT1 [il], t1r = pT1 [ir];
			const int16_t t1u = pT1 [iu], t1d = pT1 [id];
			const int16_t t0l = pT0 [il], t0r = pT0 [ir];
			const int16_t t0u = pT0 [iu], t0d = pT0 [id];
			const int16_t tmc = pTm1[ic], tml = pTm1[il], tmr = pTm1[ir];
			const int16_t tmu = pTm1[iu], tmd = pTm1[id];
			if (t1c == ND || t1l == ND || t1r == ND || t1u == ND || t1d == ND ||
				t0l == ND || t0r == ND || t0u == ND || t0d == ND ||
				tmc == ND || tml == ND || tmr == ND || tmu == ND || tmd == ND)
			{
				FL.pFlowU[ic]		= NAN;
				FL.pFlowV[ic]		= NAN;
				FL.pMagnitude[ic]	= NAN;
				continue;
			}
			const float Ix = ((t1r - t1l) + (t0r - t0l) + (tmr - tml)) * scl / 6.0f;
			const float Iy = ((t1u - t1d) + (t0u - t0d) + (tmu - tmd)) * scl / 6.0f;
			const float It = (t1c - tmc) * scl * 0.5f;
			const float denom = Ix * Ix + Iy * Iy + alpha_sq;
			FL.pFlowU[ic]		= -It * Ix / denom;
			FL.pFlowV[ic]		= -It * Iy / denom;
			FL.pMagnitude[ic]	= sqrtf(Ix * Ix + Iy * Iy);
		}
	}

	// 発散・渦度（共通 SIMD ヘルパーへ委譲、VER.0.4.6.167）
	CalcDivergVorticitySIMD(DEM, FL);
	AN.nFgFlow	= 1;			// ベクトル解析完了
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CalcHornSchunckFlow
// [機能]	Horn-Schunck法オプティカルフロー（反復法）
//			局所勾配法より滑らかなフロー場を生成
// [引数]	DEM		 : DEMデータ
//			AN 		 : DataAnal（mShtTemp, idx_order参照）
//			FL		 : 出力先（InitFlow済み。計算中はpMagnitude/pDiverg/pVorticityをIx/Iy/It作業面として流用）
//			alpha_sq : 正則化パラメータ（大きいほど滑らか、推奨:1.0〜100.0）
//			nIter	 : 反復回数（推奨:32〜128）
// [備考]	idx_order[0]=t1（最新）、idx_order[1]=t0（1ステップ前）
//			収束判定なし（固定反復）→速度優先
//			pMagnitude/pDiverg/pVorticity は関数正常終了後に出力面へ復元される
// [作成]	2026/03/21	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void CalcHornSchunckFlow(
	const DataDEM&	DEM,
	DataAnal&		AN,
	DataFlow&		FL,
	float			alpha_sq,
	int 			nIter
)
{
	const int16_t* pT0 = AN.ring.mShtTemp[AN.ring.idx_order[1]];
	const int16_t* pT1 = AN.ring.mShtTemp[AN.ring.idx_order[0]];

	const int	W	= DEM.nAlignedWidth;
	const int	H	= DEM.nHeight;
	const int	nW	= DEM.nWidth;
	const float scl = HSS_GRD_RES_TEMP;
	const int16_t NODATA = SHRT_MIN;

	if (!pT0 || !pT1 || !FL.pFlowU || !FL.pFlowV || !FL.pMagnitude || !FL.pDiverg || !FL.pVorticity)
	{
		return;
	}

	// 作業バッファ（1反復前のU/Vを保持）。作業面流用を開始する前に確保し、失敗時の途中状態を避ける。
	size_t total = DEM.total_allocated_pix;
	float* pUold = (float*)_mm_malloc(total * sizeof(float), 64);
	float* pVold = (float*)_mm_malloc(total * sizeof(float), 64);
	if (!pUold || !pVold)
	{
		if (pUold) _mm_free(pUold);
		if (pVold) _mm_free(pVold);
		PRINTF("CalcHornSchunckFlow: alloc failed\n");
		return;
	}

	// ---------------------------------------------------------------------------------------------
	// 事前計算: ここから CalcDivergVorticitySIMD 完了まで、FL.pMagnitude/pDiverg/pVorticity
	// は Ix/Iy/It 作業面として流用する。途中状態を出力面として参照してはならない。
	// ---------------------------------------------------------------------------------------------
	float* pIx = FL.pMagnitude;		// 作業バッファ
	float* pIy = FL.pDiverg;			// 作業バッファ
	float* pIt = FL.pVorticity;		// 作業バッファ

	#pragma omp parallel for schedule(static)
	for (int y = 1; y < H - 1; y++)
	{
		for (int x = 1; x < nW - 1; x++)
		{
			size_t ic = (size_t)y * W + x;
			size_t il = ic - 1;
			size_t ir = ic + 1;
			size_t iu = ic - W;
			size_t id = ic + W;

			int16_t t0c = pT0[ic], t0l = pT0[il], t0r = pT0[ir];
			int16_t t0u = pT0[iu], t0d = pT0[id];
			int16_t t1c = pT1[ic];

			// NODATAチェック
			if (t0c == NODATA || t0l == NODATA || t0r == NODATA ||
				t0u == NODATA || t0d == NODATA || t1c == NODATA)
			{
				pIx[ic] = NAN;
				pIy[ic] = NAN;
				pIt[ic] = NAN;
				continue;
			}

			pIx[ic] = (t0r - t0l) * 0.5f * scl;
			// Iy: 画面上方=北（iu=ic-W は緯度大、dResY<0 のため）。
			// 「北のT - 南のT」= ∂T/∂y（y を北向き正で定義）。中央差分で 0.5f * 1/Δy 倍。
			pIy[ic] = (t0u - t0d) * 0.5f * scl; // 北向き正
			pIt[ic] = (t1c - t0c) * scl;
		}
	}

	// ---------------------------------------------------------------------------------------------
	// U/V を局所勾配法で初期化（反復の初期値）
	// ---------------------------------------------------------------------------------------------
	#pragma omp parallel for schedule(static)
	for (int y = 1; y < H - 1; y++)
	{
		for (int x = 1; x < nW - 1; x++)
		{
			size_t ic = (size_t)y * W + x;
			float ix = pIx[ic], iy = pIy[ic], it = pIt[ic];
			if (isnan(ix))
			{
				FL.pFlowU[ic] = NAN;
				FL.pFlowV[ic] = NAN;
				continue;
			}
			float denom = alpha_sq + ix*ix + iy*iy;
			FL.pFlowU[ic] = -it * ix / denom;
			FL.pFlowV[ic] = -it * iy / denom;
		}
	}

	// ---------------------------------------------------------------------------------------------
	// Horn-Schunck 反復
	// ---------------------------------------------------------------------------------------------
	// 2組の面を交互に読み書きし、反復ごとのコピーを省く（更新しない画素は両方に初期値が残る）
	memcpy(pUold, FL.pFlowU, total * sizeof(float));
	memcpy(pVold, FL.pFlowV, total * sizeof(float));
	#pragma omp parallel
	{
		float*	pS[2]	= { pUold, FL.pFlowU };
		float*	pT[2]	= { pVold, FL.pFlowV };
		const __m512	vA		= _mm512_set1_ps(alpha_sq);
		const __m512	v1		= _mm512_set1_ps(1.0f);
		for (int iter = 0; iter < nIter; iter++)
		{
			// 偶数回目は old→Flow、奇数回目は Flow→old
			const float* __restrict	uo	= pS[iter & 1];
			const float* __restrict	vo	= pT[iter & 1];
			float* __restrict		un	= pS[(iter & 1) ^ 1];
			float* __restrict		vn	= pT[(iter & 1) ^ 1];
			#pragma omp for schedule(static)
			for (int y = 1; y < H - 1; y++)
			{
				for (int x = 1; x < nW - 1; x += 16)
				{
					const size_t	ic	= (size_t)y * W + x;
					const int		rem	= nW - 1 - x;
					const __mmask16	mk	= rem >= 16 ? (__mmask16)0xFFFF : (__mmask16)((1u << rem) - 1);
					const __m512	ix	= _mm512_maskz_loadu_ps(mk, pIx + ic);
					const __mmask16	ma	= _mm512_mask_cmp_ps_mask(mk, ix, ix, _CMP_ORD_Q);
					if (!ma)
					{
						continue;
					}
					// 近傍4点の平均（NaNは除外）
					__m512	su	= _mm512_setzero_ps();
					__m512	sv	= _mm512_setzero_ps();
					__m512	n	= _mm512_setzero_ps();
					const size_t	nb[4] = { ic - 1, ic + 1, ic - W, ic + W };
					for (int k = 0; k < 4; k++)
					{
						const __m512	u	= _mm512_maskz_loadu_ps(mk, uo + nb[k]);
						const __m512	v	= _mm512_maskz_loadu_ps(mk, vo + nb[k]);
						const __mmask16	mo	= _mm512_mask_cmp_ps_mask(ma, u, v, _CMP_ORD_Q);
						su	= _mm512_mask_add_ps(su, mo, su, u);
						sv	= _mm512_mask_add_ps(sv, mo, sv, v);
						n	= _mm512_mask_add_ps(n, mo, n, v1);
					}
					const __mmask16	mn	= _mm512_mask_cmp_ps_mask(ma, n, _mm512_setzero_ps(), _CMP_GT_OQ);
					const __m512	ub	= _mm512_div_ps(su, n);
					const __m512	vb	= _mm512_div_ps(sv, n);
					const __m512	iy	= _mm512_maskz_loadu_ps(mk, pIy + ic);
					const __m512	it	= _mm512_maskz_loadu_ps(mk, pIt + ic);
					const __m512	P	= _mm512_add_ps(_mm512_add_ps(_mm512_mul_ps(ix, ub), _mm512_mul_ps(iy, vb)), it);
					const __m512	D	= _mm512_add_ps(_mm512_add_ps(vA, _mm512_mul_ps(ix, ix)), _mm512_mul_ps(iy, iy));
					const __m512	q	= _mm512_div_ps(P, D);
					_mm512_mask_storeu_ps(un + ic, mn, _mm512_sub_ps(ub, _mm512_mul_ps(ix, q)));
					_mm512_mask_storeu_ps(vn + ic, mn, _mm512_sub_ps(vb, _mm512_mul_ps(iy, q)));
				}
			}
		}
	}
	// 偶数回の反復では最後の結果が old 側にあるので戻す
	if ((nIter & 1) == 0)
	{
		memcpy(FL.pFlowU, pUold, total * sizeof(float));
		memcpy(FL.pFlowV, pVold, total * sizeof(float));
	}

	_mm_free(pUold);
	_mm_free(pVold);

	// magnitude(|∇T|)復元（VER.0.4.6.413、7-2）------------------------------------------------------
	// pMagnitude は Ix の作業バッファに流用していたため、pDiverg(=pIy) が CalcDivergVorticitySIMD で
	// 上書きされる前に sqrt(Ix²+Iy²) を確定する（CalcGradientFlow の magnitude と同義に統一）
	#pragma omp parallel for schedule(static)
	for (int y = 1; y < H - 1; y++)
	{
		for (int x = 1; x < nW - 1; x++)
		{
			const size_t ic = (size_t)y * W + x;
			const float  ix = pIx[ic];				// pIx == FL.pMagnitude
			if (isnan(ix))
			{
				continue;
			}
			const float  iy = pIy[ic];				// pIy == FL.pDiverg
			FL.pMagnitude[ic] = sqrtf(ix * ix + iy * iy);
		}
	}

	// 外周1px再NaN化（8-4）------------------------------------------------------------------------
	// HSでは pMagnitude を Ix 作業バッファに流用したため、InitFlow の事前NaN初期化が外周でも消えている。
	// |∇T| は外周1pxで定義できないため、U/V/Diverg/Vorticity と同じ外周NaN規約に統一する。
	#pragma omp parallel for schedule(static)
	for (int x = 0; x < nW; x++)
	{
		FL.pMagnitude[(size_t)0       * W + x] = NAN;
		FL.pMagnitude[(size_t)(H - 1) * W + x] = NAN;
	}
	for (int y = 0; y < H; y++)
	{
		FL.pMagnitude[(size_t)y * W + 0]        = NAN;
		FL.pMagnitude[(size_t)y * W + (nW - 1)] = NAN;
	}

	// 発散・渦度計算（共通 SIMD ヘルパーへ委譲、VER.0.4.6.167）
	// ここで pDiverg/pVorticity が出力値へ戻り、pMagnitude と合わせて3面の復元が完了する。
	CalcDivergVorticitySIMD(DEM, FL);
	AN.nFgFlow	= 1;			// ベクトル解析完了
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	End of Code
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
