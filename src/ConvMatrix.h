#pragma once
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	ファイル名	: ConvMatrix.h
//	目的		: float→int16/uint16/uint8 汎用変換（AVX-512対応）
//	作成		: 2026/03/29	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#include <immintrin.h>
#include <stdint.h>
#include <math.h>

//---------------------------------------------------------------------------------------------------------------------
//	目的:	float⇒int16/uint16/uint8変換用構造体
//---------------------------------------------------------------------------------------------------------------------

// 変換元データ型（VER.0.4.6.170、1-5対応）。
// 従来は fSrcData / pShtSrcData の nullptr 排他判定だったが、意図を明示するため enum 化。
// 値0 = float (デフォルト、memset(0)整合) / 値1 = int16(×HSS_GRD_FAC_TEMP) スケール済。
typedef enum {
	CM_SRC_FLOAT        = 0,		// fSrcData (float*) を使用（デフォルト）
	CM_SRC_INT16_SCALED = 1			// pShtSrcData (int16_t*) を使用、内部で *fShtFacTemp して float 復元
} ConvMatrixSrcType;

// ConvMatrixFloat2Int16/Uint16/Uint8 の mode（SIMD使用、VER.0.4.6.174、3-5対応）。
// 関数シグネチャは int のまま（C スタイル維持）、呼出側で enum 名を使い意図を明示する。
typedef enum {
	CONV_SCALAR = 0,				// スカラー処理
	CONV_SIMD   = 1					// AVX-512処理
} ConvSimdMode;

typedef struct {
	int					nWidth;				// 変換幅（有効ピクセル数）
	int					nHeight;			// 変換高
	int					nAlignedWidth;		// 変換元データの行アラインメント（float/int16単位）
	ConvMatrixSrcType	nSrcType;			// 変換元データ型（CM_SRC_FLOAT/CM_SRC_INT16_SCALED、VER.0.4.6.170）
	float*				fSrcData;			// 変換元データ（float）※nSrcType==CM_SRC_FLOAT時に参照
	int16_t*			pShtSrcData;		// 変換元データ（int16）※nSrcType==CM_SRC_INT16_SCALED時に参照
											// int16値は実温度×HSS_GRD_FAC_TEMP、INT16_MIN=無効
											// fMin/fMax/fOffset/fScaleはfloat換算後の気温値で指定
											// （内部で /HSS_GRD_FAC_TEMP 変換して適用）
	float				fScale;				// 格納時に乗ずる係数
	float				fMin;				// 元データでクリッピングする下限（fInv値は除外）
	float				fMax;				// 元データでクリッピングする上限
	float				fOffset;			// 変換前に減算するオフセット（(v-fOffset)*fScale、0=無効）
											// 例: fMin=-40, fMax=40, fOffset=-40, fScale=255/80 → -40℃→0, +40℃→255
	float				fInv;				// 無効データ識別値（CM_SRC_FLOAT時のみ参照、INT16はINT16_MIN固定）
	int					nInvVal;			// 無効データの場合の変換後の値
	float				fShtFacTemp;		// CM_SRC_INT16_SCALED時の逆スケール係数（=1.0f/HSS_GRD_FAC_TEMP）
	int					nUseSIMD;			// PNG出力時のSIMD使用（0:非SIMD、1:SIMD。SavePNG16/8で分岐、VER.0.4.6.174、2-5対応）
} ConvMatrixParam;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	ConvMatrixFloat2Int16
// [機能]	float → int16 変換
//			fScale=10.0f, fMin=-50.0f, fMax=50.0f の場合: -50℃→-500, 50℃→500
//			NaN・fInv → nInvVal（例: SHRT_MIN=-32768）
// [引数]	DAT				: 変換条件＆入力データ
//			mode			: SIMD使用（ConvSimdMode: CONV_SIMD=AVX-512 / CONV_SCALAR=スカラー）
//			pDst			: 出力先（int16）
//			nDstAlignedWidth: 出力先の行アラインメント（int16単位）
// [戻値]	0:正常 -1:異常
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int ConvMatrixFloat2Int16(
	const ConvMatrixParam&	DAT,
	int						mode,
	int16_t*				pDst,
	int						nDstAlignedWidth
)
{
	// CM_SRC_FLOAT 用関数。CM_SRC_INT16_SCALED は ConvMatrixShtInt162Uint8（または別関数）で処理。
	if (DAT.nSrcType != CM_SRC_FLOAT || !DAT.fSrcData || !pDst)
	{
		return -1;
	}

	const int	nW		= DAT.nWidth;
	const int	nH		= DAT.nHeight;
	const int	nSrcAl	= DAT.nAlignedWidth;
	const int16_t invVal = (int16_t)DAT.nInvVal;

	// AVX-512版================================================================================
	if (mode == 1)
	{
		const __m512	v_scale		= _mm512_set1_ps(DAT.fScale);
		const __m512	v_min		= _mm512_set1_ps(DAT.fMin);
		const __m512	v_max		= _mm512_set1_ps(DAT.fMax);
		const __m512	v_inv		= _mm512_set1_ps(DAT.fInv);
		const __m512	v_invF		= _mm512_set1_ps((float)DAT.nInvVal);

		for (int y = 0; y < nH; y++)
		{
			const float*	src = DAT.fSrcData + (size_t)y * nSrcAl;
			int16_t*		dst = pDst          + (size_t)y * nDstAlignedWidth;
			int x = 0;

			for (; x <= nW - 16; x += 16)
			{
				__m512		v_src		= _mm512_loadu_ps(&src[x]);
				__mmask16	nan_mask	= _mm512_cmp_ps_mask(v_src, v_src, _CMP_UNORD_Q);
				__mmask16	inv_mask	= _mm512_cmpeq_ps_mask(v_src, v_inv);

				// clamp → scale-------------------------------------------------------------------
				__m512		v_res		= _mm512_min_ps(_mm512_max_ps(v_src, v_min), v_max);
				v_res					= _mm512_mul_ps(v_res, v_scale);

				// NaN・inv → nInvVal（scale後のv_resに上書き）------------------------------------
				v_res = _mm512_mask_mov_ps(v_res, nan_mask, v_invF);
				v_res = _mm512_mask_mov_ps(v_res, inv_mask, v_invF);

				// float → int32 → int16（飽和変換）----------------------------------------------
				__m512i v_i32	= _mm512_cvtps_epi32(v_res);
				__m256i v_i16	= _mm512_cvtsepi32_epi16(v_i32);	// 符号付き飽和変換

				_mm256_storeu_si256((__m256i*)&dst[x], v_i16);
			}
			// 端数
			for (; x < nW; x++)
			{
				float v = src[x];
				if (!isfinite(v) || v == DAT.fInv)
				{
					dst[x] = invVal;
					continue;
				}
				v = fminf(fmaxf(v, DAT.fMin), DAT.fMax);
				// floatでクリップしてから int 化（v*fScale が int32 範囲外時の UB 回避）
				float scaled = v * DAT.fScale;
				scaled = fminf(fmaxf(scaled, -32768.0f), 32767.0f);
				dst[x] = (int16_t)scaled;
			}
			// パディングをnInvValで埋める
			for (int x2 = nW; x2 < nDstAlignedWidth; x2++)
			{
				dst[x2] = invVal;
			}
		}
	}
	// スカラー版===================================================================================
	else
	{
		for (int y = 0; y < nH; y++)
		{
			const float*	src = DAT.fSrcData + (size_t)y * nSrcAl;
			int16_t*		dst = pDst          + (size_t)y * nDstAlignedWidth;
			for (int x = 0; x < nW; x++)
			{
				float v = src[x];
				if (!isfinite(v) || v == DAT.fInv)
				{
					dst[x] = invVal;
					continue;
				}
				v = fminf(fmaxf(v, DAT.fMin), DAT.fMax);
				// floatでクリップしてから int 化（v*fScale が int32 範囲外時の UB 回避）
				float scaled = v * DAT.fScale;
				scaled = fminf(fmaxf(scaled, -32768.0f), 32767.0f);
				dst[x] = (int16_t)scaled;
			}
			// パディングをnInvValで埋める
			for (int x2 = nW; x2 < nDstAlignedWidth; x2++)
			{
				dst[x2] = invVal;
			}
		}
	}
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	ConvMatrixFloat2Uint16
// [機能]	float → uint16 変換
//			fScale=65535.0f, fMin=0.0f, fMax=1.0f の場合: 確率0→0, 1→65535
//			NaN・fInv → nInvVal（例: 0 or 65535）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int ConvMatrixFloat2Uint16(
	const ConvMatrixParam&	DAT,
	int						mode,
	uint16_t*				pDst,
	int						nDstAlignedWidth
)
{
	// CM_SRC_FLOAT 用関数。
	if (DAT.nSrcType != CM_SRC_FLOAT || !DAT.fSrcData || !pDst)
	{
		return -1;
	}

	const int		nW		= DAT.nWidth;
	const int		nH		= DAT.nHeight;
	const int		nSrcAl	= DAT.nAlignedWidth;
	const uint16_t	invVal	= (uint16_t)(uint32_t)DAT.nInvVal;

	// AVX-512版================================================================================
	if (mode == 1)
	{
		const __m512	v_scale	= _mm512_set1_ps(DAT.fScale);
		const __m512	v_min	= _mm512_set1_ps(DAT.fMin);
		const __m512	v_max	= _mm512_set1_ps(DAT.fMax);
		const __m512	v_inv	= _mm512_set1_ps(DAT.fInv);
		const __m512	v_invF	= _mm512_set1_ps((float)(uint32_t)DAT.nInvVal);

		for (int y = 0; y < nH; y++)
		{
			const float*	src = DAT.fSrcData + (size_t)y * nSrcAl;
			uint16_t*		dst = pDst          + (size_t)y * nDstAlignedWidth;
			int x = 0;

			for (; x <= nW - 16; x += 16)
			{
				__m512		v_src		= _mm512_loadu_ps(&src[x]);
				__mmask16	nan_mask	= _mm512_cmp_ps_mask(v_src, v_src, _CMP_UNORD_Q);
				__mmask16	inv_mask	= _mm512_cmpeq_ps_mask(v_src, v_inv);

				__m512		v_res		= _mm512_min_ps(_mm512_max_ps(v_src, v_min), v_max);
				v_res					= _mm512_mul_ps(v_res, v_scale);
				v_res = _mm512_mask_mov_ps(v_res, nan_mask, v_invF);
				v_res = _mm512_mask_mov_ps(v_res, inv_mask, v_invF);

				__m512i v_i32	= _mm512_cvtps_epu32(v_res);			// float→uint32
				__m256i v_u16	= _mm512_cvtusepi32_epi16(v_i32);		// uint32→uint16飽和

				_mm256_storeu_si256((__m256i*)&dst[x], v_u16);
			}
			for (; x < nW; x++)
			{
				float v = src[x];
				if (!isfinite(v) || v == DAT.fInv)
				{
					dst[x] = invVal;
					continue;
				}
				v = fminf(fmaxf(v, DAT.fMin), DAT.fMax);
				// floatでクリップしてから uint 化（v*fScale が範囲外時の UB 回避）
				float scaled = v * DAT.fScale;
				scaled = fminf(fmaxf(scaled, 0.0f), 65535.0f);
				dst[x] = (uint16_t)scaled;
			}
			// パディングをnInvValで埋める
			for (int x2 = nW; x2 < nDstAlignedWidth; x2++)
			{
				dst[x2] = invVal;
			}
		}
	}
	// スカラー版===================================================================================
	else
	{
		for (int y = 0; y < nH; y++)
		{
			const float*	src = DAT.fSrcData + (size_t)y * nSrcAl;
			uint16_t*		dst = pDst          + (size_t)y * nDstAlignedWidth;
			for (int x = 0; x < nW; x++)
			{
				float v = src[x];
				if (!isfinite(v) || v == DAT.fInv)
				{
					dst[x] = invVal;
					continue;
				}
				v = fminf(fmaxf(v, DAT.fMin), DAT.fMax);
				// floatでクリップしてから uint 化（v*fScale が範囲外時の UB 回避）
				float scaled = v * DAT.fScale;
				scaled = fminf(fmaxf(scaled, 0.0f), 65535.0f);
				dst[x] = (uint16_t)scaled;
			}
			// パディングをnInvValで埋める
			for (int x2 = nW; x2 < nDstAlignedWidth; x2++)
			{
				dst[x2] = invVal;
			}
		}
	}
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	ConvMatrixFloat2Uint8
// [機能]	float → uint8 変換
//			fScale=250.0f, fMin=0.0f, fMax=1.0f の場合: 確率0→0, 1→250
//			NaN・fInv → nInvVal（例: 255）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int ConvMatrixFloat2Uint8(
	const ConvMatrixParam&	DAT,
	int						mode,
	uint8_t*				pDst,
	int						nDstAlignedWidth
)
{
	// CM_SRC_FLOAT 用関数。
	if (DAT.nSrcType != CM_SRC_FLOAT || !DAT.fSrcData || !pDst)
	{
		return -1;
	}

	const int		nW		= DAT.nWidth;
	const int		nH		= DAT.nHeight;
	const int		nSrcAl	= DAT.nAlignedWidth;
	const uint8_t	invVal	= (uint8_t)(uint32_t)DAT.nInvVal;

	// AVX-512版================================================================================
	if (mode == 1)
	{
		const __m512	v_scale	= _mm512_set1_ps(DAT.fScale);
		const __m512	v_min	= _mm512_set1_ps(DAT.fMin);
		const __m512	v_max	= _mm512_set1_ps(DAT.fMax);
		const __m512	v_inv	= _mm512_set1_ps(DAT.fInv);
		const __m512	v_invF	= _mm512_set1_ps((float)(uint32_t)DAT.nInvVal);

		for (int y = 0; y < nH; y++)
		{
			const float*	src = DAT.fSrcData + (size_t)y * nSrcAl;
			uint8_t*		dst = pDst          + (size_t)y * nDstAlignedWidth;
			int x = 0;

			for (; x <= nW - 16; x += 16)
			{
				__m512		v_src		= _mm512_loadu_ps(&src[x]);
				__mmask16	nan_mask	= _mm512_cmp_ps_mask(v_src, v_src, _CMP_UNORD_Q);
				__mmask16	inv_mask	= _mm512_cmpeq_ps_mask(v_src, v_inv);

				__m512		v_res		= _mm512_min_ps(_mm512_max_ps(v_src, v_min), v_max);
				v_res					= _mm512_mul_ps(v_res, v_scale);
				v_res = _mm512_mask_mov_ps(v_res, nan_mask, v_invF);
				v_res = _mm512_mask_mov_ps(v_res, inv_mask, v_invF);

				__m512i v_i32	= _mm512_cvtps_epu32(v_res);
				__m256i v_u16	= _mm512_cvtusepi32_epi16(v_i32);		// uint32→uint16飽和
				__m128i v_u8	= _mm256_cvtusepi16_epi8(v_u16);		// uint16→uint8飽和

				_mm_storeu_si128((__m128i*)&dst[x], v_u8);
			}
			for (; x < nW; x++)
			{
				float v = src[x];
				if (!isfinite(v) || v == DAT.fInv)
				{
					dst[x] = invVal;
					continue;
				}
				v = fminf(fmaxf(v, DAT.fMin), DAT.fMax);
				uint32_t u = (uint32_t)(v * DAT.fScale);
				dst[x] = (uint8_t)(u > 255 ? 255 : u);
			}
			// パディングをnInvValで埋める
			for (int x2 = nW; x2 < nDstAlignedWidth; x2++)
			{
				dst[x2] = invVal;
			}
		}
	}
	// スカラー版===================================================================================
	else
	{
		for (int y = 0; y < nH; y++)
		{
			const float*	src = DAT.fSrcData + (size_t)y * nSrcAl;
			uint8_t*		dst = pDst          + (size_t)y * nDstAlignedWidth;
			for (int x = 0; x < nW; x++)
			{
				float v = src[x];
				if (!isfinite(v) || v == DAT.fInv)
				{
					dst[x] = invVal;
					continue;
				}
				v = fminf(fmaxf(v, DAT.fMin), DAT.fMax);
				uint32_t u = (uint32_t)(v * DAT.fScale);
				dst[x] = (uint8_t)(u > 255 ? 255 : u);
			}
			// パディングをnInvValで埋める
			for (int x2 = nW; x2 < nDstAlignedWidth; x2++)
			{
				dst[x2] = invVal;
			}
		}
	}
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	ConvMatrixInt162Uint8
// [機能]	int16（温度×FAC_TEMP）→ uint8 変換
//			DAT.fMin/fMax/fOffset/fScale は float換算後の気温値で指定
//			INT16_MIN → nInvVal（例: 255）
//			変換式: v_float = sht * fShtFacTemp
//			        idx = (v_float - fOffset) * fScale  → クリップ → uint8
// [引数]	DAT				: 変換条件（fSrcData不使用、pShtSrcData使用）
//			pDst			: 出力先（uint8）
//			nDstAlignedWidth: 出力先の行アラインメント（uint8単位）
// [戻値]	0:正常 -1:異常
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int ConvMatrixInt162Uint8(
	const ConvMatrixParam&	DAT,
	uint8_t*				pDst,
	int						nDstAlignedWidth
)
{
	// CM_SRC_INT16_SCALED 専用関数。
	if (DAT.nSrcType != CM_SRC_INT16_SCALED || !DAT.pShtSrcData || !pDst)
	{
		return -1;
	}

	const int		nW		= DAT.nWidth;
	const int		nH		= DAT.nHeight;
	const int		nSrcAl	= DAT.nAlignedWidth;
	const uint8_t	invVal	= (uint8_t)(uint32_t)DAT.nInvVal;
	const float		fInvF	= DAT.fShtFacTemp;	// 1.0f / HSS_GRD_FAC_TEMP

	for (int y = 0; y < nH; y++)
	{
		const int16_t*	src = DAT.pShtSrcData + (size_t)y * nSrcAl;
		uint8_t*		dst = pDst             + (size_t)y * nDstAlignedWidth;
		for (int x = 0; x < nW; x++)
		{
			const int16_t sht = src[x];
			if (sht == (int16_t)INT16_MIN)
			{
				dst[x] = invVal;
				continue;
			}
			float v = (float)sht * fInvF;		// int16 → 気温[℃]
			v = fminf(fmaxf(v, DAT.fMin), DAT.fMax);
			v = (v - DAT.fOffset) * DAT.fScale;
			v = fminf(fmaxf(v, 0.0f), 255.0f);
			dst[x] = (uint8_t)v;
		}
		// パディングをnInvValで埋める
		for (int x2 = nW; x2 < nDstAlignedWidth; x2++)
		{
			dst[x2] = invVal;
		}
	}
	return 0;
}
