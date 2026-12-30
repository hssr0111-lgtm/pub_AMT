//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	装置		:	AMT(Advanced Mesh Temperature）解析システム
//	ファイル名	:	HsOutputPNG.cpp
//	目的		:	PNG出力本体クラス CHsOutputPNG の実装（AMTプロジェクト非依存の汎用ユーティリティ）
//	作成		:	2026/06/08	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <immintrin.h>
#include <png.h>
#include <zlib.h>
#include "HsOutputPNG.h"
#include "ConvMatrix.h"

//---------------------------------------------------------------------------------------------------------------------
//	目的:	内部ヘルパ
//---------------------------------------------------------------------------------------------------------------------
#define	PNG_PARALLEL_BLOCK_SIZE		(256 * 1024)	// 並列圧縮の1ブロックあたり目安サイズ[byte]（圧縮前）

typedef struct {
	uint8_t*	pData;						// 圧縮結果（raw deflate）
	uint32_t	nSize;						// 圧縮後サイズ[byte]
	uint32_t	nRaw;						// 圧縮前サイズ[byte]
	uint32_t	nAdler;						// 圧縮前データのAdler32
	uint32_t	nCRC;						// IDATチャンクのCRC
} PngBlock;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	hs_clipf
// [機能]	float値を[lo,hi]へクリップする。
// [引数]	v	: 入力値
//			lo	: 下限
//			hi	: 上限
// [戻値]	クリップ後の値
// [備考]	HsClip（HsCommon.h）依存を避けるためのコア内ローカル実装。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline float hs_clipf(float v, float lo, float hi)
{
	return v < lo ? lo : (v > hi ? hi : v);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	convRow8
// [機能]	ConvMatrixParam の1行分を 8bit インデックス（[0,nWidth)）へ変換し work_row へ格納する。
//			float ソースは (clamp→offset減算→scale) を、int16スケール済ソースは float[℃]復元後に同処理を適用する。
// [引数]	work_row	: 出力先（1行分、[0,nWidth)を書込）
//			DAT			: 変換条件＆入力データ
//			y			: 行Y座標
//			bUseSht		: true=int16ソース（pShtSrcData）/ false=floatソース（fSrcData）
//			row_f		: int16→float復元用の一時行バッファ（SIMD時のみ使用、未使用時はNULL可）
// [戻値]	なし
// [備考]	DAT.nUseSIMD で AVX-512版/スカラー版を分岐。旧 SavePNG8wSIMD/woSIMD の行処理を集約したもの。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void convRow8(uint8_t* work_row, const ConvMatrixParam& DAT, int y, bool bUseSht, float* row_f)
{
	// SIMD版=======================================================================================
	if (DAT.nUseSIMD)
	{
		const __m512	v_scale		= _mm512_set1_ps(DAT.fScale);
		const __m512	v_min		= _mm512_set1_ps(DAT.fMin);
		const __m512	v_max		= _mm512_set1_ps(DAT.fMax);
		const __m512	v_inv		= _mm512_set1_ps(DAT.fInv);
		const __m512	v_offset	= _mm512_set1_ps(DAT.fOffset);
		const __m512i	v_invval	= _mm512_set1_epi32(DAT.nInvVal);
		const __m512	v_shtfac	= _mm512_set1_ps(DAT.fShtFacTemp);
		const __m512i	v_i16min	= _mm512_set1_epi32(INT16_MIN);

		// int16ソースは float[℃] へ SIMD 展開して row_f に格納し、floatパスを共用する。
		const float* src;
		if (bUseSht)
		{
			const int16_t* s16src = DAT.pShtSrcData + (size_t)y * DAT.nAlignedWidth;
			int i = 0;
			for (; i <= DAT.nWidth - 16; i += 16)
			{
				__m256i		s16in	= _mm256_loadu_si256((const __m256i *)&s16src[i]);
				__m512i		s32		= _mm512_cvtepi16_epi32(s16in);						// 符号拡張 int16→int32
				__mmask16	miss	= _mm512_cmpeq_epi32_mask(s32, v_i16min);			// INT16_MIN=欠損
				__m512		vf		= _mm512_mul_ps(_mm512_cvtepi32_ps(s32), v_shtfac);	// 気温[℃]復元
				vf					= _mm512_mask_mov_ps(vf, miss, v_inv);				// 欠損→fInv
				_mm512_storeu_ps(&row_f[i], vf);
			}
			for (; i < DAT.nWidth; i++)
			{
				const int16_t v16 = s16src[i];
				row_f[i] = (v16 == (int16_t)INT16_MIN) ? DAT.fInv : (float)v16 * DAT.fShtFacTemp;
			}
			src = row_f;
		}
		else
		{
			src = DAT.fSrcData + (size_t)y * DAT.nAlignedWidth;
		}

		int x = 0;
		for (; x <= DAT.nWidth - 16; x += 16)
		{
			__m512		v_src		= _mm512_loadu_ps(&src[x]);
			__mmask16	nan_mask	= _mm512_cmp_ps_mask(v_src, v_src, _CMP_UNORD_Q);	// NaN検出
			__mmask16	inv_mask	= _mm512_cmpeq_ps_mask(v_src, v_inv);				// 無効値
			__m512		v_res		= _mm512_min_ps(_mm512_max_ps(v_src, v_min), v_max);
			v_res					= _mm512_sub_ps(v_res, v_offset);					// オフセット減算
			v_res					= _mm512_mul_ps(v_res, v_scale);
			__m512i		v_i32		= _mm512_cvtps_epu32(v_res);
			v_i32					= _mm512_mask_mov_epi32(v_i32, inv_mask, v_invval);	// inv → nInvVal
			v_i32					= _mm512_mask_mov_epi32(v_i32, nan_mask, v_invval);	// nan → nInvVal
			__m256i		v_i16		= _mm512_cvtusepi32_epi16(v_i32);					// 32→16 飽和変換
			__m128i		v_i8		= _mm256_cvtusepi16_epi8(v_i16);					// 16→8 飽和変換
			_mm_storeu_si128((__m128i *)&work_row[x], v_i8);
		}
		// 端数処理（安全のためスカラー）-----------------------------------------------------------
		for (; x < DAT.nWidth; x++)
		{
			float v = src[x];
			if (!isfinite(v) || v == DAT.fInv)
			{
				work_row[x] = (uint8_t)DAT.nInvVal;
				continue;
			}
			v	= hs_clipf(v, DAT.fMin, DAT.fMax);
			v	= (v - DAT.fOffset) * DAT.fScale;
			v	= hs_clipf(v, 0, 255);
			work_row[x] = (uint8_t)lrintf(v);	// 丸めはAVX-512版（cvtps_epu32）と同じ最近接
		}
		return;
	}

	// スカラー版===================================================================================
	if (bUseSht)
	{
		const int16_t* src = DAT.pShtSrcData + (size_t)y * DAT.nAlignedWidth;
		for (int x = 0; x < DAT.nWidth; x++)
		{
			const int16_t sht = src[x];
			if (sht == (int16_t)INT16_MIN)
			{
				work_row[x] = (uint8_t)DAT.nInvVal;
				continue;
			}
			float v = (float)sht * DAT.fShtFacTemp;	// int16 → 気温[℃]
			v = hs_clipf(v, DAT.fMin, DAT.fMax);
			v = (v - DAT.fOffset) * DAT.fScale;
			v = hs_clipf(v, 0.0f, 255.0f);
			work_row[x] = (uint8_t)lrintf(v);	// 丸めはAVX-512版（cvtps_epu32）と同じ最近接
		}
	}
	else
	{
		const float* src = DAT.fSrcData + (size_t)y * DAT.nAlignedWidth;
		for (int x = 0; x < DAT.nWidth; x++)
		{
			float v = src[x];
			if (!isfinite(v) || v == DAT.fInv)
			{
				work_row[x] = (uint8_t)DAT.nInvVal;
				continue;
			}
			v	= hs_clipf(v, DAT.fMin, DAT.fMax);
			v	= (v - DAT.fOffset) * DAT.fScale;
			v	= hs_clipf(v, 0, 255);
			work_row[x] = (uint8_t)lrintf(v);	// 丸めはAVX-512版（cvtps_epu32）と同じ最近接
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	convRow16
// [機能]	ConvMatrixParam（floatソース）の1行分を 16bit グレースケール（[0,nWidth)）へ変換し work_row へ格納する。
// [引数]	work_row	: 出力先（1行分、uint16）
//			DAT			: 変換条件＆入力データ
//			y			: 行Y座標
// [戻値]	なし
// [備考]	DAT.nUseSIMD で AVX-512版/スカラー版を分岐。旧 SavePNG16wSIMD/woSIMD の行処理を集約したもの。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void convRow16(uint16_t* work_row, const ConvMatrixParam& DAT, int y)
{
	const float* src = DAT.fSrcData + (size_t)y * DAT.nAlignedWidth;

	// SIMD版=======================================================================================
	if (DAT.nUseSIMD)
	{
		const __m512	v_scale		= _mm512_set1_ps(DAT.fScale);
		const __m512	v_min		= _mm512_set1_ps(DAT.fMin);
		const __m512	v_max		= _mm512_set1_ps(DAT.fMax);
		const __m512	v_inv		= _mm512_set1_ps(DAT.fInv);
		const __m512i	v_invval	= _mm512_set1_epi32(DAT.nInvVal);

		int x = 0;
		for (; x <= DAT.nWidth - 16; x += 16)
		{
			__m512		v_src		= _mm512_loadu_ps(&src[x]);
			__mmask16	nan_mask	= _mm512_cmp_ps_mask(v_src, v_src, _CMP_UNORD_Q);	// NaN検出
			__mmask16	inv_mask	= _mm512_cmpeq_ps_mask(v_src, v_inv);				// 無効値
			__m512		v_res		= _mm512_min_ps(_mm512_max_ps(v_src, v_min), v_max);
			v_res					= _mm512_mul_ps(v_res, v_scale);
			v_res					= _mm512_mask_mov_ps(v_res, nan_mask, _mm512_castsi512_ps(v_invval));
			v_res					= _mm512_mask_mov_ps(v_res, inv_mask, _mm512_castsi512_ps(v_invval));
			__m512i		v_int32		= _mm512_cvtps_epu32(v_res);
			__m256i		v_int16		= _mm512_cvtusepi32_epi16(v_int32);
			_mm256_storeu_si256((__m256i *)&work_row[x], v_int16);
		}
		// 端数処理（安全のためスカラー）-----------------------------------------------------------
		for (; x < DAT.nWidth; x++)
		{
			float v = src[x];
			if (!isfinite(v) || v == DAT.fInv)
			{
				v = 0.0f;
			}
			if (v < DAT.fMin)	{	v = DAT.fMin;	}
			if (v > DAT.fMax)	{	v = DAT.fMax;	}
			v *= DAT.fScale;
			if (!isfinite(v) || v == DAT.fInv)
			{
				work_row[x] = (uint16_t)DAT.nInvVal;
				continue;
			}
			if (v < 0)			{	v = 0;			}
			if (v > 65535)		{	v = 65535;		}
			work_row[x] = (uint16_t)lrintf(v);	// 丸めはAVX-512版（cvtps_epu32）と同じ最近接
		}
		return;
	}

	// スカラー版===================================================================================
	for (int x = 0; x < DAT.nWidth; x++)
	{
		float v = src[x];
		if (!isfinite(v) || v == DAT.fInv)
		{
			v = 0.0f;
		}
		if (v < DAT.fMin)	{	v = DAT.fMin;	}
		if (v > DAT.fMax)	{	v = DAT.fMax;	}
		v *= DAT.fScale;
		if (!isfinite(v) || v == DAT.fInv)
		{
			work_row[x] = (uint16_t)DAT.nInvVal;
			continue;
		}
		if (v < 0)			{	v = 0;			}
		if (v > 65535)		{	v = 65535;		}
		work_row[x] = (uint16_t)lrintf(v);	// 丸めはAVX-512版（cvtps_epu32）と同じ最近接
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	putBE32
// [機能]	32bit値をビッグエンディアンで格納する。
// [引数]	p	: 格納先（4byte）
//			v	: 格納する値
// [戻値]	なし
// [備考]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void putBE32(uint8_t* p, uint32_t v)
{
	p[0]	= (uint8_t)(v >> 24);
	p[1]	= (uint8_t)(v >> 16);
	p[2]	= (uint8_t)(v >> 8);
	p[3]	= (uint8_t)v;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	calcChunkCRC
// [機能]	PNGチャンクのCRC（種別＋データ）を計算する。
// [引数]	type	: チャンク種別（4文字）
//			data	: チャンクデータ（len=0の場合はNULL可）
//			len		: データ長[byte]
// [戻値]	CRC32値
// [備考]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static uint32_t calcChunkCRC(const char* type, const uint8_t* data, uint32_t len)
{
	uLong	crc	= crc32(0L, (const Bytef *)type, 4);
	if (len > 0)
	{
		crc = crc32(crc, data, len);
	}
	return (uint32_t)crc;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	writeChunk
// [機能]	PNGチャンクを1つ書き込む。
// [引数]	fp		: 出力FILE*
//			type	: チャンク種別（4文字）
//			data	: チャンクデータ（len=0の場合はNULL可）
//			len		: データ長[byte]
//			crc		: calcChunkCRC で計算済みのCRC
// [戻値]	true:正常、false:書込失敗
// [備考]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static bool writeChunk(FILE* fp, const char* type, const uint8_t* data, uint32_t len, uint32_t crc)
{
	uint8_t	head[8], tail[4];
	putBE32(head, len);
	memcpy(head + 4, type, 4);
	putBE32(tail, crc);
	if (fwrite(head, 1, sizeof(head), fp) != sizeof(head))
	{
		return false;
	}
	if (len > 0 && fwrite(data, 1, len, fp) != len)
	{
		return false;
	}
	return fwrite(tail, 1, sizeof(tail), fp) == sizeof(tail);
}

//---------------------------------------------------------------------------------------------------------------------
//	目的:	CHsOutputPNG メンバ実装
//---------------------------------------------------------------------------------------------------------------------
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CHsOutputPNG::saveParallel8
// [機能]	行ブロック単位で行生成とzlib圧縮を並列実行し、8bit PNGを出力する。
// [引数]	path	: 出力ファイル名（フルパス）
//			SRC		: 行生成元
// [戻値]	0:正常、-1:異常
// [備考]	各ブロックを独立したraw deflateとして圧縮し（末尾以外はZ_SYNC_FLUSHでbyte境界に揃える）、
//			1ブロック=1 IDATチャンクで順に連結する。zlibヘッダとAdler32は個別のIDATチャンクで付与する。
//			圧縮が全て成功してからファイルを作成する。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int CHsOutputPNG::saveParallel8(const char* path, const PngRowSource& SRC)
{
	if (!path || SRC.nWidth < 1 || SRC.nHeight < 1 || SRC.nRowStride < SRC.nWidth)
	{
		return -1;
	}
	// ブロック分割=================================================================================
	const size_t	nLine		= (size_t)SRC.nWidth + 1;				// フィルタ種別1byte＋画素
	const int		nRows		= (int)(PNG_PARALLEL_BLOCK_SIZE / nLine) + 1;
	const int		nBlocks		= (SRC.nHeight - 1) / nRows + 1;
	const int		nLevel		= (m_nPngMode > 1) ? 1 : Z_DEFAULT_COMPRESSION;
	const bool		bUseSht		= (SRC.pDAT && SRC.pDAT->nSrcType == CM_SRC_INT16_SCALED && SRC.pDAT->pShtSrcData);
	int				nErr		= 0;

	PngBlock*		pBlk		= (PngBlock *)calloc(nBlocks, sizeof(PngBlock));
	if (!pBlk)
	{
		return -1;
	}

	// 行生成＋圧縮（ブロック並列）=================================================================
	#pragma omp parallel reduction(|:nErr)
	{
		z_stream	zs;
		memset(&zs, 0, sizeof(zs));
		const bool	bInit	= (deflateInit2(&zs, nLevel, Z_DEFLATED, -15, 8, Z_DEFAULT_STRATEGY) == Z_OK);
		const uLong	nBound	= bInit ? deflateBound(&zs, (uLong)(nLine * nRows)) + 64 : 0;
		uint8_t*	pRaw	= (uint8_t *)_mm_malloc(nLine * nRows, 64);
		uint8_t*	pOut	= bInit ? (uint8_t *)_mm_malloc(nBound, 64) : nullptr;
		uint8_t*	row		= (uint8_t *)_mm_malloc((size_t)SRC.nRowStride + 16, 64);
		float*		row_f	= (float *)_mm_malloc(((size_t)SRC.nWidth + 16) * sizeof(float), 64);
		const bool	bReady	= (bInit && pRaw && pOut && row && row_f);
		if (bReady)
		{
			memset(row, 0, (size_t)SRC.nRowStride + 16);
		}

		#pragma omp for schedule(dynamic)
		for (int b = 0; b < nBlocks; b++)
		{
			if (!bReady)
			{
				nErr |= 1;
				continue;
			}
			// 行生成-------------------------------------------------------------------------------
			const int	y0		= b * nRows;
			const int	y1		= (y0 + nRows < SRC.nHeight) ? y0 + nRows : SRC.nHeight;
			const uInt	nRaw	= (uInt)(nLine * (y1 - y0));
			for (int y = y0; y < y1; y++)
			{
				if (SRC.pDAT)
				{
					convRow8(row, *SRC.pDAT, y, bUseSht, row_f);
				}
				else if (SRC.pIndex)
				{
					memcpy(row, SRC.pIndex + (size_t)y * SRC.nRowStride, SRC.nWidth);
				}
				else
				{
					buildRow8(row, y);
				}
				overlayRow(row, y, SRC.nWidth);
				uint8_t*	pLine	= pRaw + nLine * (y - y0);
				pLine[0]	= 0;											// フィルタなし
				memcpy(pLine + 1, row, SRC.nWidth);
			}
			// 圧縮---------------------------------------------------------------------------------
			const bool	bLast	= (b == nBlocks - 1);
			deflateReset(&zs);
			zs.next_in		= pRaw;
			zs.avail_in		= nRaw;
			zs.next_out		= pOut;
			zs.avail_out	= (uInt)nBound;
			const int	ret		= deflate(&zs, bLast ? Z_FINISH : Z_SYNC_FLUSH);
			if (ret != (bLast ? Z_STREAM_END : Z_OK) || zs.avail_in != 0 || zs.avail_out == 0)
			{
				nErr |= 1;
				continue;
			}
			// 圧縮結果の保存-----------------------------------------------------------------------
			PngBlock&	BLK		= pBlk[b];
			BLK.nSize	= (uint32_t)(nBound - zs.avail_out);
			BLK.pData	= (uint8_t *)malloc(BLK.nSize);
			if (!BLK.pData)
			{
				nErr |= 1;
				continue;
			}
			memcpy(BLK.pData, pOut, BLK.nSize);
			BLK.nRaw	= nRaw;
			BLK.nAdler	= (uint32_t)adler32(1L, pRaw, nRaw);
			BLK.nCRC	= calcChunkCRC("IDAT", BLK.pData, BLK.nSize);
		}

		if (bInit)		{	deflateEnd(&zs);	}
		if (pRaw)		{	_mm_free(pRaw);		}
		if (pOut)		{	_mm_free(pOut);		}
		if (row)		{	_mm_free(row);		}
		if (row_f)		{	_mm_free(row_f);	}
	}

	// ファイル出力=================================================================================
	FILE*	fp	= (nErr == 0) ? fopen(path, "wb") : nullptr;
	bool	bOK	= (fp != nullptr);
	if (bOK)
	{
		static const uint8_t	SIG[8]		= { 0x89, 'P', 'N', 'G', 0x0D, 0x0A, 0x1A, 0x0A };
		const uint8_t			zhead[2]	= { 0x78, (uint8_t)(nLevel == 1 ? 0x01 : 0x9C) };
		uint8_t					ihdr[13]	= {};
		uint8_t					ztail[4];
		putBE32(ihdr, (uint32_t)SRC.nWidth);
		putBE32(ihdr + 4, (uint32_t)SRC.nHeight);
		ihdr[8]		= 8;													// ビット深度
		ihdr[9]		= SRC.pPalette ? PNG_COLOR_TYPE_PALETTE : PNG_COLOR_TYPE_GRAY;

		bOK	= bOK && fwrite(SIG, 1, sizeof(SIG), fp) == sizeof(SIG);
		bOK	= bOK && writeChunk(fp, "IHDR", ihdr, sizeof(ihdr), calcChunkCRC("IHDR", ihdr, sizeof(ihdr)));
		if (SRC.pPalette)
		{
			bOK	= bOK && writeChunk(fp, "PLTE", SRC.pPalette, 768, calcChunkCRC("PLTE", SRC.pPalette, 768));
		}
		bOK	= bOK && writeChunk(fp, "IDAT", zhead, sizeof(zhead), calcChunkCRC("IDAT", zhead, sizeof(zhead)));
		uLong	nAdler	= 1L;
		for (int b = 0; b < nBlocks && bOK; b++)
		{
			nAdler	= adler32_combine(nAdler, pBlk[b].nAdler, (z_off_t)pBlk[b].nRaw);
			bOK		= writeChunk(fp, "IDAT", pBlk[b].pData, pBlk[b].nSize, pBlk[b].nCRC);
		}
		putBE32(ztail, (uint32_t)nAdler);
		bOK	= bOK && writeChunk(fp, "IDAT", ztail, sizeof(ztail), calcChunkCRC("IDAT", ztail, sizeof(ztail)));
		bOK	= bOK && writeChunk(fp, "IEND", nullptr, 0, calcChunkCRC("IEND", nullptr, 0));
		if (fclose(fp) != 0)
		{
			bOK = false;
		}
	}

	// 後処理=======================================================================================
	for (int b = 0; b < nBlocks; b++)
	{
		free(pBlk[b].pData);
	}
	free(pBlk);
	return bOK ? 0 : -1;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CHsOutputPNG::setupHeader8
// [機能]	8bit PNGのIHDR/パレット/write_info/フィルタ設定を行う（setjmp成立後に呼ぶ）。
// [引数]	png/info	: libpng書込構造体
//			fp			: 出力FILE*
//			w/h			: 画像幅・高
//			palette		: パレット（768byte、NULLでグレースケール）
// [戻値]	なし
// [備考]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void CHsOutputPNG::setupHeader8(png_structp png, png_infop info, FILE* fp, int w, int h, const uint8_t* palette)
{
	png_init_io(png, fp);
	if (palette)
	{
		png_set_IHDR(png, info, w, h, 8, PNG_COLOR_TYPE_PALETTE,
					 PNG_INTERLACE_NONE, PNG_COMPRESSION_TYPE_DEFAULT, PNG_FILTER_TYPE_DEFAULT);
		png_color pal[256];
		for (int i = 0; i < 256; i++)
		{
			pal[i].red		= palette[i * 3 + 0];
			pal[i].green	= palette[i * 3 + 1];
			pal[i].blue		= palette[i * 3 + 2];
		}
		png_set_PLTE(png, info, pal, 256);
	}
	else
	{
		png_set_IHDR(png, info, w, h, 8, PNG_COLOR_TYPE_GRAY,
					 PNG_INTERLACE_NONE, PNG_COMPRESSION_TYPE_DEFAULT, PNG_FILTER_TYPE_DEFAULT);
	}
	png_write_info(png, info);
	if (m_nPngMode > 0)		{	png_set_filter(png, 0, PNG_FILTER_NONE);	}
	if (m_nPngMode > 1)		{	png_set_compression_level(png, 1);			}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CHsOutputPNG::setupHeader16
// [機能]	16bitグレースケールPNGのIHDR/write_info/エンディアン設定を行う（setjmp成立後に呼ぶ）。
// [引数]	png/info	: libpng書込構造体
//			fp			: 出力FILE*
//			w/h			: 画像幅・高
// [戻値]	なし
// [備考]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void CHsOutputPNG::setupHeader16(png_structp png, png_infop info, FILE* fp, int w, int h)
{
	png_init_io(png, fp);
	png_set_IHDR(png, info, w, h, 16, PNG_COLOR_TYPE_GRAY,
				 PNG_INTERLACE_NONE, PNG_COMPRESSION_TYPE_DEFAULT, PNG_FILTER_TYPE_DEFAULT);
	png_write_info(png, info);
	png_set_swap(png);	// little endian → big endian
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CHsOutputPNG::Save8
// [機能]	ConvMatrixParam（float/int16スケール済ソース）から8bitパレット/グレースケールPNGを出力する。
// [引数]	path	: 出力ファイル名（フルパス）
//			DAT		: 変換条件＆入力データ
//			palette	: パレット（768byte、NULLでグレースケール）
// [戻値]	0:正常、-1:異常
// [備考]	各行で変換→overlayRow(row,y,DAT.nWidth)→書込。int16ソースは内部でfloat[℃]へ復元してfloatパスを共用。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int CHsOutputPNG::Save8(const char* path, ConvMatrixParam& DAT, const uint8_t* palette)
{
	if (m_nEngine == PNG_ENGINE_PARALLEL)
	{
		const PngRowSource	SRC	= { DAT.nWidth, DAT.nHeight, DAT.nWidth, palette, &DAT, nullptr };
		return saveParallel8(path, SRC);
	}
	FILE* fp = fopen(path, "wb");
	if (!fp)
	{
		return -1;
	}
	// 作業バッファ（setjmpより前に確保し、エラー経路でも確実に解放）---------------------------------
	const bool	bUseSht	= (DAT.nSrcType == CM_SRC_INT16_SCALED && DAT.pShtSrcData != nullptr);
	uint8_t*	work_row = (uint8_t *)_mm_malloc((size_t)DAT.nWidth + 16, 64);
	float*		row_f	= (bUseSht && DAT.nUseSIMD)
						? (float *)_mm_malloc(((size_t)DAT.nWidth + 16) * sizeof(float), 64) : nullptr;

	png_structp	png		= png_create_write_struct(PNG_LIBPNG_VER_STRING, NULL, NULL, NULL);
	png_infop	info	= png_create_info_struct(png);
	if (!png || !info || !work_row)
	{
		if (work_row)	{	_mm_free(work_row);	}
		if (row_f)		{	_mm_free(row_f);	}
		png_destroy_write_struct(&png, &info);
		fclose(fp);
		return -1;
	}
	if (setjmp(png_jmpbuf(png)))
	{
		fprintf(stderr, "libpng error occurred.\n");
		_mm_free(work_row);
		if (row_f)		{	_mm_free(row_f);	}
		png_destroy_write_struct(&png, &info);
		fclose(fp);
		return -1;
	}
	setupHeader8(png, info, fp, DAT.nWidth, DAT.nHeight, palette);

	memset(work_row, 0, sizeof(uint8_t) * DAT.nWidth);
	for (int y = 0; y < DAT.nHeight; y++)
	{
		convRow8(work_row, DAT, y, bUseSht, row_f);
		overlayRow(work_row, y, DAT.nWidth);
		png_write_row(png, (png_bytep)work_row);
	}
	png_write_end(png, NULL);

	_mm_free(work_row);
	if (row_f)		{	_mm_free(row_f);	}
	png_destroy_write_struct(&png, &info);
	fclose(fp);
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CHsOutputPNG::Save16
// [機能]	ConvMatrixParam（floatソース）から16bitグレースケールPNGを出力する。
// [引数]	path	: 出力ファイル名（フルパス）
//			DAT		: 変換条件＆入力データ
// [戻値]	0:正常、-1:異常
// [備考]	オーバーレイは行わない。出力エンジン設定によらずlibpngを使用する。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int CHsOutputPNG::Save16(const char* path, ConvMatrixParam& DAT)
{
	FILE* fp = fopen(path, "wb");
	if (!fp)
	{
		return -1;
	}
	uint16_t*	work_row = (uint16_t *)_mm_malloc(sizeof(uint16_t) * ((size_t)DAT.nWidth + 16), 64);

	png_structp	png		= png_create_write_struct(PNG_LIBPNG_VER_STRING, NULL, NULL, NULL);
	png_infop	info	= png_create_info_struct(png);
	if (!png || !info || !work_row)
	{
		if (work_row)	{	_mm_free(work_row);	}
		png_destroy_write_struct(&png, &info);
		fclose(fp);
		return -1;
	}
	if (setjmp(png_jmpbuf(png)))
	{
		fprintf(stderr, "libpng error occurred.\n");
		_mm_free(work_row);
		png_destroy_write_struct(&png, &info);
		fclose(fp);
		return -1;
	}
	setupHeader16(png, info, fp, DAT.nWidth, DAT.nHeight);

	memset(work_row, 0, sizeof(uint16_t) * DAT.nWidth);
	for (int y = 0; y < DAT.nHeight; y++)
	{
		convRow16(work_row, DAT, y);
		png_write_row(png, (png_bytep)work_row);
	}
	png_write_end(png, NULL);

	_mm_free(work_row);
	png_destroy_write_struct(&png, &info);
	fclose(fp);
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CHsOutputPNG::SaveByBuilder8
// [機能]	行内容を仮想 buildRow8() で都度生成しながら8bitパレットPNGを出力する。
// [引数]	path		: 出力ファイル名（フルパス）
//			w			: 可視画像幅
//			h			: 画像高
//			alignedW	: 行バッファのストライド（buildRow8が書込可能な幅）
//			palette		: パレット（768byte、NULLでグレースケール）
// [戻値]	0:正常、-1:異常
// [備考]	各行で buildRow8(row,y)→overlayRow(row,y,w)→書込。並列エンジン時は saveParallel8 で処理する。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int CHsOutputPNG::SaveByBuilder8(const char* path, int w, int h, int alignedW, const uint8_t* palette)
{
	if (m_nEngine == PNG_ENGINE_PARALLEL)
	{
		const PngRowSource	SRC	= { w, h, alignedW, palette, nullptr, nullptr };
		return saveParallel8(path, SRC);
	}
	FILE* fp = fopen(path, "wb");
	if (!fp)
	{
		return -1;
	}
	uint8_t*	row		= (uint8_t *)_mm_malloc((size_t)alignedW + 16, 64);

	png_structp	png		= png_create_write_struct(PNG_LIBPNG_VER_STRING, NULL, NULL, NULL);
	png_infop	info	= png_create_info_struct(png);
	if (!png || !info || !row)
	{
		if (row)		{	_mm_free(row);	}
		png_destroy_write_struct(&png, &info);
		fclose(fp);
		return -1;
	}
	if (setjmp(png_jmpbuf(png)))
	{
		fprintf(stderr, "libpng error occurred.\n");
		_mm_free(row);
		png_destroy_write_struct(&png, &info);
		fclose(fp);
		return -1;
	}
	setupHeader8(png, info, fp, w, h, palette);

	memset(row, 0, sizeof(uint8_t) * alignedW);
	for (int y = 0; y < h; y++)
	{
		buildRow8(row, y);
		overlayRow(row, y, w);
		png_write_row(png, (png_bytep)row);
	}
	png_write_end(png, NULL);

	_mm_free(row);
	png_destroy_write_struct(&png, &info);
	fclose(fp);
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CHsOutputPNG::SaveIndexed8
// [機能]	事前生成済みインデックスバッファから8bitパレットPNGを出力する。
// [引数]	path		: 出力ファイル名（フルパス）
//			pIndex		: 画素インデックスバッファ（[h × alignedW]）
//			w			: 可視画像幅
//			h			: 画像高
//			alignedW	: pIndex の行ストライド
//			palette		: パレット（768byte、NULLでグレースケール）
// [戻値]	0:正常、-1:異常
// [備考]	各行を作業バッファへ複製してから overlayRow を適用し、pIndex を破壊しない。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int CHsOutputPNG::SaveIndexed8(const char* path, const uint8_t* pIndex, int w, int h, int alignedW, const uint8_t* palette)
{
	if (!pIndex)
	{
		return -1;
	}
	if (m_nEngine == PNG_ENGINE_PARALLEL)
	{
		const PngRowSource	SRC	= { w, h, alignedW, palette, nullptr, pIndex };
		return saveParallel8(path, SRC);
	}
	FILE* fp = fopen(path, "wb");
	if (!fp)
	{
		return -1;
	}
	uint8_t*	row		= (uint8_t *)_mm_malloc((size_t)alignedW + 16, 64);

	png_structp	png		= png_create_write_struct(PNG_LIBPNG_VER_STRING, NULL, NULL, NULL);
	png_infop	info	= png_create_info_struct(png);
	if (!png || !info || !row)
	{
		if (row)		{	_mm_free(row);	}
		png_destroy_write_struct(&png, &info);
		fclose(fp);
		return -1;
	}
	if (setjmp(png_jmpbuf(png)))
	{
		fprintf(stderr, "libpng error occurred.\n");
		_mm_free(row);
		png_destroy_write_struct(&png, &info);
		fclose(fp);
		return -1;
	}
	setupHeader8(png, info, fp, w, h, palette);

	for (int y = 0; y < h; y++)
	{
		memcpy(row, pIndex + (size_t)y * alignedW, sizeof(uint8_t) * alignedW);
		overlayRow(row, y, w);
		png_write_row(png, (png_bytep)row);
	}
	png_write_end(png, NULL);

	_mm_free(row);
	png_destroy_write_struct(&png, &info);
	fclose(fp);
	return 0;
}
