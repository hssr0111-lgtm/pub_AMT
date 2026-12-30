#pragma once
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	装置		:	AMT(Advanced Mesh Temperature）解析システム
//	ファイル名	:	WriteGRD.h
//	目的		:	BLOSC2圧縮グリッドファイル入出力
//					DataFlow計算後に温度+ベクトル解析結果+境界マスクを1ファイルに保存
//					基準時刻：mShtTemp[idx_order[1]]（t0、1ステップ前）
//	作成		:	2026/03/21	渡辺　裕朗
//	修正		:	2026/03/22	渡辺　裕朗
//						HSS_GRD_CHINFO 56byte→80byteに拡張
//							szDataName[12]追加
//							fMin/fMax/fOption追加
//							nBitPos/nIsDummy/nCompressor/nCompLevel追加
//						データタイプにB16（ビットフィールド型）追加（TMD.h互換）
//						BOUNDチャンネル（等温線境界ビットパック）をWriteGRD内に統合
//						チャンネルマスタテーブル（GRD_CH_MASTER）導入
//						WriteGRDをタグ名配列指定方式に変更（格納順自由）
//						ReadGRDをタグ名ベースの格納順非依存方式に変更
//						チャンネル別圧縮設定をHSS_GRD_CHMASTERに追加
//	備考		:	vcpkg install blosc2
//						リンク: blosc2.lib
//						blosc2_init() / blosc2_destroy() はmain()で1回呼ぶこと
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#include <blosc2.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>

#pragma warning(disable:4996)

//---------------------------------------------------------------------------------------------------------------------
//	目的:	温度16bit化係数、500.0f:0.002℃、100.0f:0.01℃、10.0f:0.1℃
//---------------------------------------------------------------------------------------------------------------------
#ifndef HSS_GRD_FAC_TEMP		// 前段で設定すれば変えられる
#define HSS_GRD_FAC_TEMP		500.0f
#define HSS_GRD_RES_TEMP		0.002f
#endif		// HSS_GRD_FAC_TEMP

//---------------------------------------------------------------------------------------------------------------------
//	目的:	マジックナンバー・バージョン
//---------------------------------------------------------------------------------------------------------------------
#define HSS_GRD_MAGIC			"HSSGRD3"		// ver3:複数時刻対応
#define HSS_GRD_VERSION			300

//---------------------------------------------------------------------------------------------------------------------
//	目的:	データタイプ定数（HSS_GRD_CHINFO.nDataType）TMD.h互換
//---------------------------------------------------------------------------------------------------------------------
#define HSS_GRD_TYPE_INT16		0				// short
#define HSS_GRD_TYPE_UINT8		1				// unsigned char
#define HSS_GRD_TYPE_INT32		2				// long
#define HSS_GRD_TYPE_FLOAT32	3				// float（HSS独自）
#define HSS_GRD_TYPE_UINT16		4				// unsigned short（HSS独自）
#define HSS_GRD_TYPE_B8			10				// 8bit BIT  （TMD互換）
#define HSS_GRD_TYPE_B16		11				// 16bit BIT （TMD互換）← BOUND用
#define HSS_GRD_TYPE_B32		12				// 32bit BIT （TMD互換）

//---------------------------------------------------------------------------------------------------------------------
//	目的:	圧縮種別定数
//---------------------------------------------------------------------------------------------------------------------
#define HSS_GRD_COMP_LZ4		0
#define HSS_GRD_COMP_ZSTD		1
#define HSS_GRD_COMP_NONE		2

//---------------------------------------------------------------------------------------------------------------------
//	目的:	欠損値定数
//---------------------------------------------------------------------------------------------------------------------
#define HSS_GRD_NODATA_INT16	INT16_MIN
#define HSS_GRD_NODATA_UINT8	UINT8_MAX
#define HSS_GRD_NODATA_INT32	INT32_MIN
#define HSS_GRD_NODATA_FLOAT	-9999.0f
#define HSS_GRD_NODATA_B16		0				// BIT型: 0=境界なし

//---------------------------------------------------------------------------------------------------------------------
//	目的:	デフォルト圧縮設定
//---------------------------------------------------------------------------------------------------------------------
#define HSS_GRD_DEF_COMP		HSS_GRD_COMP_ZSTD
#define HSS_GRD_DEF_LEVEL		1
#define HSS_GRD_DEF_THREADS		8

//---------------------------------------------------------------------------------------------------------------------
//	目的:	タグ名関連定数（ConfigCoreと共有）
//			AMTCore.h が先行include時は同等定義済みのため #ifndef ガード
//---------------------------------------------------------------------------------------------------------------------
#ifndef GRD_CH_TAGS_MAX
#define GRD_CH_TAGS_MAX		32				// 出力タグ最大数（ConfigCore.szGrdChTagsの配列サイズ）
#define GRD_CH_TAGNAME_LEN	16				// タグ名最大長（szTagNameと同じ）
#endif

//---------------------------------------------------------------------------------------------------------------------
//	目的:	構造体定義（1byteアライメント）
//---------------------------------------------------------------------------------------------------------------------
#pragma pack(1)

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	HSS_GRD_HEADER 構造体
//	修正	HSSGRD2:95byte、HSSGRD3:3519byte
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	int8_t		szMagic[8];				// "HSSGRD3\0"
	int32_t		nVersion;				// 300
	double		dLonOrigin;				// 左上経度
	double		dLatOrigin;				// 左上緯度
	double		dResX;					// 経度解像度（正）
	double		dResY;					// 緯度解像度（負）
	int32_t		nWidth;					// グリッド幅
	int32_t		nHeight;				// グリッド高さ
	int32_t		nAlignedWidth;			// アライメント幅（内部処理用）
	int16_t		nChNum;					// チャンネル数
	int16_t		nCount;					// 格納時刻数
	DateTime	vDateTimet[24];			// 格納データの日時
	uint32_t	vOffset[24][22];		// [時刻][chインデックス] 各chの先頭オフセット
	int8_t		nCompressor;			// デフォルト圧縮種別（参考値、実際は各CHINFOに従う）
	int8_t		nCompLevel;				// デフォルト圧縮レベル（参考値）
	int8_t		nCompThreads;			// スレッド数（全ch共通）
	int8_t		szReserve[960];			// 予備（常に0）
} HSS_GRD_HEADER;						// 3519 byte

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	HSS_GRD_CHINFO 構造体（80byte）
//			HSS_GRD_HEADER直後にnChNum個格納
//
//	フィールド説明:
//		szTagName[16]	: 識別子（プログラム用）"TEMP","FLOWU"等
//		szDataName[12]	: データ名（人間用）"Temperature"等
//		szUnit[8]		: 単位 "degC","1/h"等
//		nDataType		: HSS_GRD_TYPE_* （TMD互換）
//		nBitPos			: BIT型のbit位置（0〜15）、他は0
//		nIsDummy		: 1=ダミーチャンネル（BIT型で閾値未設定bit）
//		nCompressor		: このchの圧縮種別 HSS_GRD_COMP_*
//		nCompLevel		: このchの圧縮レベル
//		fScale			: 実値 = 記録値 × fScale + fOffset
//		fOffset			:
//		fNoData			: 欠損値（記録値）
//		fMin			: 表示スケール最小 / BIT型: 0.0f
//		fMax			: 表示スケール最大 / BIT型: 1.0f
//		fOption			: 汎用float / BIT型: 閾値値[℃]（ダミーはNaN）
//		dwDataOffset	: ファイル先頭からのデータオフセット [byte]
//		dwDataSize		: 圧縮後データサイズ [byte]
//		dwOrigSize		: 圧縮前データサイズ [byte]
//
//	BIT型（nDataType=B16）の追加仕様:
//		全16ch（BOUND_0〜BOUND_15）が同一の圧縮データオフセットを参照
//		ファイルには圧縮データが1本のみ格納される
//		有効閾値: nIsDummy==0 かつ fOptionがNaNでない
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	int8_t		szTagName[16];			// 識別子（プログラム用）
	int8_t		szDataName[12];			// データ名（人間用）
	int8_t		szUnit[8];				// 単位
	int8_t		nDataType;				// HSS_GRD_TYPE_*
	int8_t		nBitPos;				// BIT型: bit位置（0〜15）　他: 0
	int8_t		nIsDummy;				// 1=ダミーチャンネル
	int8_t		nCompressor;			// このchの圧縮種別 HSS_GRD_COMP_*
	int8_t		nCompLevel;				// このchの圧縮レベル
	float		fScale;					// 実値 = 記録値 × fScale + fOffset
	float		fOffset;
	float		fNoData;				// 欠損値（記録値）
	float		fMin;					// 表示スケール最小 / BIT型: 0.0f
	float		fMax;					// 表示スケール最大 / BIT型: 1.0f
	float		fOption;				// 汎用float / BIT型: 閾値値[℃]（ダミーはNaN）
	uint32_t	dwDataOffset;			// ファイル先頭からのデータオフセット [byte]
	uint32_t	dwDataSize;				// 圧縮後データサイズ [byte]
	uint32_t	dwOrigSize;				// 圧縮前データサイズ [byte]
} HSS_GRD_CHINFO;						// 80 byte
// szReserve[1]廃止 → nCompressor(1) + nCompLevel(1) に転用、合計80byte維持

#pragma pack()

//---------------------------------------------------------------------------------------------------------------------
//	目的:	圧縮パラメータ（スレッド数はHEADERから取得するため単体では使わない）
//---------------------------------------------------------------------------------------------------------------------
typedef struct {
	int		nCompressor;
	int		nLevel;
	int		nThreads;
} HSS_GRD_PARAMS;

static const HSS_GRD_PARAMS HSS_GRD_PARAMS_DEFAULT = {
	HSS_GRD_DEF_COMP, HSS_GRD_DEF_LEVEL, HSS_GRD_DEF_THREADS
};

//---------------------------------------------------------------------------------------------------------------------
//	目的:	チャンネルマスタテーブル（GRD_CH_MASTER）
//			WriteGRDはこのテーブルをタグ名で検索してチャンネル定義を取得する
//
//	新チャンネル追加時の変更箇所:
//		1. このテーブルに1行追加
//		2. WriteGRD()内のデータソース取得 if-else に1行追加
//		3. cfgファイルのCH_TAGxに追加するだけ
//		AppConfig/LoadConfigは変更不要
//---------------------------------------------------------------------------------------------------------------------
struct HSS_GRD_CHMASTER {
	const char*	szTag;					// タグ名（cfgのCH_TAGxと照合）
	const char*	szDataName;				// データ名
	const char*	szUnit;					// 単位
	int 		nDataType;				// HSS_GRD_TYPE_*
	float		fScale;					// 変換係数
	float		fClip;					// INT16変換時のクリップ値（絶対値）
	float		fMin;					// 表示スケール最小
	float		fMax;					// 表示スケール最大
	int 		nCompressor;			// HSS_GRD_COMP_*  チャンネル別圧縮種別
	int 		nCompLevel;				// 圧縮レベル
};

//				  szTag 	   szDataName	  szUnit	 Type				 Scale	   Clip 	 Min	 Max	  Comp				Lv
static const HSS_GRD_CHMASTER GRD_CH_MASTER[] = {
	{ "TEMP",	   "Temperature","degC",	HSS_GRD_TYPE_INT16,  HSS_GRD_RES_TEMP,	0.0f,  -50.0f,	50.0f, HSS_GRD_COMP_ZSTD, 3 },
	{ "FLOWU",	   "Flow U",	 "dC/px/h", HSS_GRD_TYPE_INT16,  1.0e-4f,  3.2767f, -3.0f,	 3.0f, HSS_GRD_COMP_ZSTD, 1 },
	{ "FLOWV",	   "Flow V",	 "dC/px/h", HSS_GRD_TYPE_INT16,  1.0e-4f,  3.2767f, -3.0f,	 3.0f, HSS_GRD_COMP_ZSTD, 1 },
	{ "MAGNITUDE", "Magnitude",  "dC/px/h", HSS_GRD_TYPE_INT16,  1.0e-4f,  3.2767f,  0.0f,	 3.0f, HSS_GRD_COMP_ZSTD, 1 },
	{ "DIVERG",    "Divergence", "1/h", 	HSS_GRD_TYPE_INT16,  1.0e-3f, 32.767f, -33.0f,	33.0f, HSS_GRD_COMP_ZSTD, 1 },
	{ "VORTICITY", "Vorticity",  "1/h", 	HSS_GRD_TYPE_INT16,  1.0e-3f, 32.767f, -33.0f,	33.0f, HSS_GRD_COMP_ZSTD, 1 },
	{ "BOUND",	   "BoundMask",  "degC",	HSS_GRD_TYPE_B16,	 1.0f,	   0.0f,	0.0f,	1.0f, HSS_GRD_COMP_ZSTD, 1 },
	{ nullptr, nullptr, nullptr, 0, 0, 0, 0, 0, 0, 0 }	// 番兵
};

//---------------------------------------------------------------------------------------------------------------------
//	目的:	読込時のバッファ（HSS_GRD_RDBUFFER）
//---------------------------------------------------------------------------------------------------------------------
typedef struct {
	int					nCnt;								// バッファ数
	HSS_GRD_HEADER		HDR;								// 読込ヘッダ情報
	HSS_GRD_CHINFO		CH[GRD_CH_TAGS_MAX + 16];		// 読込チャンネル情報
	uint8_t*			mBuf[24];							// バッファ（最大で24）
} HSS_GRD_RDBUFFER;

//---------------------------------------------------------------------------------------------------------------------
//	目的:	読込計算用情報（DataRdTemp）
//---------------------------------------------------------------------------------------------------------------------
typedef struct {
	int			nWidth;						// 読込幅
	int			nHeight;					// 読込高
	int			nAlignedWidth;				// 64bit境界を考慮した1行要素数
	int			nNum;						// 読込数
	DateTime	dtST;						// 読込温度情報の開始日時
	float		fResTemp;					// 読込温度情報の分解能
	int16_t**	mTemp;						// 読込温度情報配列（nNum数動的に確保）
} DataRdTemp;


//---------------------------------------------------------------------------------------------------------------------
//	内部関数
//---------------------------------------------------------------------------------------------------------------------

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	_GRD_FindMaster
// [機能]	タグ名からGRD_CH_MASTERを検索
// [戻値]	見つかったエントリへのポインタ、未知タグはnullptr
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static const HSS_GRD_CHMASTER* _GRD_FindMaster(const char* szTag)
{
	for (int i = 0; GRD_CH_MASTER[i].szTag != nullptr; i++)
	{
		if (!strcmp(szTag, GRD_CH_MASTER[i].szTag))
		{
			return &GRD_CH_MASTER[i];
		}
	}
	return nullptr;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	_GRD_MakeCompact
// [機能]	アライメントパディング除去してコンパクトバッファ作成
// [戻値]	確保済みバッファ（呼び出し側でfree）、失敗時nullptr
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static uint8_t* _GRD_MakeCompact(
	const void*	pSrc,
	int			nW,
	int			nH,
	int			nAligned,
	int			nElemSize
)
{
	size_t	 nSz = (size_t)nW * nH * nElemSize;
	uint8_t* p	 = (uint8_t*)malloc(nSz);
	if (!p) return nullptr;
	const uint8_t* pS = (const uint8_t*)pSrc;
	for (int y = 0; y < nH; y++)
	{
		memcpy(p  + (size_t)y * nW		* nElemSize,
			   pS + (size_t)y * nAligned * nElemSize,
			   (size_t)nW * nElemSize);
	}
	return p;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	_GRD_Compress
// [機能]	BLOSC2圧縮実行
// [戻値]	0=正常 -1=異常
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int _GRD_Compress(
	const void*				pSrc,
	size_t					nSrcSize,
	uint8_t**				ppDst,
	size_t*					pnDstSize,
	const HSS_GRD_PARAMS&	prm,
	int						nTypeSize
)
{
	static const char* compNames[] = { "lz4", "zstd", nullptr };
	size_t	 nDstMax = nSrcSize + BLOSC2_MAX_OVERHEAD;
	uint8_t* pDst	 = (uint8_t*)malloc(nDstMax);
	if (!pDst) return -1;

	int nCompSize;
	if (prm.nCompressor == HSS_GRD_COMP_NONE)
	{
		memcpy(pDst, pSrc, nSrcSize);
		nCompSize = (int)nSrcSize;
	}
	else
	{
		blosc2_cparams cp					= BLOSC2_CPARAMS_DEFAULTS;
		cp.compcode							= blosc2_compname_to_compcode(compNames[prm.nCompressor]);
		cp.clevel							= prm.nLevel;
//@HW2026/03/27			cp.filters[BLOSC2_MAX_FILTERS - 1]	= BLOSC_SHUFFLE;
		cp.filters[BLOSC2_MAX_FILTERS - 2] = BLOSC_DELTA;
		cp.filters[BLOSC2_MAX_FILTERS - 1] = BLOSC_BITSHUFFLE;
		cp.typesize							= nTypeSize;
		cp.nthreads							= prm.nThreads;
		blosc2_context* cctx				= blosc2_create_cctx(cp);
		nCompSize = blosc2_compress_ctx(cctx, pSrc, (int32_t)nSrcSize,
										pDst, (int32_t)nDstMax);
		blosc2_free_ctx(cctx);
	}
	if (nCompSize <= 0) { free(pDst); return -1; }
	*ppDst	   = pDst;
	*pnDstSize = (size_t)nCompSize;
//printf("blosc2: compressor=%d level=%d threads=%d\n",prm.nCompressor, prm.nLevel, prm.nThreads);
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	_GRD_Decompress
// [機能]	BLOSC2展開実行
// [戻値]	0=正常 -1=異常
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int _GRD_Decompress(
	const uint8_t*	pComp,
	uint32_t		nCompSize,
	uint8_t*		pDec,
	uint32_t		nOrigSize,
	int				nCompressor,
	int				nThreads
)
{
	if (nCompressor == HSS_GRD_COMP_NONE)
	{
		memcpy(pDec, pComp, nOrigSize);
		return 0;
	}
	blosc2_dparams	dp	 = BLOSC2_DPARAMS_DEFAULTS;
	dp.nthreads 		 = nThreads;
	blosc2_context* dctx = blosc2_create_dctx(dp);
	int n = blosc2_decompress_ctx(dctx, pComp, nCompSize, pDec, nOrigSize);
	blosc2_free_ctx(dctx);
	return (n == (int)nOrigSize) ? 0 : -1;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	_GRD_SetChInfo
// [機能]	CHINFOセット
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void _GRD_SetChInfo(
	HSS_GRD_CHINFO& chi,
	const char* szTag,
	const char* szDataName,
	const char* szUnit,
	int   nDataType,
	int   nBitPos,
	int   nIsDummy,
	int   nCompressor,
	int   nCompLevel,
	float fScale,
	float fOffset,
	float fNoData,
	float fMin,
	float fMax,
	float fOption,
	uint32_t dwOffset,
	uint32_t dwCompSize,
	uint32_t dwOrigSize
)
{
	memset(&chi, 0, sizeof(chi));
	strncpy((char*)chi.szTagName,  szTag,	   sizeof(chi.szTagName)  - 1);
	strncpy((char*)chi.szDataName, szDataName, sizeof(chi.szDataName) - 1);
	strncpy((char*)chi.szUnit,	   szUnit,	   sizeof(chi.szUnit)	  - 1);
	chi.nDataType	 = (int8_t)nDataType;
	chi.nBitPos 	 = (int8_t)nBitPos;
	chi.nIsDummy	 = (int8_t)nIsDummy;
	chi.nCompressor  = (int8_t)nCompressor;
	chi.nCompLevel	 = (int8_t)nCompLevel;
	chi.fScale		 = fScale;
	chi.fOffset 	 = fOffset;
	chi.fNoData 	 = fNoData;
	chi.fMin		 = fMin;
	chi.fMax		 = fMax;
	chi.fOption 	 = fOption;
	chi.dwDataOffset = dwOffset;
	chi.dwDataSize	 = dwCompSize;
	chi.dwOrigSize	 = dwOrigSize;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	_GRD_FloatToInt16
// [機能]	float配列をAVX-512でint16にパッキング
//			NaN→HSS_GRD_NODATA_INT16、クリップ後スケール
// [戻値]	確保済みint16バッファ nW×nH（呼び出し側でfree）、失敗時nullptr
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline int16_t* _GRD_FloatToInt16(
	const float* pSrc,
	int 		 nW,
	int 		 nH,
	int 		 nAligned,
	float		 scale,
	float		 clip
)
{
	size_t	 n	  = (size_t)nW * nH;
	int16_t* pDst = (int16_t*)malloc(n * sizeof(int16_t));
	if (!pDst) return nullptr;

	__m512	  vScale = _mm512_set1_ps(scale);
	__m512	  vClipP = _mm512_set1_ps( clip);
	__m512	  vClipN = _mm512_set1_ps(-clip);
	__m512i   vND	 = _mm512_set1_epi32((int32_t)(int16_t)HSS_GRD_NODATA_INT16);

	size_t dst = 0;
	for (int y = 0; y < nH; y++)
	{
		const float* row = pSrc + (size_t)y * nAligned;
		for (int x = 0; x < nW - 15; x += 16, dst += 16)
		{
			__m512	  vVal = _mm512_loadu_ps(row + x);
			__mmask16 mVld = _mm512_cmp_ps_mask(vVal, vVal, _CMP_EQ_OQ);
			vVal = _mm512_min_ps(_mm512_max_ps(vVal, vClipN), vClipP);
			__m512i vI32 = _mm512_cvtps_epi32(_mm512_mul_ps(vVal, vScale));
			vI32 = _mm512_mask_blend_epi32(mVld, vND, vI32);
			_mm256_storeu_si256((__m256i*)(pDst + dst),
								_mm512_cvtepi32_epi16(vI32));
		}
		for (int x = (nW & ~15); x < nW; x++, dst++)
		{
			float v = row[x];
			if (isnan(v))
				pDst[dst] = HSS_GRD_NODATA_INT16;
			else
			{
				v = fmaxf(fminf(v, clip), -clip);
				pDst[dst] = (int16_t)(int32_t)(v * scale + 0.5f);
			}
		}
	}
	return pDst;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	_GRD_NeedNewFile
// [機能]	日単位GRDファイルを新規作成すべきか、既存ファイルへ追記すべきかを判定する
// [引数]	pszPath		: 出力ファイル名
//			DEM			: 空間参照情報
//			nHour		: 出力時刻（0～23）
//			nChTotal	: 出力チャンネル数
// [戻値]	true:新規作成、false:追記
// [備考]	開始時刻や間引きにより、その日の最初の出力が0時とは限らない。
//			前回実行の残りファイルへの混在を防ぐため、同じ実行で作成したファイル以外は、
//			格子・チャンネル数が一致し、当該時刻以降が未格納の場合（続きの実行）だけ追記する
// [作成]	2026/12/29	Claude（VER.0.4.8.000）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool _GRD_NeedNewFile(const char* pszPath, const DataDEM& DEM, int nHour, int nChTotal)
{
	static std::string	strLast;		// この実行で最後に出力したファイル
	const bool			bSameRun	= (strLast == pszPath);
	strLast	= pszPath;
	if (nHour == 0)
	{
		return true;
	}

	FILE*	fp	= fopen(pszPath, "rb");
	if (!fp)
	{
		return true;
	}
	HSS_GRD_HEADER	hdr;
	const size_t	nRead	= fread(&hdr, sizeof(hdr), 1, fp);
	fclose(fp);
	if (nRead != 1 || memcmp(hdr.szMagic, HSS_GRD_MAGIC, 7) != 0)
	{
		return true;
	}
	if (bSameRun)
	{
		return false;
	}
	bool	bAppend	= (hdr.nWidth == DEM.nWidth && hdr.nHeight == DEM.nHeight && hdr.nChNum == nChTotal);
	for (int h = nHour; h < 24; h++)
	{
		if (hdr.vOffset[h][0] != 0)
		{
			bAppend	= false;
		}
	}
	if (!bAppend)
	{
		printf("WriteGRD: 既存ファイルを新規作成し直します %s\n", pszPath);
	}
	return !bAppend;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	WriteGRD
// [機能]	タグ名配列で指定されたチャンネルをBLOSC2圧縮して1ファイルに保存
//
//			チャンネルはGRD_CH_MASTERで定義されたタグ名で指定する
//			格納順はpszTags[]の順に従う（ReadGRDはタグ名ベースで読むため順不同でOK）
//			圧縮設定はチャンネルごとにGRD_CH_MASTERから取得する
//			スレッド数のみprmから取得（全ch共通）
//
//			"BOUND"を指定した場合はB16ビットパック×16chをまとめて出力
//			有効閾値数分のみ有効ch、残りはダミーch（nIsDummy=1）
//			全16chが同一の圧縮データオフセットを参照（データは1本のみ書き込み）
//
// [引数]	pszPath		: 出力ファイル名
//			DEM			: 空間参照情報
//			AN			: 解析情報（mShtTemp, mBoundPacked, idx_orderを参照）
//			FL			: ベクトル解析結果
//			dt			: 基準時刻（mode=1：t0 = idx_order[1]、mode=0：idx_order[0]）
//			CFG			: 解析共通設定（出力ch=szGrdChTags/nGrdChNum、mode=nAnalOptFlow、閾値数=nCntThresholds）
//			prm			: スレッド数等の共通設定（圧縮種別・レベルはマスタ優先）
// [戻値]	0:正常 -1:異常
// [備考]	blosc2_init()実行済み前提。VER.0.4.6.413 で引数を ConfigCore 受けに統一し、
//			出力タグ列の構築（フロー未完了 AN.nFgFlow<1 時は TEMP/BOUND のみ）と mode 導出を本関数内へ集約。
// [作成]	2026/03/21	渡辺　裕朗
// [修正]	2026/03/22	渡辺　裕朗 / 2026/05/31 ConfigCore受けに変更（タグ組立内包）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int WriteGRD(
	const char* 		pszPath,
	const DataDEM&		DEM,
	const DataAnal& 	AN,
	const DataFlow& 	FL,
	const DateTime& 	dt,
	const ConfigCore&	CFG,
	const HSS_GRD_PARAMS& prm = HSS_GRD_PARAMS_DEFAULT
)
{
	const int	nW		= DEM.nWidth;
	const int	nH		= DEM.nHeight;
	const int	nAl		= DEM.nAlignedWidth;

	// データ保存モード（0:最新=idx_order[0] / 1:ベクトル解析t0=idx_order[1]）------------------------
	const int	mode	= (CFG.anal.nAnalOptFlow > 0) ? 1 : 0;

	// 出力タグ列を CFG から構築（フロー未完了時は TEMP/BOUND のみ。旧 OutputAnalyzeBinary から移設）---
	const char*	pszTags[GRD_CH_TAGS_MAX];
	int			nTags	= 0;
	for (int i = 0; i < CFG.grd.nGrdChNum && nTags < GRD_CH_TAGS_MAX; i++)
	{
		if (AN.nFgFlow < 1)
		{
			if (strcmp(CFG.grd.szGrdChTags[i], "TEMP") == 0 || strcmp(CFG.grd.szGrdChTags[i], "BOUND") == 0)
			{
				pszTags[nTags++] = CFG.grd.szGrdChTags[i];
			}
		}
		else
		{
			pszTags[nTags++] = CFG.grd.szGrdChTags[i];
		}
	}
	if (nTags == 0)
	{
		return -1;
	}

	// =========================================================================
	// STEP1: 有効タグ確認・nChTotal計算
	// =========================================================================
	bool hasBound  = false;
	int  nChTotal  = 0;
	for (int t = 0; t < nTags; t++)
	{
		const HSS_GRD_CHMASTER* m = _GRD_FindMaster(pszTags[t]);
		if (!m) continue;
		if (m->nDataType == HSS_GRD_TYPE_B16)
		{
			hasBound  = true;
			nChTotal += 16;
		}
		else
		{
			nChTotal++;
		}
	}
	if (nChTotal == 0) return -1;

	// =========================================================================
	// STEP2: ヘッダ構築（その日の最初の出力は新規、それ以外は既存を読み直す）
	// =========================================================================
	HSS_GRD_HEADER hdr;
	memset(&hdr, 0, sizeof(hdr));

	const bool bFirstHour = _GRD_NeedNewFile(pszPath, DEM, dt.hour, nChTotal);

	if (!bFirstHour)
	{
		// 既存ファイルからヘッダを読み込む
		FILE* fpRd = fopen(pszPath, "rb");
		if (!fpRd)
		{
			printf("WriteGRD: 追記先ファイルなし（時刻%02d:%s）\n",
				   dt.hour, pszPath);
			return -1;
		}
		fread(&hdr, sizeof(hdr), 1, fpRd);
		fclose(fpRd);
		if (memcmp(hdr.szMagic, HSS_GRD_MAGIC, 7) != 0)
		{
			printf("WriteGRD: マジック不一致 %s\n", pszPath);
			return -1;
		}
	}
	else
	{
		// 新規ヘッダ設定
		memcpy(hdr.szMagic, HSS_GRD_MAGIC, 8);
		hdr.nVersion		= HSS_GRD_VERSION;
		hdr.nCount			= 0;
		hdr.dLonOrigin		= DEM.dLonOrigin;
		hdr.dLatOrigin		= DEM.dLatOrigin;
		hdr.dResX			= DEM.dResX;
		hdr.dResY			= DEM.dResY;
		hdr.nWidth			= nW;
		hdr.nHeight			= nH;
		hdr.nAlignedWidth	= nAl;
		hdr.nChNum			= (int16_t)nChTotal;
		hdr.nCompressor		= (int8_t)prm.nCompressor;
		hdr.nCompLevel		= (int8_t)prm.nLevel;
		hdr.nCompThreads	= (int8_t)prm.nThreads;
	}

	// =========================================================================
	// STEP3: データ変換・圧縮
	// =========================================================================
	struct ChBuf {
		const HSS_GRD_CHMASTER* m;
		uint8_t* pComp;
		size_t	 nCompSz;
		size_t	 nOrigSz;
	} chBufs[GRD_CH_TAGS_MAX];
	int nChBufs = 0;

	uint8_t*				pBoundComp		= nullptr;
	size_t					nBoundCompSz	= 0;
	size_t					nBoundOrigSz	= 0;
	const HSS_GRD_CHMASTER*	pBoundMaster	= nullptr;

	for (int t = 0; t < nTags; t++)
	{
		const HSS_GRD_CHMASTER* m = _GRD_FindMaster(pszTags[t]);
		if (!m) continue;

		HSS_GRD_PARAMS chPrm;
		chPrm.nCompressor	= m->nCompressor;
		chPrm.nLevel		= m->nCompLevel;
		chPrm.nThreads		= prm.nThreads;

		// ─── BOUND（B16ビットパック）────────────────────────────────────────
		if (m->nDataType == HSS_GRD_TYPE_B16)
		{
			if (!AN.ring.mBoundPacked[AN.ring.idx_order[mode]]) continue;
			pBoundMaster			= m;
			nBoundOrigSz			= (size_t)nW * nH * sizeof(uint16_t);
			uint8_t* pCmp			= _GRD_MakeCompact(
				AN.ring.mBoundPacked[AN.ring.idx_order[mode]],
				nW, nH, nAl, sizeof(uint16_t));
			if (!pCmp) goto err_cleanup;
			int ret = _GRD_Compress(pCmp, nBoundOrigSz,
									&pBoundComp, &nBoundCompSz,
									chPrm, sizeof(uint16_t));
			free(pCmp);
			if (ret < 0) goto err_cleanup;
			continue;
		}

		// ─── 通常ch（INT16）─────────────────────────────────────────────────
		if (nChBufs >= GRD_CH_TAGS_MAX) continue;

		ChBuf& cb  = chBufs[nChBufs];
		cb.m	   = m;
		cb.pComp   = nullptr;
		cb.nOrigSz = (size_t)nW * nH * sizeof(int16_t);

		const char* tag  = pszTags[t];
		uint8_t*	pCmp = nullptr;

		if (!strcmp(tag, "TEMP"))
		{
			pCmp = _GRD_MakeCompact(AN.ring.mShtTemp[AN.ring.idx_order[mode]],
									nW, nH, nAl, sizeof(int16_t));
		}
		else
		{
			const float* pFloat = nullptr;
			if		(!strcmp(tag, "FLOWU"))		pFloat = FL.pFlowU;
			else if (!strcmp(tag, "FLOWV"))		pFloat = FL.pFlowV;
			else if (!strcmp(tag, "MAGNITUDE"))	pFloat = FL.pMagnitude;
			else if (!strcmp(tag, "DIVERG"))	pFloat = FL.pDiverg;
			else if (!strcmp(tag, "VORTICITY"))	pFloat = FL.pVorticity;
			if (!pFloat) continue;

			float scale = 1.0f / m->fScale;
			int16_t* pI16 = _GRD_FloatToInt16(pFloat, nW, nH, nAl,
											   scale, m->fClip);
			if (!pI16) goto err_cleanup;
			pCmp = (uint8_t*)pI16;
		}
		if (!pCmp) goto err_cleanup;

		int ret = _GRD_Compress(pCmp, cb.nOrigSz,
								&cb.pComp, &cb.nCompSz,
								chPrm, sizeof(int16_t));
		free(pCmp);
//printf("TEMP compress: ret=%d origSz=%zu compSz=%zu ratio=%.1f%%\n",ret, cb.nOrigSz, cb.nCompSz, (double)cb.nCompSz / cb.nOrigSz * 100.0);
   		if (ret < 0)
   		{
			goto err_cleanup;
		}
		nChBufs++;
	}

	// =========================================================================
	// STEP4: CHINFO構築（新規作成時に書き込む）
	// =========================================================================
	{
		HSS_GRD_CHINFO chi[GRD_CH_TAGS_MAX + 16];
		memset(chi, 0, sizeof(chi));

		// データオフセット起点:
		//   ヘッダ + CHINFO群 の直後 = 最初の時刻ブロックの先頭
		uint32_t dwOff0 = (uint32_t)(sizeof(HSS_GRD_HEADER)
									+ sizeof(HSS_GRD_CHINFO) * nChTotal);
		uint32_t dwOff  = dwOff0;
		int		 chiIdx = 0;

		// 通常ch
		for (int i = 0; i < nChBufs; i++)
		{
			const HSS_GRD_CHMASTER* m = chBufs[i].m;
			_GRD_SetChInfo(chi[chiIdx],
				m->szTag, m->szDataName, m->szUnit,
				HSS_GRD_TYPE_INT16,
				0, 0,
				m->nCompressor, m->nCompLevel,
				m->fScale, 0.0f,
				(float)HSS_GRD_NODATA_INT16,
				m->fMin, m->fMax, 0.0f,
				dwOff,
				(uint32_t)chBufs[i].nCompSz,
				(uint32_t)chBufs[i].nOrigSz);
			dwOff  += (uint32_t)chBufs[i].nCompSz;
			chiIdx++;
		}

		// BOUNDチャンネル（16ch固定・全て同一オフセット）
		if (hasBound && pBoundComp && pBoundMaster)
		{
			uint32_t dwBoundOff = dwOff;
			for (int bit = 0; bit < 16; bit++)
			{
				char szTag[16];
				snprintf(szTag, sizeof(szTag), "BOUND_%d", bit);
				int   isDummy = (bit >= CFG.threshold.nCntThresholds) ? 1 : 0;
				float fThr    = isDummy ? NAN : (float)AN.ring.nvThresholdsScaled[bit] * HSS_GRD_RES_TEMP;
				_GRD_SetChInfo(chi[chiIdx],
					szTag, "BoundMask", "degC",
					HSS_GRD_TYPE_B16,
					bit, isDummy,
					pBoundMaster->nCompressor,
					pBoundMaster->nCompLevel,
					1.0f, 0.0f,
					(float)HSS_GRD_NODATA_B16,
					0.0f, 1.0f, fThr,
					dwBoundOff,
					(uint32_t)nBoundCompSz,
					(uint32_t)nBoundOrigSz);
				chiIdx++;
			}
		}

		// =========================================================================
		// STEP5: ファイル書き込み
		// =========================================================================
		FILE* fp = nullptr;
		if (bFirstHour)
		{
			// その日の最初の出力 → 上書きでファイル作成
			fp = fopen(pszPath, "wb");
			if (!fp) goto err_cleanup;
			fwrite(&hdr, sizeof(hdr), 1, fp);
			fwrite(chi,  sizeof(HSS_GRD_CHINFO), nChTotal, fp);

			// 各chのオフセットを記録しながらデータ書き込み
			{
				int ciIdx = 0;
				for (int i = 0; i < nChBufs; i++)
				{
					hdr.vOffset[dt.hour][ciIdx++] = (uint32_t)ftell(fp);
					fwrite(chBufs[i].pComp, chBufs[i].nCompSz, 1, fp);
				}
				if (hasBound && pBoundComp)
				{
					uint32_t dwBoundOff = (uint32_t)ftell(fp);
					for (int bit = 0; bit < 16; bit++)
						hdr.vOffset[dt.hour][ciIdx + bit] = dwBoundOff;
					fwrite(pBoundComp, nBoundCompSz, 1, fp);
				}
			}
			hdr.nCount++;
			hdr.vDateTimet[dt.hour] = dt;

			// ヘッダ更新（vOffset確定後）
			fseek(fp, 0, SEEK_SET);
			fwrite(&hdr, sizeof(hdr), 1, fp);
			fclose(fp);
		}
		else
		{
			// Step1: rb で現在の末尾位置取得
			fp = fopen(pszPath, "rb");
			if (!fp)
			{
				printf("WriteGRD: 追記先ファイルなし %s\n", pszPath);
				goto err_cleanup;
			}
			fseek(fp, 0, SEEK_END);
			uint32_t dwCur = (uint32_t)ftell(fp);
			fclose(fp);

			// Step2: ab でデータブロック追記・各chオフセット記録
			fp = fopen(pszPath, "ab");
			if (!fp) goto err_cleanup;
			{
				int ciIdx = 0;
				for (int i = 0; i < nChBufs; i++)
				{
					hdr.vOffset[dt.hour][ciIdx++] = dwCur;
					fwrite(chBufs[i].pComp, chBufs[i].nCompSz, 1, fp);
					dwCur += (uint32_t)chBufs[i].nCompSz;
				}
				if (hasBound && pBoundComp)
				{
					for (int bit = 0; bit < 16; bit++)
						hdr.vOffset[dt.hour][ciIdx + bit] = dwCur;
					fwrite(pBoundComp, nBoundCompSz, 1, fp);
				}
			}
			fclose(fp);

			hdr.nCount++;
			hdr.vDateTimet[dt.hour] = dt;

			// Step3: rb+ でヘッダ更新
			fp = fopen(pszPath, "rb+");
			if (!fp) goto err_cleanup;
			fseek(fp, 0, SEEK_SET);
			fwrite(&hdr, sizeof(hdr), 1, fp);
			fclose(fp);
		}
	}

	// 正常終了
	for (int i = 0; i < nChBufs; i++) free(chBufs[i].pComp);
	if (pBoundComp) free(pBoundComp);
	return 0;

err_cleanup:
	for (int i = 0; i < nChBufs; i++)
	{
		if (chBufs[i].pComp) free(chBufs[i].pComp);
	}
	if (pBoundComp) free(pBoundComp);
	return -1;
}


//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	_WriteGRD_Single（内部共通処理）
// [関数]	WriteGRD_Int16 / WriteGRD_Float / WriteGRD_UInt8
// [機能]	単一チャンネル版（WriteTIFF_*互換）
// [戻値]	0:正常 -1:異常
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline int _WriteGRD_Single(
	const char* 		  pszPath,
	const DataDEM&		  DEM,
	const void* 		  pData,
	const DateTime& 	  dt,
	const char* 		  szTag,
	const char* 		  szUnit,
	int 				  nDataType,
	float				  fScale,
	float				  fOffset,
	float				  fNoData,
	int 				  nElemSize,
	const HSS_GRD_PARAMS& prm
)
{
	uint8_t* pC = _GRD_MakeCompact(pData, DEM.nWidth, DEM.nHeight,
								   DEM.nAlignedWidth, nElemSize);
	if (!pC) return -1;
	size_t	 nOrig	 = (size_t)DEM.nWidth * DEM.nHeight * nElemSize;
	uint8_t* pComp	 = nullptr;
	size_t	 nCompSz = 0;
	if (_GRD_Compress(pC, nOrig, &pComp, &nCompSz, prm, nElemSize) < 0)
	{
		free(pC); return -1;
	}
	free(pC);

	HSS_GRD_HEADER hdr;
	memset(&hdr, 0, sizeof(hdr));
	memcpy(hdr.szMagic, HSS_GRD_MAGIC, 8);
	hdr.nVersion		= HSS_GRD_VERSION;
	hdr.vDateTimet[0]	= dt;			// 暫定で1データ用
	hdr.dLonOrigin	 	= DEM.dLonOrigin;
	hdr.dLatOrigin	 	= DEM.dLatOrigin;
	hdr.dResX		 	= DEM.dResX;
	hdr.dResY		 	= DEM.dResY;
	hdr.nWidth		 	= DEM.nWidth;
	hdr.nHeight 	 	= DEM.nHeight;
	hdr.nAlignedWidth	= DEM.nAlignedWidth;
	hdr.nChNum		 	= 1;			// 暫定で1データ用
	hdr.nCompressor		= (int8_t)prm.nCompressor;
	hdr.nCompLevel	 	= (int8_t)prm.nLevel;
	hdr.nCompThreads	= (int8_t)prm.nThreads;

	HSS_GRD_CHINFO chi;
	uint32_t dwOff = (uint32_t)(sizeof(HSS_GRD_HEADER) + sizeof(HSS_GRD_CHINFO));
	_GRD_SetChInfo(chi,
		szTag, szTag, szUnit,
		nDataType,
		0, 0,							// nBitPos, nIsDummy
		prm.nCompressor, prm.nLevel,
		fScale, fOffset, fNoData,
		0.0f, 0.0f, 0.0f,
		dwOff, (uint32_t)nCompSz, (uint32_t)nOrig);

	FILE* fp = fopen(pszPath, "wb");
	if (!fp) { free(pComp); return -1; }
	fwrite(&hdr,  sizeof(hdr), 1, fp);
	fwrite(&chi,  sizeof(chi), 1, fp);
	fwrite(pComp, nCompSz, 1, fp);
	fclose(fp);
	free(pComp);
	return 0;
}

inline int WriteGRD_Int16(
	const char* pszPath, const DataDEM& DEM, const int16_t* pData,
	const DateTime& dt,
	const char* szTag = "DATA", const char* szUnit = "",
	float fScale = 1.0f, float fOffset = 0.0f,
	const HSS_GRD_PARAMS& prm = HSS_GRD_PARAMS_DEFAULT
)
{
	return _WriteGRD_Single(pszPath, DEM, pData, dt, szTag, szUnit,
		HSS_GRD_TYPE_INT16, fScale, fOffset,
		(float)HSS_GRD_NODATA_INT16, sizeof(int16_t), prm);
}

inline int WriteGRD_Float(
	const char* pszPath, const DataDEM& DEM, const int16_t* pData,
	const DateTime& dt,
	const char* szTag = "DATA", const char* szUnit = "",
	float fScale = 1.0f, float fOffset = 0.0f,
	const HSS_GRD_PARAMS& prm = HSS_GRD_PARAMS_DEFAULT
)
{
	return _WriteGRD_Single(pszPath, DEM, pData, dt, szTag, szUnit,
		HSS_GRD_TYPE_FLOAT32, fScale, fOffset,
		HSS_GRD_NODATA_FLOAT, sizeof(float), prm);
}

inline int WriteGRD_UInt8(
	const char* pszPath, const DataDEM& DEM, const int16_t* pData,
	const DateTime& dt,
	const char* szTag = "DATA", const char* szUnit = "",
	float fScale = 1.0f, float fOffset = 0.0f,
	const HSS_GRD_PARAMS& prm = HSS_GRD_PARAMS_DEFAULT
)
{
	return _WriteGRD_Single(pszPath, DEM, pData, dt, szTag, szUnit,
		HSS_GRD_TYPE_UINT8, fScale, fOffset,
		(float)HSS_GRD_NODATA_UINT8, sizeof(uint8_t), prm);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	_DecompressTempGRD
// [機能]	読込バッファの1時刻分を展開してDataRdTempに格納
// [引数]	BUF		: 読込バッファ（ReadTempGRDで確保済み）
//			nIdx	: 読込インデックス（0〜BUF.nCnt-1）
//			DT		: 読込先（DT.mTemp[nIdx]に書き込む）
// [戻値]	0:正常 -1:異常
// [備考]	OpenMP並列呼び出し可（各nIdxは独立）
// [作成]	2026/03/27	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline int _DecompressTempGRD(
	HSS_GRD_RDBUFFER&	BUF,
	int					nIdx,
	DataRdTemp&			DT
)
{
	if (nIdx < 0 || nIdx >= BUF.nCnt)	return -1;
	if (!BUF.mBuf[nIdx])				return -1;
	if (!DT.mTemp || !DT.mTemp[nIdx])	return -1;

	const HSS_GRD_CHINFO&	chi			= BUF.CH[nIdx];
	const int				nW			= BUF.HDR.nWidth;
	const int				nH			= BUF.HDR.nHeight;
	const int				nAl			= DT.nAlignedWidth;
	const int				chComp		= (uint8_t)chi.nCompressor;
	const int				chThreads	= BUF.HDR.nCompThreads;
	const uint32_t			nCompSz		= chi.dwDataSize;
	const uint32_t			nOrigSz		= chi.dwOrigSize;

	uint8_t* pDec = (uint8_t*)malloc(nOrigSz);
	if (!pDec) return -1;

	if (_GRD_Decompress(BUF.mBuf[nIdx], nCompSz,
						pDec, nOrigSz,
						chComp, chThreads) < 0)
	{
		free(pDec);
		printf("_DecompressTempGRD: decompress failed idx=%d compSz=%u origSz=%u\n",
			   nIdx, nCompSz, nOrigSz);
		return -1;
	}

	// コンパクト（nW×nH）→ nAlignedWidth展開
	const int16_t* pSrc = (const int16_t*)pDec;
	int16_t*       pDst = DT.mTemp[nIdx];
	for (int y = 0; y < nH; y++)
	{
		memcpy(pDst + (size_t)y * nAl,
			   pSrc + (size_t)y * nW,
			   (size_t)nW * sizeof(int16_t));
		for (int x = nW; x < nAl; x++)
			pDst[(size_t)y * nAl + x] = HSS_GRD_NODATA_INT16;
	}
	free(pDec);
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	ReadGRD
// [機能]	GRDファイルを読み込む（タグ名ベース・格納順非依存・複数時刻対応）
//			szTagNameで出力先を決定するため格納順が変わっても正しく読める
//			TEMP		→ mShtTemp[idx_order[0]]（int16のまま）
//			FLOWU/V/MAGNITUDE/DIVERG/VORTICITY → float展開
//			BOUND_*		→ mBoundPacked[idx_order[0]]（B16、1回だけ展開）
//			各chの展開にはCHINFO.nCompressorを使用（HEADER値ではなく）
// [引数]	pszPath		: 入力ファイル名
//			nRdHour		: 読込時刻（0〜23）
//			DEM			: 空間参照（アライメント情報取得用）
//			CFG			: 共通設定（ConfigCore、BOUND閾値の書き戻し先等）
//			pAN			: 出力先DataAnal（NULLで温度・BOUNDスキップ）
//			pFL			: 出力先DataFlow（NULLでベクトルスキップ）
//			pHdr		: ヘッダ出力（NULL可）
// [戻値]	0:正常 -1:異常
// [修正]	2026/03/27	複数時刻対応（vOffset参照）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int ReadGRD(
	const char* 	pszPath,
	int				nRdHour,
	const DataDEM&	DEM,
	ConfigCore&		CFG,
	DataAnal*		pAN,
	DataFlow*		pFL,
	HSS_GRD_HEADER* pHdr = nullptr
)
{
	FILE* fp = fopen(pszPath, "rb");
	if (!fp)
	{
		printf("ReadGRD: open failed %s\n", pszPath);
		return -1;
	}

	HSS_GRD_HEADER hdr;
	fread(&hdr, sizeof(hdr), 1, fp);
	if (memcmp(hdr.szMagic, HSS_GRD_MAGIC, 7) != 0)
	{
		fclose(fp);
		printf("ReadGRD: bad magic\n");
		return -1;
	}
	if (pHdr) *pHdr = hdr;

	// CHINFO読み込み
	const int nChRead   = hdr.nChNum;
	const int nChToRead = (nChRead < GRD_CH_TAGS_MAX + 16)
						? nChRead : GRD_CH_TAGS_MAX + 16;
	HSS_GRD_CHINFO chi[GRD_CH_TAGS_MAX + 16];
	memset(chi, 0, sizeof(chi));
	fread(chi, sizeof(HSS_GRD_CHINFO), nChToRead, fp);

	const int nW  = hdr.nWidth;
	const int nH  = hdr.nHeight;
	const int nAl = DEM.nAlignedWidth;

	// =========================================================================
	// 複数時刻対応: nRdHour のvOffset[h][ch]を直接参照
	// =========================================================================
	// nRdHourの有効性チェック
	// vOffset[h][0]==0 → 未格納（0時も格納されているとは限らない）
	if (nRdHour < 0 || nRdHour >= 24
		|| hdr.vOffset[nRdHour][0] == 0)
	{
		fclose(fp);
		printf("ReadGRD: hour %d not stored in %s\n", nRdHour, pszPath);
		return -1;
	}

	// ファイルサイズ取得（最終chのサイズ計算用）
	fseek(fp, 0, SEEK_END);
	uint32_t dwFileSize = (uint32_t)ftell(fp);

	// 次の格納済み時刻の先頭オフセット（最終chのサイズ計算用）
	uint32_t dwHourEnd = dwFileSize;
	for (int hh = nRdHour + 1; hh < 24; hh++)
	{
		if (hdr.vOffset[hh][0] > 0)
		{
			dwHourEnd = hdr.vOffset[hh][0];
			break;
		}
	}

	// chインデックス（CHINFOループ内でインクリメント）
	int chGlobalIdx = 0;

	int16_t*  pDstTemp  = pAN ? pAN->ring.mShtTemp[pAN->ring.idx_order[0]]   : nullptr;
	uint16_t* pDstBound = (pAN && pAN->ring.mBoundPacked[pAN->ring.idx_order[0]])
						? pAN->ring.mBoundPacked[pAN->ring.idx_order[0]] : nullptr;
	bool boundLoaded = false;

	for (int ch = 0; ch < nChToRead; ch++)
	{
		const char* tag      = (const char*)chi[ch].szTagName;
		const int   dtype    = (uint8_t)chi[ch].nDataType;
		const int   chComp   = (uint8_t)chi[ch].nCompressor;
		const int   chThreads= hdr.nCompThreads;

		// 実際の読み込み位置・サイズ（vOffset[h][chGlobalIdx]直接参照）
		uint32_t dwActualOff = hdr.vOffset[nRdHour][chGlobalIdx];
		uint32_t dwActualSz;
		{
			// 次の異なるオフセットを持つch → サイズ計算
			uint32_t dwNext = dwHourEnd;
			for (int nn = chGlobalIdx + 1; nn < nChToRead; nn++)
			{
				if (hdr.vOffset[nRdHour][nn] != dwActualOff)
				{
					dwNext = hdr.vOffset[nRdHour][nn];
					break;
				}
			}
			dwActualSz = dwNext - dwActualOff;
		}
		uint32_t dwOrigSz = chi[ch].dwOrigSize;
		chGlobalIdx++;

		// ─── B16型（BOUND）──────────────────────────────────────────────────
		if (dtype == HSS_GRD_TYPE_B16)
		{
			if (chi[ch].nIsDummy)				continue;
			if (boundLoaded || !pDstBound)		continue;

			fseek(fp, (long)dwActualOff, SEEK_SET);
			uint8_t* pComp = (uint8_t*)malloc(dwActualSz);
			uint8_t* pDec  = (uint8_t*)malloc(dwOrigSz);
			if (!pComp || !pDec)
			{
				free(pComp); free(pDec);
				fclose(fp);
				return -1;
			}
			fread(pComp, dwActualSz, 1, fp);
			if (_GRD_Decompress(pComp, dwActualSz,
								pDec, dwOrigSz,
								chComp, chThreads) < 0)
			{
				free(pComp); free(pDec);
				fclose(fp);
				printf("ReadGRD: BOUND decompress failed ch=%d\n", ch);
				return -1;
			}
			free(pComp);

			// uint16のままnAlignedWidthに展開
			const uint16_t* pSrc16 = (const uint16_t*)pDec;
			for (int y = 0; y < nH; y++)
			{
				memcpy(pDstBound + (size_t)y * nAl,
					   pSrc16    + (size_t)y * nW,
					   (size_t)nW * sizeof(uint16_t));
				for (int x = nW; x < nAl; x++)
					pDstBound[(size_t)y * nAl + x] = 0;
			}
			free(pDec);
			boundLoaded = true;

			// 閾値情報を復元（nCntThresholds は ConfigCore へ、nvThresholds は DataAnal へ）
			{
				CFG.threshold.nCntThresholds = 0;
				for (int bc = 0; bc < nChToRead; bc++)
				{
					if ((uint8_t)chi[bc].nDataType != HSS_GRD_TYPE_B16) continue;
					if (chi[bc].nIsDummy) continue;
					int bit = (uint8_t)chi[bc].nBitPos;
					if (bit < 16)
					{
						if (pAN) pAN->ring.nvThresholdsScaled[bit] = (int16_t)lroundf(chi[bc].fOption * HSS_GRD_FAC_TEMP);
						if (bit + 1 > CFG.threshold.nCntThresholds)
							CFG.threshold.nCntThresholds = bit + 1;
					}
				}
			}
			continue;
		}

		// ─── 通常型（INT16）─────────────────────────────────────────────────
		bool   isTemp  = !strcmp(tag, "TEMP");
		float* pDstFlt = nullptr;
		if		(!strcmp(tag, "FLOWU"))		pDstFlt = pFL ? pFL->pFlowU     : nullptr;
		else if (!strcmp(tag, "FLOWV"))		pDstFlt = pFL ? pFL->pFlowV     : nullptr;
		else if (!strcmp(tag, "MAGNITUDE"))	pDstFlt = pFL ? pFL->pMagnitude : nullptr;
		else if (!strcmp(tag, "DIVERG"))	pDstFlt = pFL ? pFL->pDiverg    : nullptr;
		else if (!strcmp(tag, "VORTICITY"))	pDstFlt = pFL ? pFL->pVorticity : nullptr;

		bool doTemp  = isTemp  && pDstTemp;
		bool doFloat = !isTemp && pDstFlt;
		if (!doTemp && !doFloat) continue;

		fseek(fp, (long)dwActualOff, SEEK_SET);
		uint8_t* pComp = (uint8_t*)malloc(dwActualSz);
		uint8_t* pDec  = (uint8_t*)malloc(dwOrigSz);
		if (!pComp || !pDec)
		{
			free(pComp); free(pDec);
			fclose(fp);
			return -1;
		}
		fread(pComp, dwActualSz, 1, fp);
		if (_GRD_Decompress(pComp, dwActualSz,
							pDec, dwOrigSz,
							chComp, chThreads) < 0)
		{
			free(pComp); free(pDec);
			fclose(fp);
			printf("ReadGRD: decompress failed ch=%d\n", ch);
			return -1;
		}
		free(pComp);

		const int16_t* pSrc16 = (const int16_t*)pDec;
		const float    fScale = chi[ch].fScale;
		const int16_t  nodata = (int16_t)(int)chi[ch].fNoData;

		if (doTemp)
		{
			// TEMP: int16のままnAlignedWidthに展開
			for (int y = 0; y < nH; y++)
			{
				memcpy(pDstTemp + (size_t)y * nAl,
					   pSrc16   + (size_t)y * nW,
					   (size_t)nW * sizeof(int16_t));
				for (int x = nW; x < nAl; x++)
					pDstTemp[(size_t)y * nAl + x] = HSS_GRD_NODATA_INT16;
			}
		}
		else
		{
			// float系: AVX-512でint16×fScale→float変換・nAlignedWidth展開
			__m512  vScale = _mm512_set1_ps(fScale);
			__m512i vND16  = _mm512_set1_epi32((int32_t)nodata);
			for (int y = 0; y < nH; y++)
			{
				const int16_t* row16 = pSrc16  + (size_t)y * nW;
				float*         rowF  = pDstFlt + (size_t)y * nAl;
				int x = 0;
				for (; x <= nW - 16; x += 16)
				{
					__m256i  vI16 = _mm256_loadu_si256((const __m256i*)(row16 + x));
					__m512i  vI32 = _mm512_cvtepi16_epi32(vI16);
					__mmask16 mND = _mm512_cmpeq_epi32_mask(vI32, vND16);
					__m512   vF   = _mm512_mul_ps(_mm512_cvtepi32_ps(vI32), vScale);
					vF = _mm512_mask_mov_ps(vF, mND, _mm512_set1_ps(NAN));
					_mm512_storeu_ps(rowF + x, vF);
				}
				for (; x < nW; x++)
					rowF[x] = (row16[x] == nodata) ? NAN : row16[x] * fScale;
				for (int px = nW; px < nAl; px++)
					rowF[px] = NAN;
			}
		}
		free(pDec);
	}

	fclose(fp);
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	ReadTempGRD
// [機能]	GRDファイルからTEMPチャンネルを読み込む（複数時刻対応）
//			Phase1: ヘッダ・CHINFO読込・バッファ確保
//			Phase2: 圧縮データをシリアルread（I/O集約）
//			Phase3: OpenMP並列で_DecompressTempGRD
//			Phase4: 一時メモリ解放
// [引数]	pszPath	: 入力ファイル名（日単位）
//			nIdxST	: 読込開始時刻（0〜23）
//			nCntRd	: 読込時刻数
//			DEM		: 空間参照（nAlignedWidth取得用）
//			DT		: 読込先（本関数内でmTempを確保する）
// [戻値]	実際に読み込んだ時刻数（>=0）、エラー時-1
// [備考]	呼び出し側でFreeDataRdTempを呼ぶこと
// [作成]	2026/03/27	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int ReadTempGRD(
	const char* 	pszPath,
	int				nIdxST,
	int				nCntRd,
	const DataDEM&	DEM,
	DataRdTemp&		DT
)
{
	// =========================================================================
	// Phase1: ヘッダ・CHINFO読込 → 読込時刻リスト作成
	// =========================================================================
	FILE* fp = fopen(pszPath, "rb");
	if (!fp)
	{
		printf("ReadTempGRD: open failed %s\n", pszPath);
		return -1;
	}

	HSS_GRD_RDBUFFER BUF;
	memset(&BUF, 0, sizeof(BUF));

	fread(&BUF.HDR, sizeof(BUF.HDR), 1, fp);
	if (memcmp(BUF.HDR.szMagic, HSS_GRD_MAGIC, 7) != 0)
	{
		fclose(fp);
		printf("ReadTempGRD: bad magic %s\n", pszPath);
		return -1;
	}

	const int nW  = BUF.HDR.nWidth;
	const int nH  = BUF.HDR.nHeight;
	const int nAl = DEM.nAlignedWidth;

	// CHINFO読込
	const int nChToRead = (BUF.HDR.nChNum < GRD_CH_TAGS_MAX + 16)
						? BUF.HDR.nChNum : GRD_CH_TAGS_MAX + 16;
	HSS_GRD_CHINFO chi[GRD_CH_TAGS_MAX + 16];
	memset(chi, 0, sizeof(chi));
	fread(chi, sizeof(HSS_GRD_CHINFO), nChToRead, fp);

	// TEMPチャンネル検索
	int chiTempIdx = -1;
	for (int c = 0; c < nChToRead; c++)
	{
		if (!strcmp((const char*)chi[c].szTagName, "TEMP"))
		{
			chiTempIdx = c;
			break;
		}
	}
	if (chiTempIdx < 0)
	{
		fclose(fp);
		printf("ReadTempGRD: TEMP ch not found\n");
		return -1;
	}

	// ファイルサイズ取得（最終時刻のサイズ計算用）
	fseek(fp, 0, SEEK_END);
	uint32_t dwFileSize = (uint32_t)ftell(fp);

	// 読み込む時刻リスト作成（格納済み時刻のみ）
	int nActualCnt = 0;
	int rdHours[24];
	for (int hi = nIdxST; hi < nIdxST + nCntRd && hi < 24; hi++)
	{
		// 格納の有無はvOffset > 0で判定（0時も格納されているとは限らない）
		if (BUF.HDR.vOffset[hi][0] > 0)
		{
			rdHours[nActualCnt++] = hi;
		}
	}
	if (nActualCnt == 0)
	{
		fclose(fp);
		return 0;
	}

	// DataRdTemp初期化
	DT.nWidth		 = nW;
	DT.nHeight		 = nH;
	DT.nAlignedWidth = nAl;
	DT.nNum			 = nActualCnt;
	DT.dtST			 = BUF.HDR.vDateTimet[rdHours[0]];
	DT.fResTemp		 = chi[chiTempIdx].fScale;

	// mTemp確保
	DT.mTemp = (int16_t**)_mm_malloc(sizeof(int16_t*) * nActualCnt, 64);
	if (!DT.mTemp) { fclose(fp); return -1; }
	memset(DT.mTemp, 0, sizeof(int16_t*) * nActualCnt);
	for (int i = 0; i < nActualCnt; i++)
	{
		DT.mTemp[i] = (int16_t*)_mm_malloc(
			(size_t)nAl * nH * sizeof(int16_t), 64);
		if (!DT.mTemp[i])
		{
			for (int j = 0; j < i; j++) _mm_free(DT.mTemp[j]);
			_mm_free(DT.mTemp);
			DT.mTemp = nullptr;
			fclose(fp);
			return -1;
		}
	}

	// =========================================================================
	// Phase2: 各時刻のCHINFO（サイズ）を計算してシリアルread
	//
	// 時刻hのTEMP圧縮サイズ:
	//   TEMPのみ格納の場合: vOffset[h+1] - vOffset[h]
	//   複数ch格納の場合:   TEMPのch内相対位置 + 時刻hブロック先頭
	//                       ただし現状はTEMPのみなので vOffset差分 = TEMPサイズ
	//
	// dwDataOffset: 圧縮データの絶対位置 = vOffset[h] + TEMPのブロック内相対位置
	//   TEMPが先頭chの場合: dwDataOffset = vOffset[h] （相対位置=0）
	// =========================================================================
	HSS_GRD_CHINFO* chiArr = (HSS_GRD_CHINFO*)malloc(
		sizeof(HSS_GRD_CHINFO) * nActualCnt);
	if (!chiArr)
	{
		for (int i = 0; i < nActualCnt; i++) _mm_free(DT.mTemp[i]);
		_mm_free(DT.mTemp);
		DT.mTemp = nullptr;
		fclose(fp);
		return -1;
	}

	// vOffset[h][chiTempIdx] でTEMPオフセットを直接取得
	for (int i = 0; i < nActualCnt; i++)
	{
		int h = rdHours[i];

		// TEMPオフセット直接取得
		uint32_t dwTempOff = BUF.HDR.vOffset[h][chiTempIdx];

		// TEMPサイズ: 次の異なるオフセットのch or 次時刻先頭まで
		uint32_t dwNext = dwFileSize;
		for (int hh = h + 1; hh < 24; hh++)
		{
			if (BUF.HDR.vOffset[hh][0] > 0)
			{
				dwNext = BUF.HDR.vOffset[hh][0];
				break;
			}
		}
		// 同時刻で次chが別オフセットを持つ場合はそちらを優先
		for (int nn = chiTempIdx + 1; nn < nChToRead; nn++)
		{
			uint32_t dwNN = BUF.HDR.vOffset[h][nn];
			if (dwNN != dwTempOff && dwNN > 0)
			{
				dwNext = dwNN;
				break;
			}
		}
		uint32_t dwTempSz = dwNext - dwTempOff;

		// CHINFO（時刻別コピー）
		chiArr[i]              = chi[chiTempIdx];
		chiArr[i].dwDataOffset = dwTempOff;
		chiArr[i].dwDataSize   = dwTempSz;

		// 圧縮データ読み込み
		BUF.mBuf[i] = (uint8_t*)malloc(dwTempSz);
		if (!BUF.mBuf[i])
		{
			for (int j = 0; j < i; j++) free(BUF.mBuf[j]);
			free(chiArr);
			for (int j = 0; j < nActualCnt; j++) _mm_free(DT.mTemp[j]);
			_mm_free(DT.mTemp);
			DT.mTemp = nullptr;
			fclose(fp);
			return -1;
		}
		fseek(fp, (long)dwTempOff, SEEK_SET);
		fread(BUF.mBuf[i], dwTempSz, 1, fp);

		BUF.CH[i] = chiArr[i];	// 値コピー（HSS_GRD_CHINFO型）
	}
	BUF.nCnt = nActualCnt;
	fclose(fp);

	// =========================================================================
	// Phase3: OpenMP並列展開
	// =========================================================================
	int nErr = 0;
	#pragma omp parallel for schedule(static) reduction(+:nErr)
	for (int i = 0; i < nActualCnt; i++)
	{
		if (_DecompressTempGRD(BUF, i, DT) < 0)
			nErr++;
	}

	// =========================================================================
	// Phase4: 一時メモリ解放
	// =========================================================================
	for (int i = 0; i < nActualCnt; i++)
	{
		free(BUF.mBuf[i]);
		BUF.mBuf[i] = nullptr;
	}
	free(chiArr);

	if (nErr > 0)
	{
		printf("ReadTempGRD: %d decompress errors\n", nErr);
		return -1;
	}
	return nActualCnt;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	FreeDataRdTemp
// [機能]	DataRdTempのメモリを解放
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline void FreeDataRdTemp(DataRdTemp& DT)
{
	if (DT.mTemp)
	{
		for (int i = 0; i < DT.nNum; i++)
		{
			if (DT.mTemp[i])
			{
				_mm_free(DT.mTemp[i]);
				DT.mTemp[i] = nullptr;
			}
		}
		_mm_free(DT.mTemp);
		DT.mTemp = nullptr;
	}
	DT.nNum = 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	End of Code
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
