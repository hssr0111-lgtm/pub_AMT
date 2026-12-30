//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	装置		:	AMT(Advanced Mesh Temperature）解析システム
//	ファイル名	:	AnalCore.cpp
//	目的		:	設定読込・データ処理・解析共通関数
//	作成		:	2026/03/26	渡辺　裕朗
//=====================================================================================================================
//	修正		:	dummy
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#include <string>
#include <charconv>
#include <cstdlib>
#include <algorithm>
#include <cmath>
#include <ctime>
#include <immintrin.h> // AVX-512
#include <omp.h>       // omp_get_max_threads
#include <vector>
#include <gdal_priv.h>
#include <png.h>
#include "gdal_priv.h"
#include "ogrsf_frmts.h" // OGR vector output用
#include "cpl_conv.h"
#include "cpl_string.h"

#define FG_AMTCORE_OWN 1

#pragma warning(disable : 4996) // fopen warning停止
#pragma clang diagnostic ignored "-Wunused-value"

#define STB_TRUETYPE_IMPLEMENTATION
#include "HsCommon.h" // 共通クラス関連
#include "AMTCore.h"
#include "WriteGeoTIFF.h"
#include "WriteGRD.h"
#include "TMD.h"
#include "LogStDatNetCDF.h"
#include "HourlyStatNetCDF.h"
#include "palettes.h"		// 疑似カラーパレット定義（g_PseudoPAL + g_MergedPAL、VER.0.4.6.164 で palette1/2.h 統合）
//---------------------------------------------------------------------------------------------------------------------
//	目的:	等温線用カラーパレット（g_IsothermPAL）
//---------------------------------------------------------------------------------------------------------------------
uint8_t		g_IsothermPAL[768] ;

//---------------------------------------------------------------------------------------------------------------------
//	目的:	 グローバル変数
//---------------------------------------------------------------------------------------------------------------------
CHsTMD				g_TML;					// 処理速度計測
CHsLog 				g_LF;					// ログファイル出力
#define PRINTF 		g_LF.Print


//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CHsImageLegend::Init
// [機能]	CHsImageLegendの初期化
// [引数]	CFG	: 設定情報
//			mode : モード
// [戻値]	true: 成功、false: 失敗
// [備考]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
bool CHsImageLegend::Init(const ConfigCore& CFG, int mode)
{
	// 条件チェック=================================================================================
	if (nImgFontHeight < 1)
	{
		return true;
	}

	// 初期化処理===================================================================================
	mode = HsClip(mode, 1, 5);
	CHsTextRenderer	TR1, TR2, TR3;
	if (!TR1.Init(szFontPath, nImgFontHeight) ||
		!TR2.Init(szFontPath, nImgFontHeight) ||
		!TR3.Init(szFontPath, nImgFontHeight)
	)
	{
		return false;
	}

	int			nHorzGap	= get_text_width(&(TR1.font), "+", TR1.scale);
	int			nVertGap	= TR1.nImgFontHeight / 8;
	CHsString	strMin, strMid, strMax;
	// 等温線画像===================================================================================
	if ( mode < 3 )
	{
		strMin.Format("%+3d", CFG.png.nCfgPNG_TempMin);
		strMax.Format("%+3d C", CFG.png.nCfgPNG_TempMax);
		strMid.Format("%+3d", CFG.png.nCfgPNG_TempMin + (CFG.png.nCfgPNG_TempMax - CFG.png.nCfgPNG_TempMin) / 2);
	}
	// 確率画像=====================================================================================
	else if ( mode == 3 )
	{
		strMin	= "0";
		strMid	= "50";
		strMax	= "100%";
	}
	// 等高線画像===================================================================================
	else
	{
		// 気温閾値なし（凡例不要。旧判定 <0 は負になり得ず機能していなかった。レビュー7-9）---------
		if (CFG.threshold.nCntThresholds < 1)
		{
			nImgFontHeight	= 0;
			return true;
		}
		int nMaxTxtWidth	= 0;
		for (int i = 0; i < CFG.threshold.nCntThresholds; i++)
		{
			strMin.Format("%+3d C", CFG.threshold.nvThresholds[i]);
			int	nTxtWidth	= get_text_width(&(TR1.font), strMin, TR1.scale);
			if (nMaxTxtWidth < nTxtWidth)
			{
				nMaxTxtWidth = nTxtWidth;
			}
		}
		nWidth		= (nMaxTxtWidth + nHorzGap) * 4 + nHorzGap;
		nHeight		= (TR1.nImgFontHeight + nVertGap) * ((CFG.threshold.nCntThresholds + 3) / 4) + nVertGap;
		pImg		= (uint8_t*)malloc(nWidth * sizeof(uint8_t) * nHeight);
		if (!pImg)
		{
			return false;
		}
		memset(pImg, 253, nWidth * sizeof(uint8_t) * nHeight);
		// 閾値色のパレットインデックス基点を出力先パレットに合わせる（grid分岐はmode4/5のみ到達）。
		// mode4=単独ContourPNG（g_IsothermPALの閾値色=0～15）→0、mode5=マージPNG（g_MergedPALの閾値色=237～252）→237。
		const int	nOffIdx	= (mode == 5 ? 237 : 0);
		for (int nTh = 0; nTh < CFG.threshold.nCntThresholds; nTh++)
		{
			strMin.Format("%+3d C", CFG.threshold.nvThresholds[nTh]);
			TR1.strText	= strMin.ToStdString();
			TR1.nImgFontPosX	= nHorzGap + (nTh % 4) * (nMaxTxtWidth + nHorzGap);
			TR1.nImgFontPosY	= (TR1.nImgFontHeight + nVertGap) * (nTh / 4);
			for (int y = 0; y < nHeight; y++)
			{
				uint8_t*	pImgL	= pImg + y * nWidth * sizeof(uint8_t);
				TR1.renderTextRow(pImgL, y, nWidth, nOffIdx + nTh);
			}
		}
	}
	// 等温線／確率画像=============================================================================
	if ( mode < 4 )
	{
		int		nMinW			= get_text_width(&(TR1.font), strMin, TR1.scale);
		int		nMidW			= get_text_width(&(TR2.font), strMid, TR2.scale);
		int		nMaxW			= get_text_width(&(TR3.font), strMax, TR3.scale);
		int		nS				= ( mode == 1 ? 250 : 236 );
		nHeight					= nHeightBar + nVertGap * 3 + TR1.nImgFontHeight;
		int		nTopStrPos		= nHeightBar + nVertGap * 2;
		int		nTopBarPos		= nVertGap;
		int		nLeftBarPos		= nHorzGap + nMinW / 2;
		int		nBarWidth		= nS * nWidthBarBIN;
		nWidth					= nBarWidth + nMinW / 2 + nMaxW /2 + nHorzGap * 2;
		pImg					= (uint8_t*)malloc(nWidth * sizeof(uint8_t) * nHeight);
		if (!pImg)
		{
			return false;
		}
		memset(pImg, 255, nWidth * sizeof(uint8_t) * nHeight);
		TR1.strText	= strMin;
		TR2.strText	= strMid;
		TR3.strText	= strMax;
		TR1.nImgFontPosY	= TR2.nImgFontPosY	= TR3.nImgFontPosY	= nTopStrPos;
		TR1.nImgFontPosX	= nHorzGap;
		TR2.nImgFontPosX	= nLeftBarPos + nBarWidth / 2 - nMidW / 2;
		TR3.nImgFontPosX	= nWidth - nHorzGap - nMaxW;

		for (int y = nTopStrPos-4; y < nHeight; y++)
		{
			uint8_t*	pImgL	= pImg + y * nWidth * sizeof(uint8_t);
			TR1.renderTextRow(pImgL, y, nWidth, 254);
			TR2.renderTextRow(pImgL, y, nWidth, 254);
			TR3.renderTextRow(pImgL, y, nWidth, 254);
		}
		for (int y = nTopBarPos; y < nTopBarPos + nHeightBar; y++)
		{
			uint8_t* pImgL	= pImg + y * nWidth * sizeof(uint8_t);
			for (int c = 0; c < nS; c++)
			{
				for (int i = 0; i < nWidthBarBIN; i++)
				{
					pImgL[nLeftBarPos + c * nWidthBarBIN + i]	= c;
				}
			}
		}
	}
	return true;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CHsTextRenderer::get_text_width
// [機能]	テキスト描画範囲幅を計算
// [引数]	font	: フォント情報
//			text	: 評価文字列
//			scale	: フォント単位⇒ピクセル変換係数
// [戻値]	ピクセル単位の幅
// [備考]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int CHsImageLegend::get_text_width(const stbtt_fontinfo* font, const char* text, float scale)
{
    int x_advance = 0;
    for (int i = 0; text[i] != '\0'; ++i)
	{
        int advance, lsb;
        // 文字の送り幅(advance)と左側サイドベアリング(lsb)を取得
        stbtt_GetCodepointHMetrics(font, text[i], &advance, &lsb);
        x_advance += advance;

        // 次の文字とのカーニング（字詰め）を加算
        if (text[i+1] != '\0')
		{
            x_advance += stbtt_GetCodepointKernAdvance(font, text[i], text[i+1]);
        }
    }
    // フォント単位からピクセル単位へ変換
    return (int)(x_advance * scale);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	NanInitFloatAVX512
// [機能]	AVX-512版 NaN初期化（memsetより速い）。float面のNaN初期化は本関数を正本とする
// [引数]	p	: 初期化対象、DataAnal.pAnalTempなど
//			n	: 確保サイズ、DataDEM.total_allocated_pixなど
// [戻値]	なし
// [備考]	なし
// [作成]	2026/03/20	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void NanInitFloatAVX512(float *p, size_t n)
{
	// AVX-512版 NaN初期化（memsetより速い）
	__m512 vNaN = _mm512_set1_ps(NAN);
	size_t i = 0;
	for (; i + 16 <= n; i += 16)
	{
		_mm512_store_ps(p + i, vNaN);
	}
	for (; i < n; i++)
	{
		p[i] = NAN;
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的	:	設定読込系は AnalConfig.cpp に分離（P2-5）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	FreeDEM
// [機能]	DEMデータ開放
// [引数]	DEM		: 解放する対象
// [戻値]	なし
// [備考]	主DEMと地形補正用DEMの両方を解放する
// [作成]	2026/03/15	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void FreeDEM(DataDEM& DEM)
{
	// 確保メモリ開放===============================================================================
	if (DEM.pElevation)			{	_mm_free(DEM.pElevation);			}
	if (DEM.pSeaMask)			{	_mm_free(DEM.pSeaMask);				}
	if (DEM.pCoastDist)			{	_mm_free(DEM.pCoastDist);			}
	if (DEM.pTerrainElevation)	{	_mm_free(DEM.pTerrainElevation);	}
	if (DEM.pTerrainMask)		{	_mm_free(DEM.pTerrainMask);			}

	// 構造体クリア=================================================================================
	memset(&DEM, 0, sizeof(DataDEM));
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	FreeTerrainDEM
// [機能]	地形補正用DEMデータ開放
// [引数]	DEM		: 解放する対象
// [戻値]	なし
// [備考]	解析DEM本体は解放しない
// [作成]	2026/05/05
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void FreeTerrainDEM(DataDEM& DEM)
{
	if (DEM.pTerrainElevation)	{	_mm_free(DEM.pTerrainElevation);	}
	if (DEM.pTerrainMask)		{	_mm_free(DEM.pTerrainMask);		}
	DEM.szTerrainFileName[0]			= '\0';
	DEM.terrain_dLonOrigin			= 0.0;
	DEM.terrain_dResX				= 0.0;
	DEM.terrain_dLatOrigin			= 0.0;
	DEM.terrain_dResY				= 0.0;
	DEM.terrain_nWidth				= 0;
	DEM.terrain_nHeight				= 0;
	DEM.terrain_nAlignedWidth		= 0;
	DEM.terrain_total_allocated_pix	= 0;
	DEM.pTerrainElevation			= NULL;
	DEM.pTerrainMask				= NULL;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitDEM
// [機能]	主DEMデータ読み込み
// [引数]	DEM		: 格納先情報
//			pPath	: 読込元のGeoTIFFのフルパス
// [戻値]	0 : 成功、-1 : 失敗
// [備考]	地形補正用DEMは InitTerrainDEM で別途読み込む
// [作成]	2026/03/15	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int InitDEM(DataDEM& DEM, const char *pPath)
{
	memset(&DEM, 0, sizeof(DataDEM));
	DEM.dLonOrigin	= 0.0f; 		// 左上（起点）経度
	DEM.dResX		= 0.0f;			// 1ピクセルあたりの経度幅
	DEM.dLatOrigin	= 0.0f;			// 左上（起点）緯度
	DEM.dResY		= 0.0f;			// 1ピクセルあたりの緯度幅（通常は負の値）
	DEM.nWidth		= 0;			// マトリクス横サイズ
	DEM.nHeight		= 0;			// マトリクス縦サイズ
	DEM.pElevation	= NULL; 		// DEM高度
	DEM.pSeaMask	= NULL;  		// 1:陸地, 0:海

	GDALDataset *poDS = (GDALDataset *)GDALOpen((char *)pPath, GA_ReadOnly);
	if (!poDS)
	{
		PRINTF("Failed to open DEM\n");
		return -1;
	}
	snprintf(DEM.szFileName, sizeof(DEM.szFileName), "%s", pPath);
	double	adfGeoTransform[6];
	poDS->GetGeoTransform(adfGeoTransform);
	DEM.dLonOrigin	= adfGeoTransform[0];  			// 左上（起点）経度
	DEM.dResX		= adfGeoTransform[1];			// 1ピクセルあたりの経度幅
	DEM.dLatOrigin	= adfGeoTransform[3];			// 左上（起点）緯度
	DEM.dResY		= adfGeoTransform[5];			// 1ピクセルあたりの緯度幅（通常は負の値）
	DEM.nWidth		= poDS->GetRasterXSize();		// マトリクス横サイズ
	DEM.nHeight		= poDS->GetRasterYSize();		// マトリクス縦サイズ

	PRINTF("dLonOrigin:%f\n", 	DEM.dLonOrigin);
	PRINTF("dResX:%f\n", 		DEM.dResX);
	PRINTF("dLatOrigin:%f\n",	DEM.dLatOrigin);
	PRINTF("dResY:%f\n",		DEM.dResY);
	PRINTF("nWidth:%d\n",		DEM.nWidth);
	PRINTF("nHeight:%d\n",		DEM.nHeight);

	// メモリ確保===================================================================================
	// 1. float(4byte)が16個で64byte。幅を16の倍数に切り上げる。
	DEM.nAlignedWidth = (DEM.nWidth + 15) & ~15;
	DEM.total_allocated_pix = (size_t)DEM.nAlignedWidth * DEM.nHeight;
	// 2. 64バイト境界で確保
	DEM.pElevation 	= (float *)_mm_malloc(DEM.total_allocated_pix * sizeof(float), 64);	 	// DEM高度
	DEM.pSeaMask	= (uint8_t *)_mm_malloc(DEM.total_allocated_pix * sizeof(uint8_t), 64);	// 1:陸地, 0:海
	DEM.pCoastDist	= (float *)_mm_malloc(DEM.total_allocated_pix * sizeof(float), 64);		// 海岸距離
	if (!DEM.pElevation || !DEM.pSeaMask || !DEM.pCoastDist)
	{
		GDALClose(poDS);
		PRINTF("Memory allocation failed!\n");
		FreeDEM(DEM);
		return -1;
	}
	memset(DEM.pCoastDist, 0, DEM.total_allocated_pix * sizeof(float));

	// 読込前初期化=================================================================================
	for (size_t i = 0; i < DEM.total_allocated_pix; i++)
	{
		DEM.pElevation[i] = -9998.0f;
	}

	// 読込=========================================================================================
	GDALRasterBand *poBand = poDS->GetRasterBand(1);
	PRINTF("Band Type: %s\n", GDALGetDataTypeName(poBand->GetRasterDataType()));
	// 3. RasterIO で読み込む
	// バンドマップの準備（1番目のバンドを読み込む指定）
	int		nBandMap[1]	= {1};
	// スペーシングの設定
	GSpacing nPixelSpace = sizeof(float);
	GSpacing nLineSpace = (GSpacing)sizeof(float) * DEM.nAlignedWidth;
	GSpacing nBandSpace = 0; // 1バンドのみなので0
	CPLErr err = poBand->RasterIO(
		GF_Read,		// 1: eRWFlag
		0, 0,			// 2, 3: nXOff, nYOff
		DEM.nWidth,		// 4: nXSize
		DEM.nHeight,	// 5: nYSize
		DEM.pElevation, // 6: pData
		DEM.nWidth,		// 7: nBufXSize
		DEM.nHeight,	// 8:nBufYSize
		GDT_Float32,	// 9: eBufType
		nPixelSpace,	// 10: nPixelSpace
		nLineSpace,		// 11: nLineSpace
		NULL			// 12: psExtraArg
	);
	GDALClose(poDS);
	if (err != CE_None)
	{
		PRINTF("RasterIO failed!\n");
		FreeDEM(DEM);
		return -1;
	}

	// マスク作成===================================================================================
	// ロードと同時にマスクを作成（AVX-512で一括判定も可能ですが、初期化なので丁寧に行います）
	float	fMax	= -9998.0f;
	for (size_t i = 0; i < DEM.total_allocated_pix; i++)
	{
		if (DEM.pElevation[i] <= -9998.0f) // NoData判定
		{
			DEM.pSeaMask[i]		= 0;		// 海
			DEM.pElevation[i]	= 0.0f;		// 計算でエラーを吐かないよう0埋め（またはそのまま）
		}
		else
		{
			DEM.pSeaMask[i] = 1; // 陸
			if (fMax < DEM.pElevation[i])
			{
				fMax = DEM.pElevation[i];
			}
		}
	}
	PRINTF("Max Elevation=%f\n", fMax);
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitTerrainDEM
// [機能]	地形補正用DEMデータ読み込み
// [引数]	DEM		: 格納先情報
//			CFG		: 共通設定（TERRAIN_CORR/TERRAIN_DEM_PATH参照、失敗時にTERRAIN_CORRを無効化）
// [戻値]	0 : 成功または無効、-1 : 失敗（ただしTERRAIN_CORRは0へ落とす）
// [備考]	解析DEMとは解像度・範囲が異なってよい。読込失敗時は解析継続のためCFG.terrain.nTerrainCorrを0へ変更する
// [作成]	2026/05/05
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int InitTerrainDEM(DataDEM& DEM, ConfigCore& CFG)
{
	FreeTerrainDEM(DEM);
	if (CFG.terrain.nTerrainCorr <= 0)
	{
		return 0;
	}

	GDALDataset *poDS = (GDALDataset *)GDALOpen((char *)CFG.path.szTerrainDemPath, GA_ReadOnly);
	if (!poDS)
	{
		PRINTF("WARNING: 地形補正用DEMを開けないため TERRAIN_CORR=0 として扱います: %s\n", CFG.path.szTerrainDemPath);
		CFG.terrain.nTerrainCorr = 0;
		return -1;
	}
	snprintf(DEM.szTerrainFileName, sizeof(DEM.szTerrainFileName), "%s", CFG.path.szTerrainDemPath);
	double	adfGeoTransform[6];
	poDS->GetGeoTransform(adfGeoTransform);
	DEM.terrain_dLonOrigin		= adfGeoTransform[0];
	DEM.terrain_dResX			= adfGeoTransform[1];
	DEM.terrain_dLatOrigin		= adfGeoTransform[3];
	DEM.terrain_dResY			= adfGeoTransform[5];
	DEM.terrain_nWidth			= poDS->GetRasterXSize();
	DEM.terrain_nHeight			= poDS->GetRasterYSize();
	DEM.terrain_nAlignedWidth	= (DEM.terrain_nWidth + 15) & ~15;
	DEM.terrain_total_allocated_pix = (size_t)DEM.terrain_nAlignedWidth * DEM.terrain_nHeight;

	PRINTF("TerrainDEM:%s\n",	DEM.szTerrainFileName);
	PRINTF("terrain_dLonOrigin:%f\n",	DEM.terrain_dLonOrigin);
	PRINTF("terrain_dResX:%f\n",		DEM.terrain_dResX);
	PRINTF("terrain_dLatOrigin:%f\n",	DEM.terrain_dLatOrigin);
	PRINTF("terrain_dResY:%f\n",		DEM.terrain_dResY);
	PRINTF("terrain_nWidth:%d\n",		DEM.terrain_nWidth);
	PRINTF("terrain_nHeight:%d\n",		DEM.terrain_nHeight);

	DEM.pTerrainElevation	= (float *)_mm_malloc(DEM.terrain_total_allocated_pix * sizeof(float), 64);
	DEM.pTerrainMask		= (uint8_t *)_mm_malloc(DEM.terrain_total_allocated_pix * sizeof(uint8_t), 64);
	if (!DEM.pTerrainElevation || !DEM.pTerrainMask)
	{
		GDALClose(poDS);
		FreeTerrainDEM(DEM);
		PRINTF("WARNING: 地形補正用DEMメモリ確保に失敗したため TERRAIN_CORR=0 として扱います\n");
		CFG.terrain.nTerrainCorr = 0;
		return -1;
	}
	for (size_t i = 0; i < DEM.terrain_total_allocated_pix; i++)
	{
		DEM.pTerrainElevation[i]	= -9998.0f;
		DEM.pTerrainMask[i]		= 0;
	}

	GDALRasterBand *poBand = poDS->GetRasterBand(1);
	PRINTF("Terrain Band Type: %s\n", GDALGetDataTypeName(poBand->GetRasterDataType()));
	GSpacing nPixelSpace	= sizeof(float);
	GSpacing nLineSpace		= (GSpacing)sizeof(float) * DEM.terrain_nAlignedWidth;
	CPLErr err = poBand->RasterIO(
		GF_Read,
		0, 0,
		DEM.terrain_nWidth,
		DEM.terrain_nHeight,
		DEM.pTerrainElevation,
		DEM.terrain_nWidth,
		DEM.terrain_nHeight,
		GDT_Float32,
		nPixelSpace,
		nLineSpace,
		NULL
	);
	GDALClose(poDS);
	if (err != CE_None)
	{
		FreeTerrainDEM(DEM);
		PRINTF("WARNING: 地形補正用DEM RasterIO失敗のため TERRAIN_CORR=0 として扱います\n");
		CFG.terrain.nTerrainCorr = 0;
		return -1;
	}

	float	fMax	= -9998.0f;
	int		nValid	= 0;
	for (size_t i = 0; i < DEM.terrain_total_allocated_pix; i++)
	{
		if (DEM.pTerrainElevation[i] <= -9998.0f)
		{
			DEM.pTerrainMask[i]		= 0;
			DEM.pTerrainElevation[i]	= 0.0f;
		}
		else
		{
			DEM.pTerrainMask[i] = 1;
			nValid++;
			if (fMax < DEM.pTerrainElevation[i])
			{
				fMax = DEM.pTerrainElevation[i];
			}
		}
	}
	PRINTF("Terrain Max Elevation=%f Valid=%d\n", fMax, nValid);
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CalcTerrainFeatureAtLonLat
// [機能]	地形補正特徴量 r2000m_ridge_height_p10 相当を算出
// [引数]	DEM	: 地形補正用DEMを含むDataDEM
//			lon	: 経度
//			lat	: 緯度
// [戻値]	center_alt - p10_alt。取得不可時は NaN
// [備考]	全セル精密集計は重いため、TERRAIN_FEATURE_SAMPLE_STEP間隔でサンプリングする
// [作成]	2026/05/05
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
float CalcTerrainFeatureAtLonLat(const DataDEM& DEM, double lon, double lat)
{
	if (!DEM.pTerrainElevation)		{	return NAN;		}
	if (!DEM.pTerrainMask)			{	return NAN;		}
	if (DEM.terrain_nWidth <= 0)	{	return NAN;		}
	if (DEM.terrain_nHeight <= 0)	{	return NAN;		}

	int cx = (int)((lon - DEM.terrain_dLonOrigin) / DEM.terrain_dResX);
	int cy = (int)((lat - DEM.terrain_dLatOrigin) / DEM.terrain_dResY);
	if (cx < 0)						{	return NAN;		}
	if (cx >= DEM.terrain_nWidth)	{	return NAN;		}
	if (cy < 0)						{	return NAN;		}
	if (cy >= DEM.terrain_nHeight)	{	return NAN;		}

	const size_t cidx = (size_t)cy * DEM.terrain_nAlignedWidth + cx;
	if (!DEM.pTerrainMask[cidx])	{	return NAN;		}

	const float	centerAlt	= DEM.pTerrainElevation[cidx];
	const float	kLatToM		= 111000.0f;
	const float	kLonToM		= kLatToM * cosf((float)lat * 3.14159265f / 180.0f);
	const float	dxM			= fabsf((float)DEM.terrain_dResX) * kLonToM;
	const float	dyM			= fabsf((float)DEM.terrain_dResY) * kLatToM;
	if (dxM <= 0.0f)				{	return NAN;		}
	if (dyM <= 0.0f)				{	return NAN;		}

	const int	rx			= (int)ceilf(TERRAIN_FEATURE_RADIUS_M / dxM);
	const int	ry			= (int)ceilf(TERRAIN_FEATURE_RADIUS_M / dyM);
	const int	baseStep	= TERRAIN_FEATURE_SAMPLE_STEP > 0 ? TERRAIN_FEATURE_SAMPLE_STEP : 1;
	const int	estCells	= (2 * rx + 1) * (2 * ry + 1);
	const int	step		= std::max(baseStep, (int)ceilf(sqrtf((float)estCells / 3500.0f)));
	float		vals[4096];
	int			nVals		= 0;
	const float	r2			= TERRAIN_FEATURE_RADIUS_M * TERRAIN_FEATURE_RADIUS_M;
	for (int yy = cy - ry; yy <= cy + ry; yy += step)
	{
		if (yy < 0 || yy >= DEM.terrain_nHeight)
		{
			continue;
		}
		const float dy = (float)(yy - cy) * dyM;
		const size_t row = (size_t)yy * DEM.terrain_nAlignedWidth;
		for (int xx = cx - rx; xx <= cx + rx; xx += step)
		{
			if (xx < 0 || xx >= DEM.terrain_nWidth)
			{
				continue;
			}
			const float dx = (float)(xx - cx) * dxM;
			if (dx * dx + dy * dy > r2)
			{
				continue;
			}
			const size_t idx = row + xx;
			if (!DEM.pTerrainMask[idx])
			{
				continue;
			}
			if (nVals < (int)(sizeof(vals) / sizeof(vals[0])))
			{
				vals[nVals++] = DEM.pTerrainElevation[idx];
			}
		}
	}
	if (nVals < 1)
	{
		return NAN;
	}
	int p10 = (int)floorf((float)(nVals - 1) * 0.10f);
	std::nth_element(vals, vals + p10, vals + nVals);
	return centerAlt - vals[p10];
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CalcCoastDist
// [機能]	各ピクセルの海岸線からの距離[m]を計算
//			Meijster法による正確な2Dユークリッド距離変換
// [引数]	DEM : DEMデータ
// [戻値]	なし
// [備考]	海ピクセルは 0.0f、陸ピクセルは最近接海岸までの距離[m]
// [作成]	2026/03/19	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void CalcCoastDist(DataDEM& DEM)
{
	const int	nAW		= DEM.nAlignedWidth;
	const int	nH		= DEM.nHeight;
	const int	nW		= DEM.nWidth;
	const float	kLatToM	= 111000.0f;
	// グリッド中心緯度でcos補正
	const float	lat_c	= (float)(DEM.dLatOrigin + DEM.dResY * (nH * 0.5));
	const float	kLonToM	= kLatToM * cosf(lat_c * 3.14159265f / 180.0f);
	const float	dxM		= (float)DEM.dResX * kLonToM;
	const float	dyM		= (float)(-DEM.dResY) * kLatToM;
	const float	INF		= 1e30f;

	float* 		pDsq	= (float *)_mm_malloc((size_t)nAW * nH * sizeof(float), 64);
	if (!pDsq)
	{
		PRINTF("CalcCoastDist: memory alloc failed\n");
		return;
	}

	// STEP1: 海ピクセル=0、陸ピクセル=INFで初期化==================================================
	for (int y = 0; y < nH; y++)
	{
		for (int x = 0; x < nW; x++)
		{
			size_t idx = (size_t)y * nAW + x;
			pDsq[idx] = (DEM.pSeaMask[idx] == 0) ? 0.0f : INF;
		}
		for (int x = nW; x < nAW; x++)
		{
			pDsq[(size_t)y * nAW + x] = INF;
		}
	}

// STEP2: x方向パス（正確な1D距離²）================================================================
	#pragma omp parallel for schedule(static)
	for (int y = 0; y < nH; y++)
	{
		float*	row		= pDsq + (size_t)y * nAW;
		// 左→右
		float	prev	= INF;
		for (int x = 0; x < nW; x++)
		{
			if (row[x] == 0.0f)
			{
				prev = 0.0f;
			}
			else if (prev < INF)
			{
				prev += dxM;
				row[x] = prev * prev;
			}
		}
		// 右→左
		prev			= INF;
		for (int x = nW - 1; x >= 0; x--)
		{
			if (row[x] == 0.0f)
			{
				prev = 0.0f;
			}
			else
			{
				if (prev < INF)
				{
					prev += dxM;
				}
				float dsq = (prev < INF) ? prev * prev : INF;
				if (dsq < row[x])
				{
					row[x] = dsq;
				}
			}
		}
	}

// STEP3: Meijster法による正確なy方向ユークリッド距離変換===========================================
	#pragma omp parallel for schedule(static)
	for (int x = 0; x < nW; x++)
	{
		std::vector<int>	v(nH);
		std::vector<double>	z(nH + 1);
		std::vector<double>	col(nH);		// 列の元値（PASS2で pDsq を上書きするため退避必須）
		const double		dy2	= (double)dyM * (double)dyM;
		for (int y = 0; y < nH; y++)
		{
			const float g	= pDsq[(size_t)y * nAW + x];
			col[y]			= (g >= INF * 0.5f) ? (double)INF : (double)g;
		}

		// PASS1: 放物線エンベロープ構築
		int		q	= 0;
		v[0]		= 0;
		z[0]		= -1e30;
		z[1]		= 1e30;

		for (int y = 1; y < nH; y++)
		{
			while (true)
			{
				const int		vq	= v[q];
				const double	num	= (col[y] - col[vq]) + dy2 * ((double)y * y - (double)vq * vq);
				const double	den	= 2.0 * dy2 * (double)(y - vq);
				const double	s	= (den > 0.0) ? num / den : 1e30;

				if (s > z[q])
				{
					q++;
					v[q]		= y;
					z[q]		= s;
					z[q + 1]	= 1e30;
					break;
				}
				if (q == 0)
				{
					v[0]		= y;
					z[0]		= -1e30;
					z[1]		= 1e30;
					break;
				}
				q--;
			}
		}

		// PASS2: 各ピクセルの最小距離²を確定-------------------------------------------------------
		q = 0;
		for (int y = 0; y < nH; y++)
		{
			while (q < nH - 1 && z[q + 1] < (double)y)
			{
				q++;
			}
			const int		vq			= v[q];
			const double	dy			= (double)(y - vq);
			pDsq[(size_t)y * nAW + x]	= (col[vq] < (double)INF) ? (float)(col[vq] + dy * dy * dy2) : INF;
		}
	}

	// STEP4: sqrt で距離[m]に変換して pCoastDist に格納============================================
	#pragma omp parallel for schedule(static)
	for (int y = 0; y < nH; y++)
	{
		for (int x = 0; x < nW; x++)
		{
			size_t idx = (size_t)y * nAW + x;
			DEM.pCoastDist[idx] = (pDsq[idx] >= INF * 0.5f)
									  ? 9999000.0f
									  : sqrtf(pDsq[idx]);
		}
	}

	// 事後処理=====================================================================================
	_mm_free(pDsq);
	PRINTF("CalcCoastDist: done\n");
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	FreeAMeDAS
// [機能]	AMeDAS情報の開放
// [引数]	AMD 	: 解放する対象
// [戻値]	なし
// [備考]	解放後はDataAMeDAS構造体全体をゼロクリアする。ゼロ状態での再呼出しも安全
// [作成]	2026/03/15	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void FreeAMeDAS(DataAMeDAS& AMD)
{
	// 確保メモリ開放===============================================================================
	if (AMD.numbers)			{	_mm_free(AMD.numbers);			}
	if (AMD.lats)				{	_mm_free(AMD.lats);				}
	if (AMD.lons)				{	_mm_free(AMD.lons);				}
	if (AMD.alts)				{	_mm_free(AMD.alts);				}
	if (AMD.pixX)				{	_mm_free(AMD.pixX);				}
	if (AMD.pixY)				{	_mm_free(AMD.pixY);				}
	if (AMD.DT)					{	free(AMD.DT);					}
	if (AMD.pfTempsPool)		{	_mm_free(AMD.pfTempsPool);		}	// fTemps = pfTempsArr[0] なので個別free不要
	else if (AMD.fTemps)		{	_mm_free(AMD.fTemps);			}	// pfTempsPool未使用の旧データ互換
	if (AMD.pTerrainFeature)	{	_mm_free(AMD.pTerrainFeature);	}
	if (AMD.szKNames)			{	free(AMD.szKNames);				}

	// 構造体クリア=================================================================================
	memset(&AMD, 0, sizeof(DataAMeDAS));
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	FailLoadAMeDAS
// [機能]	LoadAMeDAS失敗時の入力ファイルとAMeDAS情報を一括解放する
// [引数]	fp	: 読込中ファイル。非NULL時は閉じてNULLを設定する
//			AMD	: 解放するAMeDAS情報
// [戻値]	-1:失敗
// [備考]	原因ログは呼出元で先に出力する。成功経路のファイルcloseには使用しない
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int FailLoadAMeDAS(FILE*& fp, DataAMeDAS& AMD)
{
	if (fp)
	{
		fclose(fp);
		fp = NULL;
	}
	FreeAMeDAS(AMD);
	return -1;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	LoadAMeDAS
// [機能]	AMeDAS情報を年、月を指定して読み込む
// [引数]	path	: 格納先ルートパス
//			year	: 年
//			month	: 月
//			DEM		: DEM情報
//			AMD		: 読込先情報
//			CFG		: 共通設定（並列スロット数/地形補正/ログ出力フラグ参照）
// [戻値]	0 : 成功、-1 : 失敗
// [備考]	なし
// [作成]	2026/03/15	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int LoadAMeDAS(const char* path, int year, int month, const DataDEM& DEM, DataAMeDAS& AMD, const ConfigCore& CFG)
{
	char szPathIDX[2048];
	char szPathDT[2048];
	FILE* fp = NULL;

	if (CFG.log.nOutLog_Time)
	{
		PRINTF("\nStart Load AMeDAS : %s\t%d/%02d\n", path, year, month);
	}
	sprintf(szPathIDX, AMeDAS_PATH_FMT_IDX, path, year, year, month);
	sprintf(szPathDT, AMeDAS_PATH_FMT_DATA, path, year, year, month);
	memset(&AMD, 0, sizeof(DataAMeDAS));

	//	観測点読込情報==============================================================================
	PRINTF("Load : %s\n", szPathIDX);
	fp = fopen(szPathIDX, "rb");
	if (!fp)
	{
		PRINTF("Open Failed AMeDAS Station\n");
		return FailLoadAMeDAS(fp, AMD);
	}
	// 観測点数-------------------------------------------------------------------------------------
	fseek(fp, 0, SEEK_END);
	long sizeST = ftell(fp);
	fseek(fp, 0, SEEK_SET);
	int numST = sizeST / sizeof(AMeDAS_STDT);
	PRINTF("AMeDAS Station Count : %d @%04d/%02d \n", numST, year, month);
	if (numST < 1)
	{
		return FailLoadAMeDAS(fp, AMD);
	}

	// メモリ確報===================================================================================
	AMD.count			= numST;
	AMD.year			= year;
	AMD.month			= month;
	AMD.Days			= DaysOfMonth(year, month);
	snprintf(AMD.szPath, sizeof(AMD.szPath), "%s", path);	// pathをフォーマット文字列として渡さない（%混入パスのUB防止、P1-3）
	// 16の倍数に切り上げて確保（末尾の保護）
	int		alignedNum	= (numST + 15) & ~15;
	AMD.alignedNum		= alignedNum;
	size_t 	szF			= alignedNum * sizeof(float);
	size_t 	szI			= alignedNum * sizeof(int32_t);

	AMD.numbers			= (int32_t *)_mm_malloc(szI, 64);
	AMD.lats			= (float *)_mm_malloc(szF, 64);
	AMD.lons			= (float *)_mm_malloc(szF, 64);
	AMD.alts			= (float *)_mm_malloc(szF, 64);
	AMD.pixX			= (int32_t *)_mm_malloc(szI, 64);
	AMD.pixY			= (int32_t *)_mm_malloc(szI, 64);
	AMD.pTerrainFeature = (float *)_mm_malloc(szF, 64);
	AMD.szKNames		= (char(*)[16])malloc((size_t)numST * 16);
	AMD.DT				= (AMeDAS_DAY *)malloc(sizeof(AMeDAS_DAY) * numST * AMD.Days);
	// 複数時刻並列用気温バッファ確保（nParallelSlices スロット分）
	const int nTSlots	= (CFG.exec.nParallelSlices > 1) ? CFG.exec.nParallelSlices : 1;
	AMD.pfTempsPool		= (float *)_mm_malloc(szF * nTSlots, 64);
	if (AMD.pfTempsPool)
	{
		for (int s = 0; s < nTSlots && s < SHTEMP_SLOTS_MAX; s++)
		{
			AMD.pfTempsArr[s] = AMD.pfTempsPool + (size_t)s * alignedNum;
		}
	}
	AMD.fTemps = AMD.pfTempsPool ? AMD.pfTempsArr[0] : nullptr;
	if (!AMD.numbers || !AMD.lats || !AMD.lons || !AMD.alts ||
		!AMD.pixX || !AMD.pixY || !AMD.pTerrainFeature || !AMD.szKNames ||
		!AMD.DT || !AMD.pfTempsPool
	)
	{
		PRINTF("Memory Allocate Failed\n");
		return FailLoadAMeDAS(fp, AMD);
	}

	// 初期化=======================================================================================
	// 0埋めしてゴミデータによる誤作動を防ぐ--------------------------------------------------------
	memset(AMD.lats, 0, szF);
	memset(AMD.lons, 0, szF);
	for (int i = 0; i < alignedNum; i++)
	{
		AMD.pTerrainFeature[i] = NAN;
	}

	// 観測所データ読み込み=========================================================================
	for (int i = 0; i < numST; i++)
	{
		AMeDAS_STDT ST;
		if (fread(&ST, sizeof(AMeDAS_STDT), 1, fp) != 1)
		{
			// 途切れたIDXファイル。前レコード値の再利用を防ぎエラー返却（レビュー7-8）
			PRINTF("LoadAMeDAS: 観測所マスタの読込が %d/%d 件で途切れました（%s）\n", i, numST, szPathIDX);
			return FailLoadAMeDAS(fp, AMD);
		}

		// 座標計算
		AMD.numbers[i]	= parse_fixed_int(ST.Number, 5);
		float	lat		= (float)parse_fixed_int(ST.Latitude1, 2) +
							(float)parse_fixed_int(ST.Latitude2, 3) / 600.0f;
		float	lon		= (float)parse_fixed_int(ST.Longitude1, 3) +
							(float)parse_fixed_int(ST.Longitude2, 3) / 600.0f;
		AMD.lats[i]		= lat;
		AMD.lons[i]		= lon;
		AMD.alts[i]		= (float)parse_fixed_int(ST.Altitude, 4);
		// マトリクス座標変換
		AMD.pixX[i]		= (int)((lon - DEM.dLonOrigin) / DEM.dResX);
		AMD.pixY[i]		= (int)((lat - DEM.dLatOrigin) / DEM.dResY);
		if (CFG.terrain.nTerrainCorr > 0)
		{
			AMD.pTerrainFeature[i] = CalcTerrainFeatureAtLonLat(DEM, lon, lat);
		}
		// 観測点漢字名（Name1 14byte、Shift-JIS）を szKNames[i] にコピー
		memset(AMD.szKNames[i], 0, 16);
		parse_fixed_char(ST.Name1, 14, AMD.szKNames[i]);
		if (CFG.log.nOutLog_Debug > 1)
		{
			PRINTF("ST:%d\t",			i);
			PRINTF("Latitude:%f\t",		AMD.lats[i]);
			PRINTF("Longitude:%f\t",	AMD.lons[i]);
			PRINTF("Alt:%f\t",			AMD.alts[i]);
			PRINTF("pixX:%d\t", 		AMD.pixX[i]);
			PRINTF("pixY:%d\n", 		AMD.pixY[i]);
		}
	}
	fclose(fp);
	fp = NULL;

	// 観測データ初期化=============================================================================
	// 欠測データ作成-------------------------------------------------------------------------------
	AMeDAS_DAY DAY;
	memset(&DAY, 0, sizeof(DAY));
	DAY.Size		= 256;
	DAY.STType		= 0;
	DAY.Year		= year;
	DAY.Month		= month;
	for (int i = 0; i < 24; i++)
	{
		DAY.TimeData[i].Rain		= INT16_MAX;
		DAY.TimeData[i].WndDirect	= UINT8_MAX;
		DAY.TimeData[i].WndSpeed	= UINT8_MAX;
		DAY.TimeData[i].Sun			= INT16_MAX;
		DAY.TimeData[i].Temp		= INT16_MAX;
	}
	DAY.DayData.RainTotal	= INT16_MAX;
	DAY.DayData.RainRMK		= INT16_MAX;
	DAY.DayData.RainMax		= INT16_MAX;
	DAY.DayData.WndAvg		= INT16_MAX;
	DAY.DayData.WndRMK		= INT16_MAX;
	DAY.DayData.WndMax		= INT16_MAX;
	DAY.DayData.WndDirect	= INT16_MAX;
	DAY.DayData.TempAvg		= INT16_MAX;
	DAY.DayData.TempRMK		= INT16_MAX;
	DAY.DayData.TempMax		= INT16_MAX;
	DAY.DayData.TempMin		= INT16_MAX;
	DAY.DayData.Sun			= INT16_MAX;
	DAY.DayData.SunRMK		= 9;
	// 欠測データ書込-------------------------------------------------------------------------------
	for (int i = 0; i < numST; i++)
	{
		DAY.STNumber		= AMD.numbers[i];
		for (int j = 1; j <= AMD.Days; j++)
		{
			DAY.Day = j;
			AMD.DT[i * AMD.Days + (j - 1)] = DAY;
		}
	}

	// 観測データ読込===============================================================================
	fp = fopen(szPathDT, "rb");
	if (!fp)
	{
		PRINTF("Open Failed AMeDAS Data : %s\n", szPathDT);
		return FailLoadAMeDAS(fp, AMD);
	}
	fseek(fp, 0, SEEK_END);
	long	sizeDT	= ftell(fp);
	fseek(fp, 0, SEEK_SET);
	int		numDT	= sizeDT / sizeof(AMeDAS_DAY);
	PRINTF("Data Count : %d (%d * %d = %d)\n", numDT, numST, AMD.Days, numST * AMD.Days);
	int32_t	pre			= 0;
	int		nCntST		= 0;
	int		nCntErr		= 0;
	int		nIdxST		= 0;
	int		nWarnIdx	= 0;	// 観測点未発見WARNINGを1回だけ出す（7-1、ログ氾濫防止）
	int		nWarnDay	= 0;	// 不正DAY.Day WARNINGを1回だけ出す（7-1）
	while (fread(&DAY, sizeof(DAY), 1, fp) == 1)
	{
		if (DAY.Size != 256)
		{
			nCntErr++;
		}
		if (pre != DAY.STNumber)
		{
			pre = DAY.STNumber;
			nCntST++;
			// 観測点のINDEX取得（未発見は-1）
			nIdxST = -1;
			for (int i = 0; i < numST; i++)
			{
				if (AMD.numbers[i] == DAY.STNumber)
				{
					nIdxST = i;
					break;
				}
			}
		}
		// 7-1: 観測点番号がindexに存在しないレコードはスキップ（station0誤上書き防止）
		if (nIdxST < 0)
		{
			if (!nWarnIdx)
			{
				PRINTF("WARNING: LoadAMeDAS: index未掲載の観測点番号 %d のレコードをスキップ（以後同種は抑制）\n", DAY.STNumber);
				nWarnIdx = 1;
			}
			continue;
		}
		// 7-1: DAY.Day を [1, AMD.Days] で検証し範囲外はスキップ（範囲外書込防止）
		if (DAY.Day < 1 || DAY.Day > AMD.Days)
		{
			if (!nWarnDay)
			{
				PRINTF("WARNING: LoadAMeDAS: 不正な DAY=%d（観測点 %d）のレコードをスキップ（以後同種は抑制）\n", DAY.Day, DAY.STNumber);
				nWarnDay = 1;
			}
			continue;
		}
		AMD.DT[nIdxST * AMD.Days + (DAY.Day - 1)] = DAY;
	}
	fclose(fp);
	fp = NULL;

	// 観測データチェック===========================================================================
	int		nCntST1	= 0;
	int		nCntND	= 0;
	for (int i = 0; i < numST; i++)
	{
		int		nFg1	= 0;
		int		nFg2	= 0;
		for (int j = 1; j <= AMD.Days; j++)
		{
			if (AMD.DT[i * AMD.Days + (j - 1)].STType == 1)
			{
				nFg1++;
			}
			for (int k = 0; k < 24; k++)
			{
				if (AMD.DT[i * AMD.Days + (j - 1)].TimeData[k].Temp == INT16_MAX)
				{
					nFg2++;
				}
			}
		}
		if (nFg1 > 0)
		{
			nCntST1++;
		}
		if (nFg2 > 0)
		{
			nCntND++;
		}
	}

	// 事後処理=====================================================================================
	PRINTF("End Loading AMeDAS : %d / %d / %d (%d)\n", nCntST, nCntST1, nCntND, nCntErr);
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	SetCalcTemp
// [機能]	指定した日、時刻の気温データを計算領域にセット
// [引数]	AMD		: AMeDASデータ
//			day 	: 日
//			hour	: 時刻
// [戻値]	なし
// [備考]	なし
// [作成]	2026/03/17	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void SetCalcTemp(DataAMeDAS& AMD, const DateTime& dt)
{
	int idxD = MIN(MAX(dt.day - 1, 0), AMD.Days - 1);
	int idxH = MIN(MAX(dt.hour, 0), 23);

	// 通常領域=====================================================================================
	for (int i = 0; i < AMD.count; i++)
	{
		short rawV = AMD.DT[i * AMD.Days + idxD].TimeData[idxH].Temp;
		// 欠測値処理 (欠測値はINT16_MAX)-----------------------------------------------------------
		if (rawV == INT16_MAX)
		{
			AMD.fTemps[i] = NAN;
		}
		else
		{
			AMD.fTemps[i] = (float)rawV * 0.1f; // 10倍値を float へ
		}
	}
	// 残りのパディング(16の倍数まで)を NAN で埋める================================================
	for (int i = AMD.count; i < AMD.alignedNum; i++)
	{
		AMD.fTemps[i] = NAN;
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	SetCalcTempToSlot
// [機能]	指定した日、時刻の気温データを pfTempsArr[slot] にセット（複数時刻並列用）
// [引数]	AMD		: AMeDASデータ
//			day		: 日
//			hour	: 時刻
//			slot	: 書き込み先スロット番号（0 = fTemps と同じ）
// [戻値]	なし
// [備考]	slot=0 は SetCalcTemp と同等（fTemps = pfTempsArr[0] のため）
// [作成]	2026/04/12	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void SetCalcTempToSlot(DataAMeDAS& AMD, const DateTime& dt, int slot)
{
	if (slot < 0)						{	return;		}
	if (slot >= SHTEMP_SLOTS_MAX)		{	return;		}
	if (!AMD.pfTempsArr[slot])			{	return;		}

	float* pDst = AMD.pfTempsArr[slot];
	int idxD = MIN(MAX(dt.day - 1, 0), AMD.Days - 1);
	int idxH = MIN(MAX(dt.hour, 0), 23);

	for (int i = 0; i < AMD.count; i++)
	{
		short rawV = AMD.DT[i * AMD.Days + idxD].TimeData[idxH].Temp;
		pDst[i] = (rawV == INT16_MAX) ? NAN : (float)rawV * 0.1f;
	}
	for (int i = AMD.count; i < AMD.alignedNum; i++)
	{
		pDst[i] = NAN;
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	FreeAnal
// [機能]	解析情報の全開放
// [引数]	AN : 解放する対象
// [戻値]	なし
// [備考]	なし
// [作成]	2026/03/17	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void FreeAnal(DataAnal& AN)
{
	// 確保メモリ開放===============================================================================
	// 近傍点テーブル（SoA）------------------------------------------------------------------------
	if (AN.nbr.pNbrN)					{	_mm_free(AN.nbr.pNbrN);					}
	if (AN.nbr.pNbrIdx)					{	_mm_free(AN.nbr.pNbrIdx);				}
	if (AN.nbr.pNbrD2)					{	_mm_free(AN.nbr.pNbrD2);				}
	if (AN.nbr.pNbrAltDiff)				{	_mm_free(AN.nbr.pNbrAltDiff);			}
	if (AN.nbr.pLandLapse)				{	_mm_free(AN.nbr.pLandLapse);			}
	if (AN.nbr.pNbrCoastPx)				{	_mm_free(AN.nbr.pNbrCoastPx);			}
	if (AN.nbr.pNbrCoastStn)			{	_mm_free(AN.nbr.pNbrCoastStn);			}
	if (AN.nbr.pNbrAltDiffF)			{	_mm_free(AN.nbr.pNbrAltDiffF);			}
	if (AN.nbr.pNbrCoastPxF)			{	_mm_free(AN.nbr.pNbrCoastPxF);			}
	if (AN.nbr.pNbrCoastStnF)			{	_mm_free(AN.nbr.pNbrCoastStnF);			}
	// 事前計算済みテーブル-------------------------------------------------------------------------
	if (AN.nbr.pNbrW)					{	_mm_free(AN.nbr.pNbrW);					}
	if (AN.nbr.pNbrAltW)				{	_mm_free(AN.nbr.pNbrAltW);				}
	if (AN.nbr.pNbrAltWCache)			{	_mm_free(AN.nbr.pNbrAltWCache);			}
	if (AN.nbr.pNbrWF)					{	_mm_free(AN.nbr.pNbrWF);				}
	if (AN.nbr.pNbrAltWF)				{	_mm_free(AN.nbr.pNbrAltWF);				}
	if (AN.nbr.pNbrAltWFCache)			{	_mm_free(AN.nbr.pNbrAltWFCache);		}
	if (AN.pLandIdxMap)					{	_mm_free(AN.pLandIdxMap);				}
	if (AN.pAnalTemp)					{	_mm_free(AN.pAnalTemp);					}
	if (AN.pLandToFull)					{	_mm_free(AN.pLandToFull);				}
	if (AN.pTerrainFeatureLand)			{	_mm_free(AN.pTerrainFeatureLand);		}
	if (AN.ring.pShtTempPool)				{	_mm_free(AN.ring.pShtTempPool);				}
	if (AN.tps.w)						{	_mm_free(AN.tps.w);						}
	if (AN.tps.stLon)					{	_mm_free(AN.tps.stLon);					}
	if (AN.tps.stLat)					{	_mm_free(AN.tps.stLat);					}
	// その他------------------	--------------------------------------------------------------------
	if (AN.area.pAreaMask)				{	_mm_free(AN.area.pAreaMask);			} // uint16_t* （ビットマスク方式）
	// タイムスライス情報---------------------------------------------------------------------------
	for (int s = 0; s < SHTEMP_SLOTS_MAX; s++)
	{
		if (AN.ring.mBoundPacked[s])			{	_mm_free(AN.ring.mBoundPacked[s]);	}
	}
	// 確率マップ集計バッファ-----------------------------------------------------------------------
	if (AN.prob.pCountsA)				{	_mm_free(AN.prob.pCountsA);				}
	if (AN.prob.pCountsM)				{	_mm_free(AN.prob.pCountsM);				}
	if (AN.prob.pValidA)				{	_mm_free(AN.prob.pValidA);				}	// nAnalProb=3時のみ確保
	if (AN.prob.pValidM)				{	_mm_free(AN.prob.pValidM);				}	// nAnalProb=3時のみ確保
	if (AN.stats.pTempHistBuf && AN.stats.pTempHistBuf != AN.stats.aTempHistBuf)
										{	_mm_free(AN.stats.pTempHistBuf);		}	// 時別（中央値用）
	if (AN.stats.pTHistHourBuf)			{	_mm_free(AN.stats.pTHistHourBuf);		}	// 時別（出力用）
	if (AN.stats.pTHistDayBuf)			{	_mm_free(AN.stats.pTHistDayBuf);		}	// 日別（出力用）
	if (AN.stats.pTHistMthBuf)			{	_mm_free(AN.stats.pTHistMthBuf);		}	// 月別（出力用）
	if (AN.stats.pTHistAllBuf)			{	_mm_free(AN.stats.pTHistAllBuf);		}	// 全期間（出力用）
	if (AN.area.pTlHistPool)			{	_mm_free(AN.area.pTlHistPool);			}	// スレッドローカルプール
	if (AN.area.pAreaCntBuf && AN.area.pAreaCntBuf != AN.area.aAreaCntBuf)
										{	_mm_free(AN.area.pAreaCntBuf);			}	// areaCnt受け渡しバッファ
	if (AN.area.pHourlyBuf)				{	_mm_free(AN.area.pHourlyBuf);			}	// 閾値時別統計バッファ
	if (AN.area.pPoiVisit)				{	_mm_free(AN.area.pPoiVisit);			}	// POI BFS訪問済みバッファ
	if (AN.multi.pMultiTlHistPool)		{	_mm_free(AN.multi.pMultiTlHistPool);	}
	if (AN.multi.pMultiTempHistPool)	{	_mm_free(AN.multi.pMultiTempHistPool);	}
	if (AN.multi.pMultiTHistHourPool)	{	_mm_free(AN.multi.pMultiTHistHourPool);	}
	if (AN.multi.pMultiAreaCntPool)		{	_mm_free(AN.multi.pMultiAreaCntPool);	}
	if (AN.multi.pMultiTempMinPool)		{	_mm_free(AN.multi.pMultiTempMinPool);	}
	if (AN.multi.pMultiTempMaxPool)		{	_mm_free(AN.multi.pMultiTempMaxPool);	}
	if (AN.multi.pMultiTempSumPool)		{	_mm_free(AN.multi.pMultiTempSumPool);	}
	if (AN.multi.pMultiTempCntPool)		{	_mm_free(AN.multi.pMultiTempCntPool);	}

	// 構造体クリア=================================================================================
	memset(&AN, 0, sizeof(DataAnal));
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [マクロ]	ANAL_ALLOC
// [機能]	InitAnal系サブ関数用のメモリ確保＋失敗チェック定型（レビュー8-9）。
//			確保失敗時は変数名を表示して -1 を返す（解放は InitAnal 本体が FreeAnal で一括実施するため
//			サブ関数内では行わない）。チェック忘れを構造的に防止する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#define ANAL_ALLOC(ptr, type, count)										\
	do																		\
	{																		\
		(ptr) = (type*)_mm_malloc((size_t)(count) * sizeof(type), 64);		\
		if (!(ptr))															\
		{																	\
			PRINTF("Allocate Memory Failed(InitAnal) : %s\n", #ptr);		\
			return -1;														\
		}																	\
	} while (0)

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitAnalDefaults
// [機能]	解析設定の初期値設定（探索パラメータ・補間パラメータ・lapse状態。InitAnal から分割、2-2-1）
// [引数]	AN 	: 初期化する対象
//			CFG	: 実行時設定情報
// [戻値]	なし
// [備考]	メモリ確保は行わない
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void InitAnalDefaults(DataAnal& AN, const ConfigCore& CFG)
{
	// 計算設定初期化===============================================================================
	AN.pixctx.min_station			= 16;						 	// 最小観測点数（可能な限り）、デフォルト16
	AN.pixctx.radius_init			= 2000.0f;					 	// 探索半径初期値[m]、デフォルト2000m(2km)
	AN.pixctx.radius_max			= 250000.0f;				 	// 探索半径最大値[m]、デフォルト250000m(250km)
	AN.pixctx.extent_range			= 30000.0f;					 	// 探索半径拡大閾値半径[m]、デフォルト30000m(30km)
	AN.pixctx.extent_step1 			= 2000.0f;					 	// 探索半径拡大ステップ（extent_range未満）[m]、デフォルト2000m(2km)
	AN.pixctx.extent_step2			= 10000.0f;					 	// 探索半径拡大ステップ（extent_range以上）[m]、デフォルト10000m(10km)
	AN.pixctx.extent_min_station	= 16;	  						// 探索半径拡大時の最小近傍点数、デフォルト16
	AN.interp.method				= InterpMethodFromInt(CFG.interp.nInterpMethod);	// 気温補間方法
	AN.interp.idw_power				= CFG.interp.fIdwPower;			// Shepardの距離減衰指数
	AN.interp.rbf_sigma				= CFG.interp.fRbfSigma;			// RBFのシグマ（距離減衰の広がり、単位はm）
	AN.interp.barnes_kappa			= 2.5e9f;						// CalcInterpParamsで上書きされる暫定値
	AN.interp.barnes_kappa_fac		= CFG.interp.fBarnesKappaFac;	// kappa = d_nn² × この値（文献値5.052）
	AN.interp.barnes_gamma			= CFG.interp.fBarnesGamma;		// Barnesのガンマ（観測値と背景場の重みのバランス、0～1、要チューニング）
	AN.interp.coast_L				= CFG.interp.fCoastL;			// CFGが設定正本。AN側は補間計算用実効値（OPTIM_PARAMSでは一時上書き）
	AN.interp.tps_lambda			= 1.0f; 				// TPSのLambda、要チューニング

	// lapse_rate テーブル初期値 [緯度帯][季節][時刻帯]
	// 高度補正テーブル: CFGから引き継ぐ（cfg未記載時はInitConfigCoreのデフォルト値）
	// 全ゼロの場合は高度補正なし（GetLapseRateがそのまま0を返す）
	// lapse_*/terrain_* 設定は引数 CFG 経由で参照（pCFG 二重参照は VER.0.4.6.413 で廃止）
	AN.lapse.nCurHour				= 0;
	AN.lapse.nPrevHour				= -1;
	AN.lapse.nCurTimeBand			= 0;
	AN.lapse.nPrevTimeBand			= -1;	// 初回は必ず帯変化扱い
	AN.lapse.nCurTerrainBand		= 0;
	AN.lapse.nPrevTerrainBand		= -1;	// 初回は必ず帯変化扱い
	AN.lapse.nLapseEstMonthValid	= 0;
	AN.lapse.fLapseEstMonth			= 0.0f;
	memset(AN.lapse.nLapseEstHourValid, 0, sizeof(AN.lapse.nLapseEstHourValid));
	memset(AN.lapse.fLapseEstHour, 0, sizeof(AN.lapse.fLapseEstHour));
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitAnalGrid
// [機能]	グリッド系バッファの確保・構築（陸地圧縮マップ・リングバッファ・pAnalTemp・pLandToFull・
//			地形特徴量。InitAnal から分割、2-2-1）
// [引数]	DEM	: 元になるDEMデータ
//			AN 	: 初期化する対象
//			CFG	: 実行時設定情報
// [戻値]	0 : 成功、-1 : 失敗（解放は InitAnal 本体が実施）
// [備考]	pTerrainFeatureLand の確保失敗は WARNING のみで継続（機能無効化）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int InitAnalGrid(const DataDEM& DEM, DataAnal& AN, const ConfigCore& CFG)
{
	size_t	total_pix		= DEM.total_allocated_pix;
	// 陸地バッファ=================================================================================
	ANAL_ALLOC(AN.pLandIdxMap, int, total_pix);
	// 陸地カウントとマップ作成=====================================================================
	int		nLandCount	= 0;
	for (size_t i = 0; i < total_pix; i++)
	{
		if (DEM.pSeaMask[i] > 0)
		// 陸の場合
		{
			AN.pLandIdxMap[i] = nLandCount;
			nLandCount++;
		}
		else
		{
			AN.pLandIdxMap[i] = -1;
		}
	}
	AN.nLandCount = nLandCount;

	// スロット数設定（nParallelSlices + 1、最大 SHTEMP_SLOTS_MAX）=================================
	AN.ring.nParallelSlices		= (CFG.exec.nParallelSlices > 0) ? CFG.exec.nParallelSlices : 1;
	AN.ring.nShtTempSlots		= AN.ring.nParallelSlices + 1;
	if (AN.ring.nShtTempSlots > SHTEMP_SLOTS_MAX)
	{
		AN.ring.nShtTempSlots	= SHTEMP_SLOTS_MAX;
		// pfTempsArr[SHTEMP_SLOTS_MAX]、batchSlots[SHTEMP_SLOTS_MAX]等の配列範囲を
		// 超えないようnParallelSlicesもクランプする（バッファオーバラン防止）
		AN.ring.nParallelSlices	= AN.ring.nShtTempSlots - 1;
		PRINTF("WARNING: PARALLEL_SLICES clipped to %d (SHTEMP_SLOTS_MAX-1)\n", AN.ring.nParallelSlices);
	}
	ANAL_ALLOC(AN.ring.pShtTempPool, int16_t, total_pix * AN.ring.nShtTempSlots);
	// スロット数設定（pShtTempPool）初期化---------------------------------------------------------
	std::fill(AN.ring.pShtTempPool, AN.ring.pShtTempPool + total_pix * AN.ring.nShtTempSlots, (int16_t)INT16_MIN);
	for (int i = 0; i < AN.ring.nShtTempSlots; i++)
	{
		AN.ring.mShtTemp[i] = AN.ring.pShtTempPool + (size_t)i * total_pix;
	}

	// pAnalTemp: Barnes2Pass/TPS使用時のみ確保=====================================================
	// （通常Barnes等では未確保nullptrが正常。mShtTempへ直接出力する）
	// ここでは事前確保に失敗しても即終了せず、ChgInterpMethod側で再試行またはBarnesフォールバックする。
	if (CFG.interp.nInterpMethod == InterpMethodToInt(INTERP_BARNES2PASS) || CFG.interp.nInterpMethod == InterpMethodToInt(INTERP_TPS))
	{
		AN.pAnalTemp = (float*)_mm_malloc(total_pix * sizeof(float), 64);
		if (HasFloatTempSurface(AN))
		{
			NanInitFloatAVX512(AN.pAnalTemp, total_pix);
		}
		else
		{
			PRINTF("WARNING: pAnalTemp pre-allocation failed. ChgInterpMethod will retry or fallback to Barnes.\n");
		}
	}

	// 書き込み参照先（pLandToFull）確保============================================================
	ANAL_ALLOC(AN.pLandToFull, uint32_t, nLandCount);
	// 書き込み参照先（pLandToFull）初期化----------------------------------------------------------
	for (int y = 0; y < DEM.nHeight; y++)
	{
		for (int x = 0; x < DEM.nWidth; x++)
		{
			const size_t	fullIdx	= (size_t)y * DEM.nAlignedWidth + x;
			const int		landIdx	= AN.pLandIdxMap[fullIdx];
			if (landIdx >= 0)
			{
				AN.pLandToFull[landIdx] = (uint32_t)fullIdx;
			}
		}
	}
	if (CFG.terrain.nTerrainCorr > 0)
	{
		CHsCrono crTF;
		crTF.Reset();
		AN.pTerrainFeatureLand = (float*)_mm_malloc((size_t)nLandCount * sizeof(float), 64);
		if (!AN.pTerrainFeatureLand)
		{
			// nullptrは異常終了ではなく、地形補正特徴量なしとして後続処理で無効扱いにする。
			PRINTF("WARNING: 地形補正特徴量メモリ確保失敗のため地形特徴量を無効化して継続します\n");
		}
		else
		{
			#pragma omp parallel for schedule(dynamic, 1024)
			for (int i = 0; i < nLandCount; i++)
			{
				const size_t	fullIdx	= AN.pLandToFull[i];
				const int		y		= (int)(fullIdx / DEM.nAlignedWidth);
				const int		x		= (int)(fullIdx - (size_t)y * DEM.nAlignedWidth);
				const double	lon		= DEM.dLonOrigin + x * DEM.dResX;
				const double	lat		= DEM.dLatOrigin + y * DEM.dResY;
				AN.pTerrainFeatureLand[i] = CalcTerrainFeatureAtLonLat(DEM, lon, lat);
			}
			PRINTF("TerrainFeatureLand Init : %.3f sec.\n", crTF.sec());
		}
	}

	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitAnalNbrTable
// [機能]	近傍点テーブル（SoA）と高度補正キャッシュ（ALTW_CACHE）の確保・初期化
//			（InitAnal から分割、2-2-1）
// [引数]	DEM	: 元になるDEMデータ
//			AN 	: 初期化する対象
//			CFG	: 実行時設定情報
// [戻値]	0 : 成功、-1 : 失敗（解放は InitAnal 本体が実施）
// [備考]	nNbrFloatMode により int16/float の確保系列が変わるためSoA本体はまとめてチェックする。
//			ALTW_CACHE の確保失敗は WARNING のみで継続（キャッシュ無効化）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int InitAnalNbrTable(const DataDEM& DEM, DataAnal& AN, const ConfigCore& CFG)
{
	// 近傍点テーブル（SoA）確保====================================================================
	//	 最大サイズ（nLandCount × NBR_MAX）で事前確保する
	AN.nbr.nNbrFloatMode = CFG.exec.nNbrFloatMode;
	{
		const bool bSrcF = (AN.nbr.nNbrFloatMode & NBR_MODE_SRC_FLOAT) != 0;
		const bool bWF   = (AN.nbr.nNbrFloatMode & NBR_MODE_W_FLOAT)   != 0;
		size_t	nL		= (size_t)AN.nLandCount;
		size_t	nS		= nL * NBR_MAX;
		AN.nbr.pNbrN		= (uint8_t  *)_mm_malloc(nL * sizeof(uint8_t), 64);
		AN.nbr.pNbrIdx		= (uint16_t *)_mm_malloc(nS * sizeof(uint16_t), 64);
		AN.nbr.pNbrD2		= (float    *)_mm_malloc(nS * sizeof(float), 64);
		// pLandLapseは全補間手法共通の陸地ピクセル別lapseキャッシュ。
		AN.nbr.pLandLapse	= (float*)_mm_malloc(nL * sizeof(float), 64);
		// Src配列（bit0）
		if (bSrcF)
		{
			AN.nbr.pNbrAltDiffF  = (float *)_mm_malloc(nS * sizeof(float), 64);
			AN.nbr.pNbrCoastPxF  = (float *)_mm_malloc(nL * sizeof(float), 64);
			AN.nbr.pNbrCoastStnF = (float *)_mm_malloc(nS * sizeof(float), 64);
		}
		else
		{
			AN.nbr.pNbrAltDiff  = (int16_t  *)_mm_malloc(nS * sizeof(int16_t), 64);
			AN.nbr.pNbrCoastPx  = (uint16_t *)_mm_malloc(nL * sizeof(uint16_t), 64);
			AN.nbr.pNbrCoastStn = (uint16_t *)_mm_malloc(nS * sizeof(uint16_t), 64);
		}
		// W配列（bit1）
		if (bWF)
		{
			AN.nbr.pNbrWF    = (float *)_mm_malloc(nS * sizeof(float), 64);
			AN.nbr.pNbrAltWF = (float *)_mm_malloc(nS * sizeof(float), 64);
		}
		else
		{
			AN.nbr.pNbrW    = (uint16_t *)_mm_malloc(nS * sizeof(uint16_t), 64);
			AN.nbr.pNbrAltW = (int16_t  *)_mm_malloc(nS * sizeof(int16_t), 64);
		}
		bool bAllocOK = AN.nbr.pNbrN && AN.nbr.pNbrIdx && AN.nbr.pNbrD2 && AN.nbr.pLandLapse;
		if (bSrcF)
		{
			bAllocOK = bAllocOK && AN.nbr.pNbrAltDiffF && AN.nbr.pNbrCoastPxF && AN.nbr.pNbrCoastStnF;
		}
		else
		{
			bAllocOK = bAllocOK && AN.nbr.pNbrAltDiff && AN.nbr.pNbrCoastPx && AN.nbr.pNbrCoastStn;
		}
		if (bWF)
		{
			bAllocOK = bAllocOK && AN.nbr.pNbrWF && AN.nbr.pNbrAltWF;
		}
		else
		{
			bAllocOK = bAllocOK && AN.nbr.pNbrW && AN.nbr.pNbrAltW;
		}
		if (!bAllocOK)
		{
			PRINTF("Allocate Memory Failed(InitAnal SoA) nNbrFloatMode=%d\n", AN.nbr.nNbrFloatMode);
			return -1;
		}
		memset(AN.nbr.pNbrN,   0, nL * sizeof(uint8_t));
		memset(AN.nbr.pNbrIdx, 0, nS * sizeof(uint16_t));
		NanInitFloatAVX512(AN.nbr.pNbrD2, nS);
		NanInitFloatAVX512(AN.nbr.pLandLapse, nL);
		if (bSrcF)
		{
			NanInitFloatAVX512(AN.nbr.pNbrAltDiffF,  nS);
			NanInitFloatAVX512(AN.nbr.pNbrCoastPxF,  nL);
			NanInitFloatAVX512(AN.nbr.pNbrCoastStnF, nS);
		}
		else
		{
			memset(AN.nbr.pNbrAltDiff,  0, nS * sizeof(int16_t));
			memset(AN.nbr.pNbrCoastPx,  0, nL * sizeof(uint16_t));
			memset(AN.nbr.pNbrCoastStn, 0, nS * sizeof(uint16_t));
		}
		if (bWF)
		{
			memset(AN.nbr.pNbrWF,   0, nS * sizeof(float));
			memset(AN.nbr.pNbrAltWF, 0, nS * sizeof(float));
		}
		else
		{
			memset(AN.nbr.pNbrW,   0, nS * sizeof(uint16_t));
			memset(AN.nbr.pNbrAltW, 0, nS * sizeof(int16_t));
		}
		AN.nbr.nAltWCache			= 0;
		AN.nbr.nAltWCacheBands		= 0;
		AN.nbr.nCurAltWCacheBand	= 0;
		AN.nbr.pCurNbrAltW			= AN.nbr.pNbrAltW;
		AN.nbr.pCurNbrAltWF			= AN.nbr.pNbrAltWF;
		memset(AN.nbr.nAltWCacheHourBand,	0, sizeof(AN.nbr.nAltWCacheHourBand));
		memset(AN.nbr.nAltWCacheLapseBand,	0, sizeof(AN.nbr.nAltWCacheLapseBand));
		memset(AN.nbr.nAltWCacheTerrainBand,	0, sizeof(AN.nbr.nAltWCacheTerrainBand));
		if (CFG.exec.nAltWCache > 0)
		{
			const bool bNeedAltWCache = (CFG.lapse.nLapseEstMode != 2)
									  && ((CFG.lapse.lapse_n_bands > 1) || (CFG.terrain.nTerrainCorr > 0 && CFG.terrain.terrain_n_bands > 1));
			if (bNeedAltWCache)
			{
				int nCacheBands = 0;
				for (int h = 0; h < 24; h++)
				{
					const int lb = GetTimeBand(CFG, h);
					const int tb = GetTerrainBand(CFG, h);
					int band = -1;
					for (int b = 0; b < nCacheBands; b++)
					{
						if (AN.nbr.nAltWCacheLapseBand[b] == lb && AN.nbr.nAltWCacheTerrainBand[b] == tb)
						{
							band = b;
							break;
						}
					}
					if (band < 0)
					{
						if (nCacheBands >= 8)
						{
							PRINTF("WARNING: ALTW_CACHE requires more than 8 bands. Disabled.\n");
							nCacheBands = 0;
							break;
						}
						band = nCacheBands;
						AN.nbr.nAltWCacheLapseBand[band]	= lb;
						AN.nbr.nAltWCacheTerrainBand[band]	= tb;
						nCacheBands++;
					}
					AN.nbr.nAltWCacheHourBand[h] = band;
				}
				if (nCacheBands > 1)
				{
					AN.nbr.nAltWCacheBands = nCacheBands;
					const size_t cacheBytes = (size_t)(nCacheBands - 1) * nS * (bWF ? sizeof(float) : sizeof(int16_t));
					if (bWF)
					{
						AN.nbr.pNbrAltWFCache = (float*)_mm_malloc(cacheBytes, 64);
					}
					else
					{
						AN.nbr.pNbrAltWCache = (int16_t*)_mm_malloc(cacheBytes, 64);
					}
					if ((bWF && !AN.nbr.pNbrAltWFCache) || (!bWF && !AN.nbr.pNbrAltWCache))
					{
						PRINTF("WARNING: Allocate Memory Failed(InitAnal) : pNbrAltWCache. ALTW_CACHE disabled.\n");
						AN.nbr.nAltWCacheBands = 0;
					}
					else
					{
						if (bWF)	{	memset(AN.nbr.pNbrAltWFCache, 0, cacheBytes);	}
						else		{	memset(AN.nbr.pNbrAltWCache,  0, cacheBytes);	}
						AN.nbr.nAltWCache = 1;
						PRINTF("ALTW_CACHE enabled: %d bands, %.1f MB extra\n",
							nCacheBands,
							(double)cacheBytes / (1024.0 * 1024.0));
					}
				}
			}
		}
		AN.nbr.nPreMethod = INTERP_UNKNOWN; // 未設定（BuildWeightTable未実行）
	}

	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitAnalAreaStats
// [機能]	エリアマスク・集計バッファ群（時別統計・気温統計・ヒストグラム・スレッドローカルプール）の
//			確保・初期化（InitAnal から分割、2-2-1）
// [引数]	DEM	: 元になるDEMデータ
//			AN 	: 初期化する対象
//			CFG	: 実行時設定情報
// [戻値]	0 : 成功、-1 : 失敗（解放は InitAnal 本体が実施）
// [備考]	pHourlyBufは、既存の気温統計集計が必要な場合、または閾値時別集計が必要な場合に確保する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int InitAnalAreaStats(const DataDEM& DEM, DataAnal& AN, const ConfigCore& CFG)
{
	// pAreaMask 確保（エリアあり時のみ）===========================================================
	AN.area.fgAreaMaskInitialized	= 0;
	memset(AN.area.vAreaStat, 0, sizeof(AN.area.vAreaStat));
	if (CFG.area.nAreas > 0)
	{
		// uint16_tビットマスク方式（bit[a]=1→エリアa、複数エリア対応）
		ANAL_ALLOC(AN.area.pAreaMask, uint32_t, DEM.total_allocated_pix);
		memset(AN.area.pAreaMask, 0, DEM.total_allocated_pix * sizeof(uint32_t)); // 0=全エリア外
		// nAreas/areaDefs[] は引数 CFG 経由で参照（pCFG 二重参照は VER.0.4.6.413 で廃止）
	}

	// 集計領域確保=================================================================================
	memset(AN.area.nAreaLandPx, 0, sizeof(AN.area.nAreaLandPx));
	if (NeedStepTempStatAggregation(CFG) ||
		(NeedStepAreaCntAggregation(CFG) && HasAnyOutput(CFG.thrOut.nThrHourOut)))
	{
		size_t		bufSz	= (size_t)HOURLY_BUF_MAX * HOURLY_COLS_MAX * sizeof(uint32_t);
		ANAL_ALLOC(AN.area.pHourlyBuf, uint32_t, (size_t)HOURLY_BUF_MAX * HOURLY_COLS_MAX);
		memset(AN.area.pHourlyBuf, 0, bufSz);
	}
	// 気温統計配列初期化（nAnalAreaStat>0 時のみ有効だが常に初期化する）
	for (int a = 0; a < OBTAIN_AREA; a++)
	{
		AN.stats.fTempMin[a] = FLT_MAX;	AN.stats.fTempMax[a] = -FLT_MAX;	AN.stats.dTempSum[a] = 0.0;	AN.stats.nTempCnt[a] = 0;
		AN.stats.fTempMinDay[a] = FLT_MAX;	AN.stats.fTempMaxDay[a] = -FLT_MAX;	AN.stats.dTempSumDay[a] = 0.0;	AN.stats.nTempCntDay[a] = 0;
		AN.stats.fTempMinMth[a] = FLT_MAX;	AN.stats.fTempMaxMth[a] = -FLT_MAX;	AN.stats.dTempSumMth[a] = 0.0;	AN.stats.nTempCntMth[a] = 0;
		AN.stats.fTempMinAll[a] = FLT_MAX;	AN.stats.fTempMaxAll[a] = -FLT_MAX;	AN.stats.dTempSumAll[a] = 0.0;	AN.stats.nTempCntAll[a] = 0;
	}
	// 気温統計ヒストグラム確保（AREA_STATの中央値算出、AREA_HIST出力で使用）
	if (NeedStepTempHistAggregation(CFG))
	{
		// 時別中央値用0.1℃、時別／期間出力用0.5℃。期間の件数だけ64bit。
		const size_t	histSz			= (size_t)OBTAIN_AREA * TEMP_HIST_BINS * sizeof(uint32_t);
		const size_t	thistHourSz		= (size_t)OBTAIN_AREA * THIST_BINS * sizeof(uint32_t);
		const size_t	thistPeriodSz	= (size_t)OBTAIN_AREA * THIST_BINS * sizeof(uint64_t);
		AN.stats.pTempHistBuf	= AN.stats.aTempHistBuf;
		AN.stats.pTHistHourBuf	= (uint32_t*)_mm_malloc(thistHourSz, 64);
		AN.stats.pTHistDayBuf		= (uint64_t*)_mm_malloc(thistPeriodSz, 64);
		AN.stats.pTHistMthBuf		= (uint64_t*)_mm_malloc(thistPeriodSz, 64);
		AN.stats.pTHistAllBuf		= (uint64_t*)_mm_malloc(thistPeriodSz, 64);
		if (!AN.stats.pTHistHourBuf || !AN.stats.pTHistDayBuf ||
			!AN.stats.pTHistMthBuf  || !AN.stats.pTHistAllBuf)
		{
			PRINTF("Allocate Memory Failed(InitAnal TempHistBuf)\n");
			PRINTF("pTHistHourBuf : %lx\n", AN.stats.pTHistHourBuf);
			PRINTF("pTHistDayBuf : %lx\n", AN.stats.pTHistDayBuf);
			PRINTF("pTHistMthBuf : %lx\n", AN.stats.pTHistMthBuf);
			PRINTF("pTHistAllBuf : %lx\n", AN.stats.pTHistAllBuf);
			return -1;
		}
		memset(AN.stats.pTempHistBuf, 0, histSz);
		memset(AN.stats.pTHistHourBuf, 0, thistHourSz);
		memset(AN.stats.pTHistDayBuf, 0, thistPeriodSz);
		memset(AN.stats.pTHistMthBuf, 0, thistPeriodSz);
		memset(AN.stats.pTHistAllBuf, 0, thistPeriodSz);
		// スレッドローカルヒストグラムプール（omp_get_max_threads()×(nAreas+1)×BINS）
		const int    nThr     = omp_get_max_threads();
		const size_t poolSz   = (size_t)nThr * (CFG.area.nAreas + 1) * TEMP_HIST_BINS * sizeof(uint32_t);
		ANAL_ALLOC(AN.area.pTlHistPool, uint32_t, (size_t)nThr * (CFG.area.nAreas + 1) * TEMP_HIST_BINS);
		memset(AN.area.pTlHistPool, 0, poolSz);
		AN.area.nTlHistThreads = nThr;
		AN.area.nTlHistAreas   = CFG.area.nAreas;
	}
	if (NeedStepAreaCntAggregation(CFG))
	{
		// areaCnt受け渡しバッファ（OBTAIN_AREA × THR_DEF_MAX × 4B ≒ 2KB）
		AN.area.pAreaCntBuf = AN.area.aAreaCntBuf;
		memset(AN.area.pAreaCntBuf, 0, (size_t)OBTAIN_AREA * THR_DEF_MAX * sizeof(uint32_t));
	}

	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitAnalMultiPool
// [機能]	並列バッチ集計（CalcBoundaryMaskAndCollectMulti）用プールの確保・初期化
//			（InitAnal から分割、2-2-1）
// [引数]	MP		: 初期化する並列プール
//			RING	: 気温リングバッファ設定（並列スライス数参照）
//			CFG	: 実行時設定情報
// [戻値]	0 : 成功、-1 : 失敗（解放は InitAnal 本体が実施）
// [備考]	USE_CalcBoundaryMaskAndCollectMulti が無効の現運用では状態機械の初期化のみ実施
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int InitAnalMultiPool(MultiPool& MP, const RingBuffer& RING, const ConfigCore& CFG)
{
	// CalcBoundaryMaskAndCollectMulti用プール確保
	// CalcBoundaryMaskAndCollectMultiは「N ステップの近傍参照が L3 に乗り切らない」ため遅い
	// L3キャッシュのサイズによっては効果がある可能性があるのでコードは残す
	MP.Reset();										// 状態機械初期化（VER.0.4.6.167、8-12対応）
	if (USE_CalcBoundaryMaskAndCollectMulti > 0 && RING.nParallelSlices > 1 && NeedMultiAggregationPools(CFG))
	{
		const bool		bNeedHist		= NeedStepTempHistAggregation(CFG);
		const bool		bNeedTHist		= bNeedHist;
		const bool		bNeedAreaCnt	= NeedStepAreaCntAggregation(CFG);
		const bool		bNeedStat		= NeedStepTempStatAggregation(CFG);
		const int		nBatch			= RING.nParallelSlices;
		const int		nTlThr			= omp_get_max_threads();
		const size_t	tlPoolSz		= (size_t)nBatch * nTlThr * (CFG.area.nAreas + 1) * TEMP_HIST_BINS * sizeof(uint32_t);
		const size_t	histSz			= (size_t)nBatch * OBTAIN_AREA * TEMP_HIST_BINS * sizeof(uint32_t);
		const size_t	thistSz			= (size_t)nBatch * OBTAIN_AREA * THIST_BINS * sizeof(uint32_t);
		const size_t	acntSz			= (size_t)nBatch * OBTAIN_AREA * THR_DEF_MAX * sizeof(uint32_t);
		const size_t	statSz			= (size_t)nBatch * OBTAIN_AREA;
		if (bNeedHist)
		{
			MP.pMultiTlHistPool		= (uint32_t*)_mm_malloc(tlPoolSz, 64);
			MP.pMultiTempHistPool	= (uint32_t*)_mm_malloc(histSz,   64);
		}
		if (bNeedTHist)
		{
			MP.pMultiTHistHourPool	= (uint32_t*)_mm_malloc(thistSz, 64);
		}
		if (bNeedAreaCnt)
		{
			MP.pMultiAreaCntPool	= (uint32_t*)_mm_malloc(acntSz, 64);
		}
		if (bNeedStat)
		{
			MP.pMultiTempMinPool	= (float* )_mm_malloc(statSz * sizeof(float),  64);
			MP.pMultiTempMaxPool	= (float* )_mm_malloc(statSz * sizeof(float),  64);
			MP.pMultiTempSumPool	= (double*)_mm_malloc(statSz * sizeof(double), 64);
			MP.pMultiTempCntPool	= (int*   )_mm_malloc(statSz * sizeof(int),    64);
		}
		if ((bNeedHist && (!MP.pMultiTlHistPool || !MP.pMultiTempHistPool)) ||
			(bNeedTHist && !MP.pMultiTHistHourPool) ||
			(bNeedAreaCnt && !MP.pMultiAreaCntPool) ||
			(bNeedStat && (!MP.pMultiTempMinPool || !MP.pMultiTempMaxPool || !MP.pMultiTempSumPool || !MP.pMultiTempCntPool)))
		{
			PRINTF("Allocate Memory Failed(InitAnal MultiPool)\n");
			PRINTF("pMultiTlHistPool : %lx\n", MP.pMultiTlHistPool);
			PRINTF("pMultiTempHistPool : %lx\n", MP.pMultiTempHistPool);
			PRINTF("pMultiTHistHourPool : %lx\n", MP.pMultiTHistHourPool);
			PRINTF("pMultiAreaCntPool : %lx\n", MP.pMultiAreaCntPool);
			return -1;
		}
		if (bNeedHist)
		{
			memset(MP.pMultiTlHistPool,   0, tlPoolSz);
			memset(MP.pMultiTempHistPool, 0, histSz);
		}
		if (bNeedTHist)
		{
			memset(MP.pMultiTHistHourPool, 0, thistSz);
		}
		if (bNeedAreaCnt)
		{
			memset(MP.pMultiAreaCntPool, 0, acntSz);
		}
		if (bNeedStat)
		{
			for (size_t k = 0; k < statSz; k++)
			{
				MP.pMultiTempMinPool[k] = FLT_MAX;
				MP.pMultiTempMaxPool[k] = -FLT_MAX;
				MP.pMultiTempSumPool[k] = 0.0;
				MP.pMultiTempCntPool[k] = 0;
			}
		}
		MP.nMultiParallelSlices = nBatch;
	}

	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitAnalProb
// [機能]	気温閾値確率分析バッファ（月別/全期間×lo/hi）の確保・初期化（InitAnal から分割、2-2-1）
// [引数]	DEM	: 元になるDEMデータ
//			PROB: 初期化する確率マップ
//			CFG	: 実行時設定情報
// [戻値]	0 : 成功、-1 : 失敗（解放は InitAnal 本体が実施）
// [備考]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int InitAnalProb(const DataDEM& DEM, ProbMap& PROB, const ConfigCore& CFG)
{
	// 気温閾値確率分析メモリ確保===================================================================
	if (CFG.anal.nAnalProb > 0 && CFG.threshold.nCntThresholds > 0)
	{
		size_t	nPix	= DEM.total_allocated_pix;
		size_t	nTPix	= (size_t)CFG.threshold.nCntThresholds * nPix;
		ANAL_ALLOC(PROB.pCountsM, uint16_t, nTPix);
		// 初期化-----------------------------------------------------------------------------------
		PROB.nValidM = 0;
		PROB.nValidA = 0;
		memset(PROB.pCountsM, 0, nTPix * sizeof(uint16_t));
		// pCountsM/pCountsA バッファ運用ルール（nAnalProb別）-------------------------------------
		//   nAnalProb=1 (閾値以下のみ): pCountsM/pCountsA を lo 用途で使用
		//   nAnalProb=2 (閾値以上のみ): pCountsM/pCountsA を hi 用途で兼用
		//   nAnalProb=3 (両方)        : pCountsM/pCountsA = lo, hi = 画素別の有効回数（pValidM/pValidA）－ lo
		//   nAnalProb=0              : pCountsM系は未確保（NULL）が正常、確率系処理は早期return
		// 集計ロジック側で nAnalProb を判定し書き込み先を切り替える設計のため、
		// バッファとモードの組合せは設計上常に整合する。出力時の nAnalProb 分岐は[OutputProbText/Image]参照
		// 両方の時のみ、画素別の有効回数も確保-----------------------------------------------------
		if (CFG.anal.nAnalProb == 3)
		{
			ANAL_ALLOC(PROB.pValidM, uint16_t, nPix);
			memset(PROB.pValidM, 0, nPix * sizeof(uint16_t));
		}
		// 全期間集計バッファ（PROB_ANNUAL=1時のみ確保）--------------------------------------------
		if (CFG.anal.nProbAnnual > 0)
		{
			ANAL_ALLOC(PROB.pCountsA, uint32_t, nTPix);
			memset(PROB.pCountsA, 0, nTPix * sizeof(uint32_t));
			if (CFG.anal.nAnalProb == 3)
			{
				ANAL_ALLOC(PROB.pValidA, uint32_t, nPix);
				memset(PROB.pValidA, 0, nPix * sizeof(uint32_t));
			}
		}
		// nAnalProb は引数 CFG.anal.nAnalProb で参照（pCFG 二重参照は VER.0.4.6.413 で廃止）
		size_t memMB = (nTPix * sizeof(uint16_t)) / (1024 * 1024);
		if (CFG.anal.nAnalProb == 3)
		{
			memMB += nPix * sizeof(uint16_t) / (1024 * 1024);
		}
		if (CFG.anal.nProbAnnual > 0)
		{
			memMB += nTPix * sizeof(uint32_t) / (1024 * 1024);
			if (CFG.anal.nAnalProb == 3)
			{
				memMB += nPix * sizeof(uint32_t) / (1024 * 1024);
			}
		}
		PRINTF("ProbMap buffer allocated: %zu MB (MODE=%d, ANNUAL=%d)\n", memMB, CFG.anal.nAnalProb, CFG.anal.nProbAnnual);
	}

	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	SyncThresholdsScaled
// [機能]	閾値リストのスケール変換同期（レビュー1-2-2）。
//			生℃の CFG.threshold.nvThresholds[] から int16 スケール値 RING.nvThresholdsScaled[] を生成する。
//			両リストの**唯一の同期点**であり、閾値スケール変換を変更する場合は本関数のみを修正すること
// [引数]	RING: 格納先（nvThresholdsScaled）
//			CFG	: 閾値定義（threshold.nvThresholds / nCntThresholds）
// [戻値]	なし
// [備考]	要素数は CFG.threshold.nCntThresholds が正本（AN側に複製は持たない）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void SyncThresholdsScaled(RingBuffer& RING, const ConfigCore& CFG)
{
	for (int i = 0; i < CFG.threshold.nCntThresholds; i++)
	{
		RING.nvThresholdsScaled[i]	= (int16_t)lroundf((float)CFG.threshold.nvThresholds[i] * HSS_GRD_FAC_TEMP);
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitAnalThreshold
// [機能]	閾値スケール値の同期と気温境界マスク（mBoundPacked）の確保（InitAnal から分割、2-2-1）
// [引数]	DEM	: 元になるDEMデータ
//			RING: 初期化するリングバッファ
//			CFG	: 実行時設定情報
// [戻値]	0 : 成功、-1 : 失敗（解放は InitAnal 本体が実施）
// [備考]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int InitAnalThreshold(const DataDEM& DEM, RingBuffer& RING, const ConfigCore& CFG)
{
	// 気温境界マスク確保===========================================================================
	// nCntThresholds は引数 CFG.threshold.nCntThresholds で参照、nvThresholds は CFG値をHSS_GRD_FAC_TEMP倍したスケール値
	SyncThresholdsScaled(RING, CFG);
	if (NeedBoundaryMaskGeneration(CFG))
	{
		for (int s = 0; s < RING.nShtTempSlots; s++)
		{
			ANAL_ALLOC(RING.mBoundPacked[s], uint16_t, DEM.total_allocated_pix);
		}
	}

	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitAnalPoi
// [機能]	POI（境界面重心追跡地点）のBFS訪問バッファ確保とピクセル座標解決（InitAnal から分割、2-2-1）
// [引数]	DEM	: 元になるDEMデータ
//			AREA: 初期化するエリア統計
//			CFG	: 実行時設定情報
// [戻値]	0 : 成功、-1 : 失敗（解放は InitAnal 本体が実施）
// [備考]	グリッド範囲外のPOIは nPx/nPy=-1 として保持する（エラーにしない）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int InitAnalPoi(const DataDEM& DEM, AreaStats& AREA, const ConfigCore& CFG)
{
	// POI BFS訪問済みバッファ確保（nAnalCentroid>0 && nPOIs>0 時のみ）=============================
	AREA.nPOIs = 0;
	memset(AREA.poiDefs, 0, sizeof(AREA.poiDefs));
	AREA.pPoiVisit = nullptr;
	if (CFG.anal.nAnalCentroid > 0 && CFG.poi.nPOIs > 0)
	{
		ANAL_ALLOC(AREA.pPoiVisit, uint16_t, DEM.total_allocated_pix);
		memset(AREA.pPoiVisit, 0, DEM.total_allocated_pix * sizeof(uint16_t));
	}
	// POIピクセル座標算出（DEMグリッドから経緯度→ピクセル変換）===================================
	for (int i = 0; i < CFG.poi.nPOIs; i++)
	{
		LocPoint& poi	= AREA.poiDefs[AREA.nPOIs];
		poi				= CFG.poi.poiDefs[i];
		const int px	= (int)((poi.dLon - DEM.dLonOrigin) / DEM.dResX);
		const int py	= (int)((poi.dLat - DEM.dLatOrigin) / DEM.dResY);
		if (px < 0 || px >= DEM.nWidth || py < 0 || py >= DEM.nHeight)
		{
			poi.nPx = -1;
			poi.nPy = -1;
			PRINTF("POI[%d] '%s' (%.6f, %.6f): グリッド範囲外\n", i, poi.szName, poi.dLat, poi.dLon);
		}
		else
		{
			poi.nPx = px;
			poi.nPy = py;
			PRINTF("POI[%d] '%s' → px=(%d, %d)\n", i, poi.szName, px, py);
		}
		AREA.nPOIs++;
	}

	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	PrintInitAnalMemSummary
// [機能]	InitAnal で確保した主要バッファの推定メモリ量をログ出力する（InitAnal から分割、2-2-1）
// [引数]	DEM	: 元になるDEMデータ
//			AN 	: 確保済みの解析バッファ
//			CFG	: 実行時設定情報
// [戻値]	なし
// [備考]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void PrintInitAnalMemSummary(const DataDEM& DEM, const DataAnal& AN, const ConfigCore& CFG)
{
	// メモリサマリー出力===========================================================================
	{
		const size_t	total	= DEM.total_allocated_pix;
		const size_t	land	= (size_t)AN.nLandCount;
		const size_t	nS		= (size_t)AN.ring.nShtTempSlots;
		const size_t	dem_mb	= total * 9 / (1024*1024);
		const size_t	anal_mb	= (total*4 + land*4) / (1024*1024);
		// pNbr*メモリ推定（Common + Src(bit0) + W(bit1)）
		const bool		bSrcF_	= (AN.nbr.nNbrFloatMode & NBR_MODE_SRC_FLOAT) != 0;
		const bool		bWF_	= (AN.nbr.nNbrFloatMode & NBR_MODE_W_FLOAT)   != 0;
		// Common: pNbrN(1), pLandLapse(4), pNbrIdx(2), pNbrD2(4)
		size_t			nbr_bytes = land * (1 + 4) + land * NBR_MAX * (2 + 4);
		// Src: CoastPx(nL) + AltDiff/CoastStn(nS)
		nbr_bytes += bSrcF_ ? (land * 4 + land * NBR_MAX * (4 + 4))
		                    : (land * 2 + land * NBR_MAX * (2 + 2));
		// W: W/AltW(nS)
		nbr_bytes += bWF_   ? (land * NBR_MAX * (4 + 4))
		                    : (land * NBR_MAX * (2 + 2));
		const size_t	altw_cache_bytes = (AN.nbr.nAltWCache && AN.nbr.nAltWCacheBands > 1)
			? (size_t)(AN.nbr.nAltWCacheBands - 1) * land * NBR_MAX * (bWF_ ? sizeof(float) : sizeof(int16_t))
			: 0;
		nbr_bytes += altw_cache_bytes;
		const size_t	nbr_mb	= nbr_bytes / (1024*1024);
		const size_t	altw_cache_mb = altw_cache_bytes / (1024*1024);
		const size_t	sht_mb	= total * 4 * nS / (1024*1024);
		const size_t	area_mb	= AN.area.pAreaMask  ? (total * 4 / (1024*1024)) : 0;
		const size_t N			= (size_t)CFG.threshold.nCntThresholds;
		const size_t NV			= N + ((CFG.anal.nAnalProb == 3) ? 1 : 0);		// 両方の時は画素別の有効回数の分を足す
		const size_t prob_mb	= AN.prob.pCountsM
			? (NV * total * sizeof(uint16_t)) / (1024*1024)
			+ (AN.prob.pCountsA ? (NV * total * sizeof(uint32_t)) / (1024*1024) : 0)
			: 0;
		const size_t total_mb	= dem_mb + anal_mb + nbr_mb + sht_mb + area_mb + prob_mb;
		PRINTF("--- Memory Summary (InitAnal) ---\n");
		PRINTF("  total_pix  : %zu  land_pix: %zu\n", total, land);
		PRINTF("  DEM              : %5zu MB\n", dem_mb);
		PRINTF("  DataAnal fixed   : %5zu MB\n", anal_mb);
		PRINTF("  pNbr* (mode=%d)  : %5zu MB\n", AN.nbr.nNbrFloatMode, nbr_mb);
		if (AN.nbr.nAltWCache)
		{
			PRINTF("    ALTW_CACHE x%d  : %5zu MB (%s)\n", AN.nbr.nAltWCacheBands, altw_cache_mb, bWF_ ? "float" : "int16");
		}
		PRINTF("  ShtTemp+Bound x%d : %5zu MB\n", (int)nS, sht_mb);
		PRINTF("  pAreaMask        : %5zu MB\n", area_mb);
		PRINTF("  ProbMap(N=%d,A=%d): %5zu MB\n", CFG.threshold.nCntThresholds, AN.prob.pCountsA ? 1 : 0, prob_mb);
		PRINTF("  Total est.       : %5zu MB (%.1f GB)\n", total_mb, total_mb/1024.0);
		PRINTF("---------------------------------\n");
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitAnal
// [機能]	解析情報初期化
// [引数]	AN 	: 初期化する対象
//			DEM	: 元になるDEMデータ
//			CFG	: 実行時設定情報
// [戻値]	0 : 成功、-1 : 失敗
// [備考]	呼出側で事前に0クリア済みの DataAnal を想定。既存確保済みの場合は先に解放する。
//			機能ブロック毎の InitAnal* サブ関数に分割（2-2-1）。確保失敗時の解放は本体で一括実施するため、
//			サブ関数は -1 を返すのみ（確保定型は ANAL_ALLOC マクロ参照、8-9）
// [作成]	2026/03/17	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int InitAnal(const DataDEM& DEM, DataAnal& AN, const ConfigCore& CFG)
{
	// 既存確保済みANの再初期化でもメモリを失わないよう、初期化前に解放する。
	// 未初期化スタック領域を渡すと危険なため、呼出側は必ず0クリア済みにする。
	FreeAnal(AN);
	// VER.0.4.6.413: pCFG（二重参照）廃止。設定は各関数が引数 CFG で受け取る。

	InitAnalDefaults(AN, CFG);
	if (InitAnalGrid(DEM, AN, CFG) < 0 ||
		InitAnalNbrTable(DEM, AN, CFG) < 0 ||
		InitAnalAreaStats(DEM, AN, CFG) < 0 ||
		InitAnalMultiPool(AN.multi, AN.ring, CFG) < 0 ||
		InitAnalProb(DEM, AN.prob, CFG) < 0 ||
		InitAnalThreshold(DEM, AN.ring, CFG) < 0 ||
		InitAnalPoi(DEM, AN.area, CFG) < 0)
	{
		FreeAnal(AN);
		return -1;
	}
	PrintInitAnalMemSummary(DEM, AN, CFG);
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	MatchFieldValue
// [機能]	[内部ヘルパー] szFieldValue に対して値が一致するか判定
// [引数]	szFieldVal	: 調べるフィールド値
//			szSpec		: 値の指定
// [戻値]	true:一致、false:不一致
// [備考]	書式: 単値"13100" / 範囲"01000-01999" / 複数"[13101,13102]"。複数の中には範囲も書ける
// [作成]	2026/04/07	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static bool MatchFieldValue(const char* szFieldVal, const char* szSpec)
{
	// 複数値: "[v1,v2,...]"
	if (szSpec[0] == '[')
	{
		char buf[256];
		strncpy(buf, szSpec + 1, sizeof(buf) - 1);
		buf[sizeof(buf)-1]	= '\0';
		char*	end			= strchr(buf, ']');
		if (end)
		{
			*end = '\0';
		}
		char*	tok	= strtok(buf, ",");
		while (tok)
		{
			while (*tok == ' ' || *tok == '\t')
			{
				tok++;
			}
			size_t	len	= strlen(tok);
			while (len > 0 && (tok[len - 1] == ' ' || tok[len - 1] == '\t'))
			{
				tok[--len] = '\0';
			}
			if (len > 0 && MatchFieldValue(szFieldVal, tok))
			{
				return true;
			}
			tok = strtok(nullptr, ",");
		}
		return false;
	}
	// 範囲: "01000-01999"（ハイフン区切り）
	const char* dash = strchr(szSpec, '-');
	if (dash && dash != szSpec)	// 先頭ハイフンは負値として扱わないよう注意
	{
		char	lo[64]	= {};
		char	hi[64]	= {};
		size_t	len		= (size_t)(dash - szSpec);
		strncpy(lo, szSpec, (len < 63) ? len : 63);
		strncpy(hi, dash + 1, 63);
		// 文字列の辞書順比較（ゼロパディング前提）
		return (strcmp(szFieldVal, lo) >= 0 && strcmp(szFieldVal, hi) <= 0);
	}
	// 単値
	return (strcmp(szFieldVal, szSpec) == 0);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	PointInRing
// [機能]	Ray casting法による点-ポリゴン内外判定（JGD2011 lat/lon）
// [引数]	lat		: 緯度
//			lon		: 経度
//			pLat	: ポリゴン緯度
//			pLon	: ポリゴン経度
//			n		: ポリゴン個数
// [戻値]	true : 内側、false : 外側
// [備考]	なし
// [作成]	2026/04/12	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static bool PointInRing(double lat, double lon,
	const double* pLat, const double* pLon, int n)
{
	bool inside = false;
	for (int i = 0, j = n - 1; i < n; j = i++)
	{
		const double	yi	= pLat[i];
		const double	yj	= pLat[j];
		const double	xi	= pLon[i];
		const double	xj	= pLon[j];
		if (((yi > lat) != (yj > lat)) &&
			(lon < (xj - xi) * (lat - yi) / (yj - yi) + xi))
		{
			inside = !inside;
		}
	}
	return inside;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	BuildAreaMask 補助構造体・関数
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
struct AreaRingData {
	std::vector<double> lat;
	std::vector<double> lon;
	int n = 0;
	bool bHole = false;							// true=内周リング（直前の外周リングに属する穴）
	double lat_min, lat_max, lon_min, lon_max;
	AreaRingData() : n(0), lat_min(1e38), lat_max(-1e38), lon_min(1e38), lon_max(-1e38) {}
};

struct AreaPolyData {
	std::vector<AreaRingData> rings;
	double lat_min, lat_max, lon_min, lon_max;
	AreaPolyData() : lat_min(1e38), lat_max(-1e38), lon_min(1e38), lon_max(-1e38) {}
};

struct AreaBBoxData {
	double lat_min, lat_max, lon_min, lon_max;
};

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	AddAreaRing
// [機能]	OGRリングをAreaPolyDataへ追加し、緯度経度BBOXを更新
// [引数]	poly	: 追加先ポリゴンデータ
//			ring	: OGRリング（3点未満は無視）
//			bHole	: true=内周リング（穴）、false=外周リング
// [戻値]	true:追加した、false:無効なリングのため追加しない
// [備考]	内周リングは、所属する外周リングの直後に続けて追加すること
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static bool AddAreaRing(AreaPolyData& poly, OGRLinearRing* ring, bool bHole)
{
	if (!ring)
	{
		return false;
	}
	const int np = ring->getNumPoints();
	if (np < 3)
	{
		return false;
	}
	AreaRingData rd;
	rd.bHole = bHole;
	rd.lat.resize(np);
	rd.lon.resize(np);
	rd.n = np;
	for (int k = 0; k < np; k++)
	{
		rd.lon[k] = ring->getX(k);
		rd.lat[k] = ring->getY(k);
		if (rd.lat[k] < rd.lat_min) rd.lat_min = rd.lat[k];
		if (rd.lat[k] > rd.lat_max) rd.lat_max = rd.lat[k];
		if (rd.lon[k] < rd.lon_min) rd.lon_min = rd.lon[k];
		if (rd.lon[k] > rd.lon_max) rd.lon_max = rd.lon[k];
	}
	poly.lat_min = std::min(poly.lat_min, rd.lat_min);
	poly.lat_max = std::max(poly.lat_max, rd.lat_max);
	poly.lon_min = std::min(poly.lon_min, rd.lon_min);
	poly.lon_max = std::max(poly.lon_max, rd.lon_max);
	poly.rings.push_back(std::move(rd));
	return true;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	IsPointInAreaRing
// [機能]	点がリングの内側にあるかをBBOXで絞り込んでから判定する
// [引数]	rd		: リングデータ
//			lat/lon	: 判定する点の緯度・経度
// [戻値]	true:内側、false:外側
// [備考]	外周・内周の区別はしない
// [作成]	2026/12/29	Claude（VER.0.4.8.000）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline bool IsPointInAreaRing(const AreaRingData& rd, double lat, double lon)
{
	if (lat < rd.lat_min || lat > rd.lat_max || lon < rd.lon_min || lon > rd.lon_max)
	{
		return false;
	}
	return PointInRing(lat, lon, rd.lat.data(), rd.lon.data(), rd.n);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	AddAreaPolygon
// [機能]	OGRポリゴンの外周リングと内周リング（穴）をAreaPolyDataへ追加
// [引数]	poly	: 追加先ポリゴンデータ
//			poPoly	: OGRポリゴン
// [戻値]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void AddAreaPolygon(AreaPolyData& poly, OGRPolygon* poPoly)
{
	if (!poPoly)
	{
		return;
	}
	if (!AddAreaRing(poly, poPoly->getExteriorRing(), false))
	{
		return;
	}
	for (int i = 0; i < poPoly->getNumInteriorRings(); i++)
	{
		AddAreaRing(poly, poPoly->getInteriorRing(i), true);
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	AddAreaGeometry
// [機能]	OGRジオメトリ（ポリゴン／マルチポリゴン）をAreaPolyDataへ追加
// [引数]	poly	: 追加先ポリゴンデータ
//			poGeom	: OGRジオメトリ（NULL可）
// [戻値]	なし
// [備考]	ポリゴン以外の形状は無視する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void AddAreaGeometry(AreaPolyData& poly, OGRGeometry* poGeom)
{
	if (!poGeom)
	{
		return;
	}
	const OGRwkbGeometryType	gtype	= wkbFlatten(poGeom->getGeometryType());
	if (gtype == wkbPolygon)
	{
		AddAreaPolygon(poly, (OGRPolygon*)poGeom);
	}
	else if (gtype == wkbMultiPolygon)
	{
		OGRMultiPolygon*	mp	= (OGRMultiPolygon*)poGeom;
		for (int gi = 0; gi < mp->getNumGeometries(); gi++)
		{
			AddAreaPolygon(poly, (OGRPolygon*)mp->getGeometryRef(gi));
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	LoadAreaShpFile
// [機能]	1つのSHPファイルを1回だけ走査し、そのファイルを使う全エリアのポリゴンを読み込む（フィールド値一致のみ採用）
// [引数]	CFG			: 共通設定（areaDefs参照）
//			vArea		: このファイルを使うエリアのインデックス（1個以上、同じSHPパス）
//			shpPolys	: [out] エリア別ポリゴンデータ配列 [nAreas]
// [戻値]	なし
// [備考]	open失敗・layer無し・指定フィールド無し・一致リング0件は、エリアごとにWARNING
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void LoadAreaShpFile(const ConfigCore& CFG, const std::vector<int>& vArea, std::vector<AreaPolyData>& shpPolys)
{
	const char*		szPath	= CFG.area.areaDefs[vArea[0]].szShpPath;
	GDALDataset*	poDS	= (GDALDataset*)GDALOpenEx(szPath, GDAL_OF_VECTOR | GDAL_OF_READONLY, nullptr, nullptr, nullptr);
	OGRLayer*		poLayer	= poDS ? poDS->GetLayer(0) : nullptr;
	if (!poLayer)
	{
		for (int ai : vArea)
		{
			PRINTF(poDS ? "WARNING: BuildAreaMask[%d:%s]: SHP layer 0 not found: %s\n"
						: "WARNING: BuildAreaMask[%d:%s]: SHP open failed: %s\n",
				   ai, CFG.area.areaDefs[ai].szName, szPath);
		}
		if (poDS)
		{
			GDALClose(poDS);
		}
		return;
	}
	poLayer->ResetReading();

	// エリアごとのフィールド番号（-1:条件なし＝全件採用）==========================================
	std::vector<int>	vLoad;		// 読込対象のエリア
	std::vector<int>	vField;		// vLoadと同順のフィールド番号
	for (int ai : vArea)
	{
		const AreaDef&	a		= CFG.area.areaDefs[ai];
		int				nFldIdx	= -1;
		if (a.szFieldName[0])
		{
			nFldIdx = poLayer->GetLayerDefn()->GetFieldIndex(a.szFieldName);
			if (nFldIdx < 0)
			{
				PRINTF("WARNING: BuildAreaMask[%d:%s]: field '%s' not found: %s\n",
					   ai, a.szName, a.szFieldName, szPath);
				continue;
			}
		}
		vLoad.push_back(ai);
		vField.push_back(a.szFieldValue[0] ? nFldIdx : -1);
	}

	// 全図形を1回だけ走査し、一致するエリアへ振り分ける============================================
	OGRFeature*	poFeat;
	while (!vLoad.empty() && (poFeat = poLayer->GetNextFeature()) != nullptr)
	{
		for (size_t k = 0; k < vLoad.size(); k++)
		{
			const AreaDef&	a	= CFG.area.areaDefs[vLoad[k]];
			if (vField[k] < 0 || MatchFieldValue(poFeat->GetFieldAsString(vField[k]), a.szFieldValue))
			{
				AddAreaGeometry(shpPolys[vLoad[k]], poFeat->GetGeometryRef());
			}
		}
		OGRFeature::DestroyFeature(poFeat);
	}
	GDALClose(poDS);

	for (int ai : vLoad)
	{
		const AreaDef&	a	= CFG.area.areaDefs[ai];
		PRINTF("BuildAreaMask[%d] SHP '%s': %zu rings loaded\n",
			ai, a.szShpPath, shpPolys[ai].rings.size());
		if (shpPolys[ai].rings.empty())
		{
			PRINTF("WARNING: BuildAreaMask[%d:%s]: no polygon rings matched: %s field=%s value=%s\n",
				   ai, a.szName, a.szShpPath, a.szFieldName, a.szFieldValue);
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	LoadAreaShpPolygons
// [機能]	全SHPエリア（nType==1）のポリゴンを読み込む
// [引数]	CFG			: 共通設定（areaDefs参照）
//			shpPolys	: [out] エリア別ポリゴンデータ配列 [nAreas]
// [戻値]	なし
// [備考]	同じSHPを使うエリアはまとめて、1つのファイルを1回だけ読む
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void LoadAreaShpPolygons(const ConfigCore& CFG, std::vector<AreaPolyData>& shpPolys)
{
	std::vector<char>	vDone(CFG.area.nAreas, 0);
	for (int ai = 0; ai < CFG.area.nAreas; ai++)
	{
		if (CFG.area.areaDefs[ai].nType != 1 || vDone[ai])
		{
			continue;
		}
		std::vector<int>	vArea;
		for (int k = ai; k < CFG.area.nAreas; k++)
		{
			if (CFG.area.areaDefs[k].nType == 1 && strcmp(CFG.area.areaDefs[k].szShpPath, CFG.area.areaDefs[ai].szShpPath) == 0)
			{
				vArea.push_back(k);
				vDone[k] = 1;
			}
		}
		LoadAreaShpFile(CFG, vArea, shpPolys);
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	BuildAreaBBoxList
// [機能]	各エリアの緯度経度BBOXを構築（矩形は定義値、SHPは読込ポリゴンの外接矩形）
// [引数]	CFG		: 共通設定（areaDefs参照）
//			shpPolys	: SHP読込済みポリゴンデータ配列
//			areaBBox	: [out] エリア別BBOX配列 [nAreas]
// [戻値]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void BuildAreaBBoxList(const ConfigCore& CFG, const std::vector<AreaPolyData>& shpPolys,
							  std::vector<AreaBBoxData>& areaBBox)
{
	areaBBox.resize(CFG.area.nAreas);
	for (int ai = 0; ai < CFG.area.nAreas; ai++)
	{
		const AreaDef& a = CFG.area.areaDefs[ai];
		if (a.nType == 0)
		{
			areaBBox[ai] = {a.lat_s, a.lat_n, a.lon_w, a.lon_e};
		}
		else
		{
			areaBBox[ai] = {shpPolys[ai].lat_min, shpPolys[ai].lat_max,
							shpPolys[ai].lon_min, shpPolys[ai].lon_max};
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	RasterizeAreaMask
// [機能]	陸地ピクセル毎に各エリア所属を判定し pAreaMask へビットで書き込む
// [引数]	DEM		: DEMデータ（SeaMask・座標参照）
//			AREA	: エリア統計（pAreaMask書込）
//			CFG		: 共通設定（areaDefs参照）
//			shpPolys	: SHPポリゴンデータ
//			areaBBox	: エリア別BBOX（早期スキップ用）
// [戻値]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void RasterizeAreaMask(const DataDEM& DEM, AreaStats& AREA, const ConfigCore& CFG,
							  const std::vector<AreaPolyData>& shpPolys,
							  const std::vector<AreaBBoxData>& areaBBox)
{
	if (CFG.area.nAreas <= 0 || !AREA.pAreaMask)
	{
		return;
	}

	const int nWA = DEM.nAlignedWidth;
	const int nW  = DEM.nWidth;
	const int nH  = DEM.nHeight;

	#pragma omp parallel for schedule(static)
	for (int y = 0; y < nH; y++)
	{
		const double lat = DEM.dLatOrigin + DEM.dResY * y;
		for (int x = 0; x < nW; x++)
		{
			const size_t idx = (size_t)y * nWA + x;
			if (!DEM.pSeaMask[idx]) { continue; }
			const double lon = DEM.dLonOrigin + DEM.dResX * x;

			for (int ai = 0; ai < CFG.area.nAreas; ai++)
			{
				const AreaBBoxData& bb = areaBBox[ai];
				if (lat < bb.lat_min || lat > bb.lat_max ||
					lon < bb.lon_min || lon > bb.lon_max)
				{
					continue;
				}

				const AreaDef& a = CFG.area.areaDefs[ai];
				bool hit = false;
				if (a.nType == 0)
				{
					hit = true;
				}
				else
				{
					// リングは「外周、その穴…、外周、その穴…」の順。外周の内側かつ穴の外側を所属とする
					const std::vector<AreaRingData>& rings = shpPolys[ai].rings;
					for (size_t r = 0; r < rings.size() && !hit; )
					{
						bool	bIn	= IsPointInAreaRing(rings[r], lat, lon);
						for (r++; r < rings.size() && rings[r].bHole; r++)
						{
							if (bIn && IsPointInAreaRing(rings[r], lat, lon))
							{
								bIn = false;
							}
						}
						hit = bIn;
					}
				}
				if (hit)
				{
					AREA.pAreaMask[idx] |= (uint32_t)(1u << ai);
				}
			}
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CountAreaLandPixels
// [機能]	全域＋エリア別の陸地ピクセル数を集計し、確率マップ用陸地数も更新
// [引数]	DEM		: DEMデータ（SeaMask参照）
//			AREA	: エリア統計（nAreaLandPx書込）
//			PROB	: 確率マップ（nvLandCount書込）
//			CFG		: 共通設定（nAreas参照）
// [戻値]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void CountAreaLandPixels(const DataDEM& DEM, AreaStats& AREA, ProbMap& PROB, const ConfigCore& CFG)
{
	const int nWA = DEM.nAlignedWidth;
	const int nW  = DEM.nWidth;
	const int nH  = DEM.nHeight;

	for (int y = 0; y < nH; y++)
	{
		for (int x = 0; x < nW; x++)
		{
			const size_t idx = (size_t)y * nWA + x;
			if (!DEM.pSeaMask[idx])
			{
				continue;
			}
			AREA.nAreaLandPx[AREA_DEF_MAX]++;
			uint32_t bits = AREA.pAreaMask ? AREA.pAreaMask[idx] : 0;
			while (bits)
			{
				const int ai = __builtin_ctz(bits);
				AREA.nAreaLandPx[ai]++;
				bits &= bits - 1;
			}
		}
	}

	if (PROB.pCountsM)
	{
		PROB.nvLandCount[0] = AREA.nAreaLandPx[AREA_DEF_MAX];
		for (int ai = 0; ai < CFG.area.nAreas; ai++)
		{
			PROB.nvLandCount[ai + 1] = AREA.nAreaLandPx[ai];
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	PrintAreaMaskSummary
// [機能]	エリアマスク構築結果（陸地数）をログ出力。陸地0エリアはWARNING
// [引数]	AREA: エリア統計（nAreaLandPx参照）
//			CFG	: 共通設定（areaDefs参照）
//			sec	: 構築所要時間 [sec]
// [戻値]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void PrintAreaMaskSummary(const AreaStats& AREA, const ConfigCore& CFG, double sec)
{
	PRINTF("BuildAreaMask(%.3fsec.): land=%u  areas=", sec, AREA.nAreaLandPx[AREA_DEF_MAX]);
	if (CFG.area.nAreas == 0)
	{
		PRINTF("(none)\n");
	}
	for (int ai = 0; ai < CFG.area.nAreas; ai++)
	{
		PRINTF("%u%s", AREA.nAreaLandPx[ai], ai < CFG.area.nAreas - 1 ? "," : "\n");
	}
	for (int ai = 0; ai < CFG.area.nAreas; ai++)
	{
		if (AREA.nAreaLandPx[ai] == 0)
		{
			const AreaDef& a = CFG.area.areaDefs[ai];
			PRINTF("WARNING: BuildAreaMask[%d:%s]: area has 0 land pixels (type=%d)\n",
				   ai, a.szName, a.nType);
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	BuildAreaMask
// [機能]	エリアマスクを構築（月初1回だけ呼ぶ）
//			各ピクセルがどのエリアに属するかを pAreaMask[] にビットマスクで格納
//			bit[a]=1 → エリアa に属する（複数エリア重複対応）
//			0=対象外（海・全エリア外）
// [引数]	DEM : DEMデータ（SeaMask・座標参照）
//			AN  : DataAnal（pAreaMask書き込み先）
//			CFG  : 解析基本設定（ConfigCore）
// [備考]	nAreas==0 でも全域統計（AREA_DEF_MAX）は更新する
// [作成]	2026/03/23	渡辺　裕朗
// [修正]	2026/04/01	int方式→uint16_tビットマスク方式に変更
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void BuildAreaMask(const DataDEM& DEM, DataAnal& AN, const ConfigCore& CFG)
{
	// 実行チェック=================================================================================
	// fgAreaMaskInitialized の状態遷移:
	//   0=未構築 → 本関数で1=初回完了に遷移（pAreaMask + nAreaLandPx[] 初期化）
	//   1=初回完了 → InitOutputAfterAreaMask 側で DataAnal 依存出力を初期化した後 2=出力済 に遷移
	//   2=出力済 → 以降の月遷移では本関数は何もしない（エリア定義は初月で固定）
	// 複数月処理時、エリア定義は CFG 由来で月毎に変わらない前提のため早期 return で問題なし。
	if (AN.area.fgAreaMaskInitialized > 0)	{	return;		}
	if (CFG.area.nAreas > 0 && !AN.area.pAreaMask)	{	return;		}

	// 実装本体=====================================================================================
	CHsCrono crST;
	crST.Reset();

	// 全ピクセルを0（全エリア外）で初期化==========================================================
	if (AN.area.pAreaMask)
	{
		memset(AN.area.pAreaMask, 0, DEM.total_allocated_pix * sizeof(uint32_t));
	}
	memset(AN.area.nAreaLandPx, 0, sizeof(AN.area.nAreaLandPx));

	std::vector<AreaPolyData> shpPolys(CFG.area.nAreas);
	std::vector<AreaBBoxData> areaBBox;

	// SHP読込→BBOX準備→マスク生成→陸地数集計=======================================================
	LoadAreaShpPolygons(CFG, shpPolys);
	BuildAreaBBoxList(CFG, shpPolys, areaBBox);
	RasterizeAreaMask(DEM, AN.area, CFG, shpPolys, areaBBox);
	CountAreaLandPixels(DEM, AN.area, AN.prob, CFG);

	// 事後処理=====================================================================================
	AN.area.fgAreaMaskInitialized	= 1;
	PrintAreaMaskSummary(AN.area, CFG, crST.sec());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CalcAreaStat
// [機能]  エリア別・閾値別 統計を1ステップ分集計
//		   - 境界の有無（BOUND）: bit c が立っているピクセルがあるか
//		   - 面積（T<thr）:    areaCnt（InterpolationMain/CalcBoundaryMaskAndCollectで集計済）から取得
//		   - VANISH/APPEAR:   prev_exist_bitsと比較
// [引数]  DEM     : DEMデータ
//		   AN      : DataAnal（mBoundPacked・pAreaCntBuf・pAreaMask参照）
//		   dtCurDT : 集計対象日時（pHourlyBufへの追記用）
//		   CFG     : 共通設定（ConfigCore）
// [戻値]	なし
// [備考]	全点欠測の時刻は集計対象外（Steps・時別行とも加算しない）。
//			T≥閾値の面積は「陸地数－欠測数－T<閾値の数」で求め、欠測ピクセルを含めない
// [作成]	2026/03/23	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void CalcAreaStat(const DataDEM& DEM, DataAnal& AN, const DateTime& dtCurDT, const ConfigCore& CFG)
{
	// 実行チェック=================================================================================
	if (!AN.ring.mBoundPacked[0])											{	return;		}
	if (!AN.area.pAreaCntBuf)												{	return;		}
	// 全出力無効時スキップ-------------------------------------------------------------------------
	if (!HasAnyOutput(CFG.thrOut.nThrHourOut) && !CFG.thrOut.nThrLoOut && !CFG.thrOut.nThrHiOut)	{	return;		}

	// 実装本体=====================================================================================
	CHsCrono crST;
	crST.Reset();

	const int		IdxS	= GetCurrentTempSlot(AN);
	const uint16_t*	pPacked	= AN.ring.mBoundPacked[IdxS];
	const int16_t*	pSht	= AN.ring.mShtTemp[IdxS];
	if (!HasValidTempSurface(AN, IdxS))
	{
		return;
	}
	// pAnalTemp参照不要（areaCntはInterpolationMainで集計済み）
	const int		nBits	= CFG.threshold.nCntThresholds;
	const int		nLand	= AN.nLandCount;

	uint16_t boundBits[OBTAIN_AREA]				= {};	// 境界がある閾値のビット
	uint32_t missCnt[OBTAIN_AREA]				= {};	// 欠測ピクセル数
	// areaCntはInterpolationMainで集計済み（pAreaCntBuf参照）
	// Multi並列モード時はサブステップ対応プールを参照
	const uint32_t* areaCnt = (AN.multi.IsActive() && AN.multi.pMultiAreaCntPool)
		? AN.multi.pMultiAreaCntPool + (size_t)AN.multi.SubStep() * OBTAIN_AREA * THR_DEF_MAX
		: AN.area.pAreaCntBuf;	// [OBTAIN_AREA × 16]

	// 境界の有無と欠測数。複数時刻並列処理では CalcBoundaryMaskAndCollectMulti が集計済み=========
	if (AN.multi.IsActive() && AN.multi.bAreaBitsReady)
	{
		memcpy(boundBits, AN.multi.aBoundBits[AN.multi.SubStep()], sizeof(boundBits));
		memcpy(missCnt,   AN.multi.aMissCnt[AN.multi.SubStep()],   sizeof(missCnt));
	}
	else
	{
		#pragma omp parallel
		{
			uint16_t tlBoundBits[OBTAIN_AREA]	= {};
			uint32_t tlMissCnt[OBTAIN_AREA]		= {};

			#pragma omp for schedule(static)
			for (int i = 0; i < nLand; i++)
			{
				const size_t	idx		= AN.pLandToFull[i];
				const bool		bMiss	= (pSht[idx] == (int16_t)INT16_MIN);
				if (!bMiss && !pPacked[idx])
				{
					continue;
				}
				AddAreaBits(tlBoundBits, tlMissCnt, AN.area.pAreaMask ? AN.area.pAreaMask[idx] : 0, pPacked[idx], bMiss);
			}
			#pragma omp critical
			{
				for (int ai = 0; ai < OBTAIN_AREA; ai++)
				{
					boundBits[ai]	|= tlBoundBits[ai];
					missCnt[ai]		+= tlMissCnt[ai];
				}
			}
		}
	}

	// AreaMonthStat 集計===========================================================================
	for (int ai = 0; ai <= AREA_DEF_MAX; ai++)
	{
		if (ai < CFG.area.nAreas || ai == AREA_DEF_MAX)
		{
			AreaMonthStat&		st				= AN.area.vAreaStat[ai];
			const uint32_t		landPx			= (AN.area.nAreaLandPx[ai] > missCnt[ai]) ? AN.area.nAreaLandPx[ai] - missCnt[ai] : 0;	// 有効陸地数

			// lo側（T<閾値）集計-------------------------------------------------------------------
			if (CFG.thrOut.nThrLoOut)
			{
				uint16_t	cur_exist_bits	= 0;
				for (int c = 0; c < nBits; c++)
				{
					if ((boundBits[ai] >> c) & 1)
					{
						st.exist_h[c]++;
						cur_exist_bits |= (uint16_t)(1 << c);
					}
					st.area_sum[c] += areaCnt[(size_t)ai * THR_DEF_MAX + c];
					if (areaCnt[(size_t)ai * THR_DEF_MAX + c] > st.area_max[c])
					{
						st.area_max[c] = areaCnt[(size_t)ai * THR_DEF_MAX + c];
					}
				}
				const uint16_t changed = cur_exist_bits ^ st.prev_exist_bits;
				if (changed && st.nSteps > 0)
				{
					for (int c = 0; c < nBits; c++)
					{
						if (!((changed >> c) & 1))		{ continue; }
						if ((st.prev_exist_bits >> c) & 1)	{ st.vanish[c]++; }
						else								{ st.appear[c]++; }
					}
				}
				st.prev_exist_bits = cur_exist_bits;
			}

			// hi側（T≥閾値）集計-------------------------------------------------------------------
			if (CFG.thrOut.nThrHiOut)
			{
				uint16_t	cur_hi_bits	= 0;
				for (int c = 0; c < nBits; c++)
				{
					const uint32_t pxLo = areaCnt[(size_t)ai * THR_DEF_MAX + c];
					const uint32_t pxHi = (landPx > pxLo) ? landPx - pxLo : 0;
					st.area_sum_hi[c] += pxHi;
					if (pxHi > st.area_max_hi[c])
					{
						st.area_max_hi[c] = pxHi;
					}
					if (pxHi > 0)
					{
						st.exist_h_hi[c]++;
						cur_hi_bits |= (uint16_t)(1 << c);
					}
				}
				const uint16_t changed_hi = cur_hi_bits ^ st.prev_exist_bits_hi;
				if (changed_hi && st.nSteps > 0)
				{
					for (int c = 0; c < nBits; c++)
					{
						if (!((changed_hi >> c) & 1))			{ continue; }
						if ((st.prev_exist_bits_hi >> c) & 1)	{ st.vanish_hi[c]++; }
						else									{ st.appear_hi[c]++; }
					}
				}
				st.prev_exist_bits_hi = cur_hi_bits;
			}

			st.nSteps++;
		}
	}

	// pHourlyBuf への追記（VER.0.4.6.171、1-6対応で月毎の上限 nHourlyCapacity を使用）============
	// nHourlyCapacity = DaysOfMonth(y,m)×24（28×24=672 ～ 31×24=744）。確保上限 HOURLY_BUF_MAX(744) 以下。
	if (HasAnyOutput(CFG.thrOut.nThrHourOut) && AN.area.pHourlyBuf && AN.area.nHourlySteps < AN.area.nHourlyCapacity)
	{
		int			si	= AN.area.nHourlySteps;
		uint32_t*	row	= AN.area.pHourlyBuf + (size_t)si * HOURLY_COLS_MAX;
		int			col	= 0;

		row[col++] = (uint32_t)dtCurDT.year;
		row[col++] = (uint32_t)dtCurDT.month;
		row[col++] = (uint32_t)dtCurDT.day;
		row[col++] = (uint32_t)dtCurDT.hour;

		// ブロック: 閾値→エリア順のピクセル数（ratio出力時はOutputThrStatHourでfloat計算）--------
		for (int c = 0; c < nBits; c++)
		{
			row[col++] = areaCnt[(size_t)AREA_DEF_MAX * THR_DEF_MAX + c];
			for (int ai = 0; ai < CFG.area.nAreas; ai++)
			{
				row[col++] = areaCnt[(size_t)ai * THR_DEF_MAX + c];
			}
		}
		AN.area.nHourlySteps++;
	}

	// 事後処理=====================================================================================
	g_TML.SetData(PROC_TM_AreaStatics, crST.msec());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// 補間手法メタデータテーブル（VER.0.4.6.172、8-8対応）。短縮名・日本語名を一元管理。
// 旧 GetInterpMethodName の switch と TemperatureInterpolation のログ switch を本テーブルに集約。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static const InterpMethodInfo g_InterpMethodInfo[] =
{
	{ INTERP_IDW,			"IDW",			"IDW（逆距離加重）法"			},
	{ INTERP_RBF_GAUSS,		"RBF_GAUSS",	"ガウシアンRBF法"				},
	{ INTERP_SHEPARD,		"SHEPARD",		"Shepard修正IDW（べき乗可変）法"	},
	{ INTERP_BARNES,		"BARNES_1PASS",	"Barnes 1Pass法"				},
	{ INTERP_BARNES2PASS,	"BARNES_2PASS",	"Barnes 2Pass法"				},
	{ INTERP_TPS,			"TPS",			"TPS（Thin Plate Spline）法"		},
	{ INTERP_KRIGING_S,		"KRIGING_S",	"簡易クリギング法"				},
	{ INTERP_KRIGING_OK,	"KRIGING_OK",	"Ordinary Kriging近似法"			},
};

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	GetInterpMethodName / GetInterpMethodJaName
// [機能]	補間手法名取得（短縮名 / 日本語名）。g_InterpMethodInfo テーブルを線形検索。
// [引数]	method	: INTERP_* 定数
// [戻値]	補間手法名（不正値はフォールバック文字列）
// [備考]	解析概要ファイル出力 / ログ表示用
// [作成]	2026/05/09	渡辺　裕朗（VER.0.4.6.172 でテーブル駆動化）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
const char* GetInterpMethodName(InterpMethod method)
{
	for (const auto& info : g_InterpMethodInfo)
	{
		if (info.method == method)		{	return info.szShortName;	}
	}
	return "UNKNOWN";
}

const char* GetInterpMethodName(int method)
{
	return GetInterpMethodName(InterpMethodFromInt(method));
}

const char* GetInterpMethodJaName(InterpMethod method)
{
	for (const auto& info : g_InterpMethodInfo)
	{
		if (info.method == method)		{	return info.szJaName;	}
	}
	return "Unknown interpolation method";
}

const char* GetInterpMethodJaName(int method)
{
	return GetInterpMethodJaName(InterpMethodFromInt(method));
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	FlushProvMonthToAccum
// [機能]	月次確率バッファ（pCountsM/nValidM）を全期間バッファ（pCountsA/nValidA）に加算してリセット
// [引数]	DEM : DEMデータ（total_allocated_pix参照）
//			AN	: DataAnal
//			CFG	: 共通設定（nCntThresholds参照）
//			dt	: 月（ログ出力用）
// [戻値]	なし
// [備考]	nAnalProb==0の場合は何もしない
//			月末の OutputThrStatMonth/OutputThrStatHour と同じタイミングで呼ぶ
// [作成]	2026/04/01
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void FlushProvMonthToAccum(const DataDEM& DEM, DataAnal& AN, const ConfigCore& CFG, const DateTime& dt)
{
	// 実行チェック=================================================================================
	if (!AN.prob.pCountsM)		{	return;		}

	// 処理実体=====================================================================================
	CHsCrono crST;
	crST.Reset();
	PRINTF("FlushProvMonthToAccum(%04d/%02d)", dt.year, dt.month);

	const size_t	nPix	= DEM.total_allocated_pix;
	const int		nThr	= CFG.threshold.nCntThresholds;
	const size_t	nTPix	= (size_t)nThr * nPix;

	// nValidM → nValidA に加算（スカラー）========================================================
	AN.prob.nValidA += AN.prob.nValidM;

	// pCountsM → pCountsA に加算（閾値×ピクセル、ANNUAL=1時のみ）================================
	if (AN.prob.pCountsA)
	{
		#pragma omp parallel for schedule(static)
		for (size_t i = 0; i < nTPix; i += 16)
		{
			__m512i		vA		= _mm512_loadu_si512((__m512i *)&AN.prob.pCountsA[i]);
			__m256i		vM		= _mm256_loadu_si256((__m256i *)&AN.prob.pCountsM[i]);
			__m512i		vM32	= _mm512_cvtepu16_epi32(vM);
			_mm512_storeu_si512((__m512i *)&AN.prob.pCountsA[i], _mm512_add_epi32(vA, vM32));
		}
	}

	// 画素別の有効回数 pValidM → pValidA に加算（nAnalProb=3かつANNUAL=1時のみ）=================
	if (AN.prob.pValidM && AN.prob.pValidA)
	{
		#pragma omp parallel for schedule(static)
		for (size_t i = 0; i < nPix; i++)
		{
			AN.prob.pValidA[i] += AN.prob.pValidM[i];
		}
	}

	// nTotalSteps に月次ステップ数を加算
	AN.prob.nTotalSteps += AN.prob.nValidM;

	// 月次バッファリセット=========================================================================
	memset(AN.prob.pCountsM, 0, nTPix * sizeof(uint16_t));
	AN.prob.nValidM = 0;
	if (AN.prob.pValidM)
	{
		memset(AN.prob.pValidM, 0, nPix * sizeof(uint16_t));
	}

	// 事後処理===================================================================================
	PRINTF(" : %.3f msec.\n", crST.msec());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitOutputAfterAreaMask
// [機能]	エリアマスク構築後に必要な DataAnal 依存出力を初期化する
// [引数]	DEM/AMD/AN	: 各データ
//			CFG/RCFG	: 共通解析設定/実行動作設定（AppConfig一括受けを層別に分解、3-2-1）
// [戻値]	なし
// [備考]	InitAllTextOut は cfg 読込後、こちらは BuildAreaMask 後に1回だけ実行する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void InitOutputAfterAreaMask(
	const DataDEM& DEM,
	const DataAMeDAS& AMD,
	DataAnal& AN,
	const ConfigCore& CFG,
	const ConfigRun& RCFG
)
{
	if (AN.area.fgAreaMaskInitialized != 1)
	{
		return;
	}

	InitHourlyStatNC(CFG, RCFG, AN);					// 時別統計NCファイル初期化（DataAnal必要）
	OutputAnalysisSummary(DEM, AMD, AN, CFG, RCFG);		// 解析概要ファイル出力
	AN.area.fgAreaMaskInitialized = 2;					// 再出力防止
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	SetupForMonth（VER.0.4.6.177、Phase7-C1）
// [機能]	月初の AMeDAS ロード + 補間準備 + 月初初期化を一括実行（RunOneMonth の月初処理）
// [引数]	DEM/AN/AMD	: 各データ
//			CFG/RCFG	: 共通解析設定/実行動作設定（AppConfig一括受けを層別に分解、3-2-1）
//			dt				: 対象月の日時
//			init_time_msec	: [out] 初期化所要時間(msec)
// [戻値]	0:成功 / -1:AMeDASロード失敗（呼出側は break）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int SetupForMonth(const DataDEM& DEM, DataAnal& AN, DataAMeDAS& AMD,
						 const ConfigCore& CFG, const ConfigRun& RCFG, const DateTime& dt, double& init_time_msec)
{
	CHsCrono crLoad;
	crLoad.Reset();
	FreeAMeDAS(AMD);
	if (LoadAMeDAS(CFG.path.szAMeDASPath, dt.year, dt.month, DEM, AMD, CFG) < 0)
	{
		PRINTF("LoadAMeDAS failed: %04d/%02d\n", dt.year, dt.month);
		return -1;
	}
	EstimateLapseRateForMonth(DEM, AMD, AN, CFG);
	CHsCrono crBuild;
	crBuild.Reset();
	CalcInterpParams(DEM, AMD, AN.interp, CFG);
	BuildPixelContext(DEM, AMD, AN, CFG);
	PRINTF("BuildPixelContext() : %.3f sec.\n", crBuild.sec());
	// 補間手法別バッファの確保を通常運用でも保証（VER.0.4.6.172、通常運用Barnes2Pass/TPS対応）。
	// BuildPixelContext(BuildNbrTable)後に呼ぶことで pLandLapse の月初計算と整合する。
	AN.interp.method = INTERP_UNKNOWN;	// 同一手法スキップ回避でChgInterpMethodを確実に実行
	ChgInterpMethod(DEM, AMD, AN, InterpMethodFromInt(CFG.interp.nInterpMethod));
	InitOutputStationTemperature(DEM, AMD, CFG, RCFG);	// 観測点ログ初期化（初回のみ実行）
	BuildAreaMask(DEM, AN, CFG);						// エリアマスク構築（月初1回）
	InitOutputAfterAreaMask(DEM, AMD, AN, CFG, RCFG);	// DataAnal依存の後段出力初期化
	// 当月の HourlyBuf 蓄積上限を更新（VER.0.4.6.171、1-6対応）
	AN.area.nHourlyCapacity = DaysOfMonth(dt.year, dt.month) * 24;
	init_time_msec = crLoad.msec();
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	ResetAnalBuffers
// [機能]	月内処理の前提となる解析バッファを初期化（idx_order / エリア統計バッファ）
// [引数]	AN	: 解析バッファ
//			CFG	: 動作定義
// [戻値]	なし
// [備考]	呼出方針が RunMode で異なる:
//			  MULTI_YEAR   … 月ごとに呼ぶ（月別独立。idx_order を毎月恒等へ戻す）
//			  CONTINUOUS   … 期間先頭で1回だけ呼ぶ（月跨ぎで idx_order を継続＝フロー連続性維持）
//			AN.multi（並列バッチ状態）は step が RunOneMonth 毎に 0 始まりとなるため、
//			RunOneMonth 先頭で別途 Reset する（ここには含めない）。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void ResetAnalBuffers(DataAnal& AN, const ConfigCore& CFG)
{
	// idx_order初期化（時刻スロットのローテーション順を恒等へ）-------------------------------------
	for (int i = 0; i < AN.ring.nShtTempSlots; i++)
	{
		AN.ring.idx_order[i] = i;
	}
	// エリア統計バッファリセット（前回処理の残留データ消去）----------------------------------------
	// 全域（AREA_DEF_MAX）は nAreas==0 でも集計されるため、エリア数によらず無条件でリセットする（P2-4）
	// ※ CFG は現状未参照（シグネチャ互換のため維持）
	memset(AN.area.vAreaStat, 0, sizeof(AreaMonthStat) * OBTAIN_AREA);
	AN.area.nHourlySteps = 0;
	if (AN.area.pHourlyBuf)
	{
		memset(AN.area.pHourlyBuf, 0, (size_t)HOURLY_BUF_MAX * HOURLY_COLS_MAX * sizeof(uint32_t));
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	FinalizeTempStatStep
// [機能]	通常経路の時別直接統計を期間累積し、時別ヒストグラムをクリアする
// [引数]	AN	: 解析バッファ。期間累積値と時別ヒストグラムを更新する
//			CFG	: 共通設定。直接統計の集計要否の判定に使用する
// [戻値]	なし
// [備考]	共通出力後に1ステップ1回だけ呼ぶ。Multi有効時は累積済みのため何もしない
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void FinalizeTempStatStep(DataAnal& AN, const ConfigCore& CFG)
{
	if (AN.multi.IsActive())
	{
		return;
	}
	if (NeedStepTempStatAggregation(CFG))
	{
		for (int a = 0; a <= AREA_DEF_MAX; a++)
		{
			if (AN.stats.nTempCnt[a] > 0)
			{
				if (AN.stats.fTempMin[a] < AN.stats.fTempMinDay[a])
				{
					AN.stats.fTempMinDay[a] = AN.stats.fTempMin[a];
				}
				if (AN.stats.fTempMax[a] > AN.stats.fTempMaxDay[a])
				{
					AN.stats.fTempMaxDay[a] = AN.stats.fTempMax[a];
				}
				AN.stats.dTempSumDay[a] += AN.stats.dTempSum[a];
				AN.stats.nTempCntDay[a] += AN.stats.nTempCnt[a];
				if (AN.stats.fTempMin[a] < AN.stats.fTempMinMth[a])
				{
					AN.stats.fTempMinMth[a] = AN.stats.fTempMin[a];
				}
				if (AN.stats.fTempMax[a] > AN.stats.fTempMaxMth[a])
				{
					AN.stats.fTempMaxMth[a] = AN.stats.fTempMax[a];
				}
				AN.stats.dTempSumMth[a] += AN.stats.dTempSum[a];
				AN.stats.nTempCntMth[a] += AN.stats.nTempCnt[a];
				if (AN.stats.fTempMin[a] < AN.stats.fTempMinAll[a])
				{
					AN.stats.fTempMinAll[a] = AN.stats.fTempMin[a];
				}
				if (AN.stats.fTempMax[a] > AN.stats.fTempMaxAll[a])
				{
					AN.stats.fTempMaxAll[a] = AN.stats.fTempMax[a];
				}
				AN.stats.dTempSumAll[a] += AN.stats.dTempSum[a];
				AN.stats.nTempCntAll[a] += AN.stats.nTempCnt[a];
			}
		}
	}
	if (AN.stats.pTempHistBuf)
	{
		memset(AN.stats.pTempHistBuf, 0, (size_t)OBTAIN_AREA * TEMP_HIST_BINS * sizeof(uint32_t));
	}
	if (AN.stats.pTHistHourBuf)
	{
		memset(AN.stats.pTHistHourBuf, 0, (size_t)OBTAIN_AREA * THIST_BINS * sizeof(uint32_t));
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	ResetTempStatDay
// [機能]	日別ヒストグラムと日別直接統計を初期値に戻す
// [引数]	STATS	: 気温統計。日別領域だけを更新する
// [戻値]	なし
// [備考]	出力設定に依存しない。月別・全期間・時別領域は変更しない
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void ResetTempStatDay(TempStats& STATS)
{
	if (STATS.pTHistDayBuf)
	{
		memset(STATS.pTHistDayBuf, 0, (size_t)OBTAIN_AREA * THIST_BINS * sizeof(uint64_t));
	}
	for (int a = 0; a < OBTAIN_AREA; a++)
	{
		STATS.fTempMinDay[a]	= FLT_MAX;
		STATS.fTempMaxDay[a]	= -FLT_MAX;
		STATS.dTempSumDay[a]	= 0.0;
		STATS.nTempCntDay[a]	= 0;
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	ResetTempStatMonth
// [機能]	月別ヒストグラムと月別直接統計を初期値に戻す
// [引数]	STATS	: 気温統計。月別領域だけを更新する
// [戻値]	なし
// [備考]	出力設定に依存しない。日別・全期間・時別領域は変更しない
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void ResetTempStatMonth(TempStats& STATS)
{
	if (STATS.pTHistMthBuf)
	{
		memset(STATS.pTHistMthBuf, 0, (size_t)OBTAIN_AREA * THIST_BINS * sizeof(uint64_t));
	}
	for (int a = 0; a < OBTAIN_AREA; a++)
	{
		STATS.fTempMinMth[a]	= FLT_MAX;
		STATS.fTempMaxMth[a]	= -FLT_MAX;
		STATS.dTempSumMth[a]	= 0.0;
		STATS.nTempCntMth[a]	= 0;
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	FlushTempStatDay
// [機能]	日別気温ヒストグラムと統計の出力後、日別領域をリセットする
// [引数]	AN	: 解析バッファ。日別領域を出力後にリセットする
//			CFG	: 共通設定。各出力関数に渡す
//			dt	: 出力対象日。翌日の日時ではなく、集計を終了する日を指定する
// [戻値]	なし
// [備考]	出力可否は各出力関数が判断する。出力OFFや空データでもリセットする
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void FlushTempStatDay(DataAnal& AN, const ConfigCore& CFG, const DateTime& dt)
{
	OutputTempHistDay(AN, CFG, dt);
	OutputTempStatDay(AN, CFG, dt);
	ResetTempStatDay(AN.stats);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	FlushMonthAreaThreshold
// [機能]	月末/期間末のエリア閾値統計を出力する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void FlushMonthAreaThreshold(DataAnal& AN, const ConfigCore& CFG, const DateTime& dtMonth)
{
	// nAreas==0 でも全域（AREA_DEF_MAX）の閾値統計は集計されるため、ここでは絞り込まない。
	// 出力可否は各 OutputThrStat* の実行チェックに委ねる（P2-4、全域のみ出力対応・呼出先判定規約）
	OutputThrStatMonth(AN, CFG, dtMonth);
	OutputThrStatHour(AN, CFG);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	FlushMonthTemperature
// [機能]	月末/期間末の気温日別・月別統計を出力する
// [引数]	AN		: 解析バッファ
//			CFG		: 共通設定
//			dtMonth	: 出力対象月
//			dtPrev	: 最後に処理した日時
// [戻値]	なし
// [備考]	最終日の出力と日リセット後、月出力と月リセットを行う。全期間領域は保持する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void FlushMonthTemperature(DataAnal& AN, const ConfigCore& CFG, const DateTime& dtMonth, const DateTime& dtPrev)
{
	FlushTempStatDay(AN, CFG, dtPrev);
	OutputTempHistMth(AN, CFG, dtMonth);
	OutputTempStatMth(AN, CFG, dtMonth);
	ResetTempStatMonth(AN.stats);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	FlushMonthProbability
// [機能]	月末/期間末の確率マップ月別統計・テキスト・画像出力を行う
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void FlushMonthProbability(const DataDEM& DEM, DataAnal& AN, const ConfigCore& CFG,
	const DateTime& dtMonth, ProbImageMode nProbImageMode)
{
	if (!AN.prob.pCountsM)
	{
		return;
	}

	CalcProbMonthStat(DEM, AN, CFG, PROB_SCOPE_MONTHLY, PROB_DIR_LO);
	OutputProbText(DEM, AN, CFG, dtMonth, PROB_DIR_LO);
	if (CFG.anal.nAnalProb == 3)
	{
		CalcProbMonthStat(DEM, AN, CFG, PROB_SCOPE_MONTHLY, PROB_DIR_HI);
		OutputProbText(DEM, AN, CFG, dtMonth, PROB_DIR_HI);
	}

	// 月別確率マップ画像（MULTI_YEAR のみ。CONTINUOUS は期間動作のため出力しない＝意図的差）
	if (nProbImageMode == PROB_IMAGE_OUTPUT)
	{
		OutputProbImage(DEM, AN, CFG, dtMonth);
	}
	FlushProvMonthToAccum(DEM, AN, CFG, dtMonth);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	FlushMonth
// [機能]	月末/期間末の統計・確率出力を一括実行
// [引数]	DEM				: 確率マップ月別処理に使用するDEM
//			AN				: 月末出力・リセット・全期間累積を行う解析バッファ
//			CFG				: 各出力の有効条件と解析条件
//			dtMonth			: 集計対象の年月
//			dtPrev			: 最終処理ステップ日時（日別統計用）
//			nProbImageMode	: 月別確率マップ画像の出力有無（MULTI_YEAR=PROB_IMAGE_OUTPUT / CONTINUOUS=PROB_IMAGE_SKIP）
// [戻値]	0:段階4対象NetCDFのflush成功、-1:一つ以上失敗
// [備考]	順序制約: Hist→Stat→Resetの順で出力し、全期間領域は保持する。
//			各 Output*/Calc* は関数先頭で実行判定するため無条件呼出でよい（nAreas/pCountsM 等は関数側判定）。
//			戻値へ反映するのはFlushAllTextOutが扱う5つのNetCDFだけ。時別ヒストグラムの書出しは別スレッドで行い、
//			その失敗は次のFlushAllTextOut（翌月、または走行の最後）で報告する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int FlushMonth(const DataDEM& DEM, DataAnal& AN, const ConfigCore& CFG,
	const DateTime& dtMonth, const DateTime& dtPrev, ProbImageMode nProbImageMode)
{
	FlushMonthAreaThreshold(AN, CFG, dtMonth);
	FlushMonthTemperature(AN, CFG, dtMonth, dtPrev);
	FlushMonthProbability(DEM, AN, CFG, dtMonth, nProbImageMode);
	g_TML.Flush();
	return FlushAllTextOut(NC_HIST_FLUSH_ASYNC);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// BuildPixelContext は VER.0.4.6.175 で Interpolation.cpp へ移動（Phase7-A、補間準備の責務集約）

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	PrepareEvalModeData
// [機能]	評価系RunMode共通の AMeDASロード + idx_order初期化 + 近傍表構築
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int PrepareEvalModeData(const DataDEM& DEM, DataAnal& AN, DataAMeDAS& AMD,
						const ConfigCore& CFG, const DateTime& dt)
{
	FreeAMeDAS(AMD);
	if (LoadAMeDAS(CFG.path.szAMeDASPath, dt.year, dt.month, DEM, AMD, CFG) < 0)
	{
		PRINTF("LoadAMeDAS failed\n");
		return -1;
	}
	EstimateLapseRateForMonth(DEM, AMD, AN, CFG);

	for (int i = 0; i < AN.ring.nShtTempSlots; i++)
	{
		AN.ring.idx_order[i] = i;
	}

	CHsCrono crST;
	crST.Reset();
	CalcInterpParams(DEM, AMD, AN.interp, CFG);
	BuildNbrTable(DEM, AMD, AN, CFG);
	PRINTF("BuildNbrTable: %.3f sec.\n", crST.sec());

	// INI由来の正本は CFG.interp。AN.interp は補間計算用の実効値・キャッシュとして月初処理後に同期する。
	// 評価・探索モードで AN.interp を一時上書きする場合は、呼出側で save/restore する。
	AN.interp.coast_L			= CFG.interp.fCoastL;
	AN.interp.idw_power			= CFG.interp.fIdwPower;
	AN.interp.rbf_sigma			= CFG.interp.fRbfSigma;
	AN.interp.barnes_kappa_fac	= CFG.interp.fBarnesKappaFac;
	AN.interp.barnes_gamma		= CFG.interp.fBarnesGamma;
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CollectValidEvalStations
// [機能]	評価対象として使える観測点を抽出
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int CollectValidEvalStations(const DataDEM& DEM, const DataAMeDAS& AMD, std::vector<EvalStation>& stations)
{
	stations.clear();
	stations.reserve(AMD.count);
	for (int si = 0; si < AMD.count; si++)
	{
		const int	px	= AMD.pixX[si];
		const int	py	= AMD.pixY[si];
		if (px < 0 || px >= DEM.nWidth || py < 0 || py >= DEM.nHeight)
		{
			continue;
		}
		const size_t fullIdx = (size_t)py * DEM.nAlignedWidth + px;
		if (!DEM.pSeaMask[fullIdx] || isnan(AMD.fTemps[si]))
		{
			continue;
		}
		stations.push_back({ si, AMD.fTemps[si], px, py, fullIdx });
	}

	const int nSt = (int)stations.size();
	PRINTF("Valid stations: %d\n", nSt);
	return nSt;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	End of Code
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
