#pragma once
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	装置		:	AMT(Advanced Mesh Temperature）解析システム
//	ファイル名	:	WriteGeoTIFF.h
//	目的		:	GeoTIFF出力
//	修正		:	2026/03/21	渡辺　裕朗
//					全関数にSetProjection追加、座標系をJGD2011(EPSG:6668)に統一
//	備考		:	GDALAllRegister()実行済前提
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#include <gdal_priv.h>
#include <ogr_spatialref.h>
#include <cpl_conv.h>
#include <immintrin.h>
#include <math.h>

#pragma warning(disable:4996)

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	_SetSRS_JGD2011（内部関数）
// [機能]	JGD2011(EPSG:6668)のWKTをDatasetにセットする
// [引数]	poDS	: 対象GDALDataset
// [戻値]	なし
// [備考]	QGIS4のラスタ演算機は同一SRSを要求するため全出力を統一する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void _SetSRS_JGD2011(GDALDataset* poDS)
{
	OGRSpatialReference	oSRS;
	oSRS.importFromEPSG(6668);		// JGD2011 地理座標系
	char*	pszWKT		= nullptr;
	oSRS.exportToWkt(&pszWKT);
	poDS->SetProjection(pszWKT);
	CPLFree(pszWKT);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	_MakeTiffOptionsFloatSmall（内部関数）
// [機能]	共通圧縮オプション作成（float、小サイズ：DEFLATE+PREDICTOR=2、非タイル）
// [引数]	なし
// [戻値]	GDAL作成オプション文字列リスト（呼出側でCSLDestroy）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static char** _MakeTiffOptionsFloatSmall()
{
	char** opts = nullptr;
	opts = CSLSetNameValue(opts, "COMPRESS",  "DEFLATE");
	opts = CSLSetNameValue(opts, "PREDICTOR",  "2");
	opts = CSLSetNameValue(opts, "TILED",     "NO");
	opts = CSLSetNameValue(opts, "NUM_THREADS", "ALL_CPUS");		// 圧縮を並列化
	return opts;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	_MakeTiffOptionsIntSmall（内部関数）
// [機能]	共通圧縮オプション作成（int16、小サイズ：DEFLATE+PREDICTOR=2、非タイル）
// [引数]	なし
// [戻値]	GDAL作成オプション文字列リスト（呼出側でCSLDestroy）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static char** _MakeTiffOptionsIntSmall()
{
	char** opts = nullptr;
	opts = CSLSetNameValue(opts, "COMPRESS",  "DEFLATE");
//@HW2026/03/29		opts = CSLSetNameValue(opts, "COMPRESS",   "ZSTD");
//@HW2026/03/29		opts = CSLSetNameValue(opts, "ZSTD_LEVEL", "9");
	opts = CSLSetNameValue(opts, "PREDICTOR",  "2");
	opts = CSLSetNameValue(opts, "TILED",     "NO");
	opts = CSLSetNameValue(opts, "NUM_THREADS", "ALL_CPUS");		// 圧縮を並列化
	return opts;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	_MakeTiffOptionsFloatBig（内部関数）
// [機能]	共通圧縮オプション作成（float、大サイズ：DEFLATE+PREDICTOR=2、タイル）
// [引数]	nBlockSize	: タイルブロックサイズ（デフォルト256）
// [戻値]	GDAL作成オプション文字列リスト（呼出側でCSLDestroy）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static char** _MakeTiffOptionsFloatBig(int nBlockSize = 256)
{
	char** opts = nullptr;
	opts = CSLSetNameValue(opts, "COMPRESS",  "DEFLATE");
	opts = CSLSetNameValue(opts, "PREDICTOR",  "2");
	opts = CSLSetNameValue(opts, "TILED",     "YES");
	opts = CSLSetNameValue(opts, "NUM_THREADS", "ALL_CPUS");		// 圧縮を並列化
	char buf[16];
	sprintf(buf, "%d", nBlockSize);
	opts = CSLSetNameValue(opts, "BLOCKXSIZE", buf);
	opts = CSLSetNameValue(opts, "BLOCKYSIZE", buf);
	return opts;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	_MakeTiffOptionsIntBig（内部関数）
// [機能]	共通圧縮オプション作成（int16、大サイズ：DEFLATE+PREDICTOR=2、タイル）
// [引数]	nBlockSize	: タイルブロックサイズ（デフォルト256）
// [戻値]	GDAL作成オプション文字列リスト（呼出側でCSLDestroy）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static char** _MakeTiffOptionsIntBig(int nBlockSize = 256)
{
	char** opts = nullptr;
	opts = CSLSetNameValue(opts, "COMPRESS",  "DEFLATE");
	opts = CSLSetNameValue(opts, "PREDICTOR",  "2");
//@HW2026/03/29		opts = CSLSetNameValue(opts, "COMPRESS",   "ZSTD");
//@HW2026/03/29		opts = CSLSetNameValue(opts, "ZSTD_LEVEL", "9");
	opts = CSLSetNameValue(opts, "TILED",     "YES");
	opts = CSLSetNameValue(opts, "NUM_THREADS", "ALL_CPUS");		// 圧縮を並列化
	char buf[16];
	sprintf(buf, "%d", nBlockSize);
	opts = CSLSetNameValue(opts, "BLOCKXSIZE", buf);
	opts = CSLSetNameValue(opts, "BLOCKYSIZE", buf);
	return opts;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	_MakeTiffOptions（内部関数）
// [機能]	DEMサイズ・データ型に応じてGeoTIFF圧縮オプションを選択（小:非タイル/大:タイル）
// [引数]	DEM			: DEM情報（幅高でSmall/Big判定）
//			mode		: 0=float / 1=int16
//			nBlockSize	: タイルブロックサイズ（デフォルト256、大サイズ時のみ使用）
// [戻値]	GDAL作成オプション文字列リスト（呼出側でCSLDestroy）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static char** _MakeTiffOptions(const DataDEM& DEM, int mode, int nBlockSize = 256)
{
	if (DEM.nWidth <3000 && DEM.nHeight < 3000)
	{
		if (mode < 1)		// float
		{
			return _MakeTiffOptionsFloatSmall();
		}
		else				// int16
		{
			return _MakeTiffOptionsIntSmall();
		}
	}
	else
	{
		if (mode < 1)		// float
		{
			return _MakeTiffOptionsFloatBig(nBlockSize);
		}
		else				// int16
		{
			return _MakeTiffOptionsIntBig(nBlockSize);
		}
	}
	return NULL;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	WriteTIFF_Float
// [機能]	floatの情報をGeoTIFFに出力する
// [引数]	pszPath : 出力先ファイル名
//			DEM		: DEM情報
//			pData	: 出力データ（nAlignedWidth×nHeight）
//			nNoData	: 無効値
// [戻値]	0:成功 -1:失敗
// [備考]	なし
// [作成]	2026/03/20	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int WriteTIFF_Float(const char* pszPath, const DataDEM& DEM, float* pData,float nNoData = -9999.0)
{
	GDALDriver*		poDriver	= GetGDALDriverManager()->GetDriverByName("GTiff");
	if (!poDriver)
	{
		return -1;
	}
	char**			opts		= _MakeTiffOptions(DEM, 0);
	GDALDataset*	poDS		= poDriver->Create(pszPath, DEM.nWidth, DEM.nHeight, 1, GDT_Float32, opts);
	CSLDestroy(opts);
	if (!poDS)
	{
		return -1;
	}

	double	gt[6] = { DEM.dLonOrigin, DEM.dResX, 0, DEM.dLatOrigin, 0, DEM.dResY };
	poDS->SetGeoTransform(gt);
	_SetSRS_JGD2011(poDS);

	GDALRasterBand*	poBand		= poDS->GetRasterBand(1);
	poBand->SetNoDataValue(nNoData);
	CPLErr			err			= poBand->RasterIO(GF_Write, 0, 0, DEM.nWidth, DEM.nHeight,
									pData, DEM.nWidth, DEM.nHeight, GDT_Float32,
									sizeof(float), sizeof(float) * DEM.nAlignedWidth);
	GDALClose(poDS);
	return (err == CE_None) ? 0 : -1;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	WriteTIFF_UInt8
// [機能]	uint8の情報をGeoTIFFに出力する
// [引数]	pszPath : 出力先ファイル名
//			DEM		: DEM情報
//			pData	: 出力データ（nAlignedWidth×nHeight）
//			nNoData	: 無効値
// [戻値]	0:成功 -1:失敗
// [備考]	なし
// [作成]	2026/03/20	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int WriteTIFF_UInt8(const char* pszPath, const DataDEM& DEM, uint8_t* pData,uint8_t nNoData = UINT8_MAX)
{
	GDALDriver*		poDriver	= GetGDALDriverManager()->GetDriverByName("GTiff");
	if (!poDriver)
	{
		return -1;
	}
	char**			opts		= _MakeTiffOptions(DEM, 1);
	GDALDataset*	poDS		= poDriver->Create(pszPath, DEM.nWidth, DEM.nHeight, 1, GDT_Byte, opts);
	CSLDestroy(opts);
	if (!poDS)
	{
		return -1;
	}

	double gt[6] = { DEM.dLonOrigin, DEM.dResX, 0, DEM.dLatOrigin, 0, DEM.dResY };
	poDS->SetGeoTransform(gt);
	_SetSRS_JGD2011(poDS);

	GDALRasterBand*	poBand		= poDS->GetRasterBand(1);
	poBand->SetNoDataValue(UINT8_MAX);
	CPLErr			err			= poBand->RasterIO(GF_Write, 0, 0, DEM.nWidth, DEM.nHeight,
									pData, DEM.nWidth, DEM.nHeight, GDT_Byte,
									sizeof(uint8_t), sizeof(uint8_t) * DEM.nAlignedWidth);
	GDALClose(poDS);
	return (err == CE_None) ? 0 : -1;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	WriteTIFF_Int16
// [機能]	int16の情報をGeoTIFFに出力する
// [引数]	pszPath : 出力先ファイル名
//			DEM		: DEM情報
//			pData	: 出力データ（nAlignedWidth×nHeight）
//			nNoData	: 無効値
// [戻値]	0:成功 -1:失敗
// [備考]	なし
// [作成]	2026/03/20	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int WriteTIFF_Int16(const char* pszPath, const DataDEM& DEM, int16_t* pData,int16_t nNoData = INT16_MIN)
{
	GDALDriver*		poDriver	= GetGDALDriverManager()->GetDriverByName("GTiff");
	if (!poDriver)
	{
		return -1;
	}
	char**			opts		= _MakeTiffOptions(DEM, 1);
//	opts	= CSLSetNameValue(opts, "PREDICTOR", "2");

	GDALDataset*	poDS		= poDriver->Create(pszPath, DEM.nWidth, DEM.nHeight, 1, GDT_Int16, opts);
	CSLDestroy(opts);
	if (!poDS)
	{
		return -1;
	}

	double gt[6] = { DEM.dLonOrigin, DEM.dResX, 0, DEM.dLatOrigin, 0, DEM.dResY };
	poDS->SetGeoTransform(gt);
	_SetSRS_JGD2011(poDS);

	GDALRasterBand*	poBand		= poDS->GetRasterBand(1);
	poBand->SetNoDataValue(nNoData);
	CPLErr			err			= poBand->RasterIO(GF_Write, 0, 0, DEM.nWidth, DEM.nHeight,
									pData, DEM.nWidth, DEM.nHeight, GDT_Int16,
									sizeof(int16_t), sizeof(int16_t) * DEM.nAlignedWidth);
	GDALClose(poDS);
	return (err == CE_None) ? 0 : -1;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	WriteTIFF_Int32
// [機能]	int32の情報をGeoTIFFに出力する
// [引数]	pszPath : 出力先ファイル名
//			DEM		: DEM情報
//			pData	: 出力データ（nAlignedWidth×nHeight）
//			nNoData		: 無効値
// [戻値]	0:成功 -1:失敗
// [備考]	なし
// [作成]	2026/03/20	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int WriteTIFF_Int32(const char* pszPath, const DataDEM& DEM, int32_t* pData,int32_t nNoData = INT32_MIN)
{
	GDALDriver*		poDriver	= GetGDALDriverManager()->GetDriverByName("GTiff");
	if (!poDriver)
	{
		return -1;
	}
	char**			opts		= _MakeTiffOptions(DEM, 1);
	GDALDataset*	poDS		= poDriver->Create(pszPath, DEM.nWidth, DEM.nHeight, 1, GDT_Int32, opts);
	CSLDestroy(opts);
	if (!poDS)
	{
		return -1;
	}

	double			gt[6] = { DEM.dLonOrigin, DEM.dResX, 0, DEM.dLatOrigin, 0, DEM.dResY };
	poDS->SetGeoTransform(gt);
	_SetSRS_JGD2011(poDS);

	GDALRasterBand*	poBand		= poDS->GetRasterBand(1);
	poBand->SetNoDataValue(nNoData);
	CPLErr			err			= poBand->RasterIO(GF_Write, 0, 0, DEM.nWidth, DEM.nHeight,
									pData, DEM.nWidth, DEM.nHeight, GDT_Int32,
									sizeof(int32_t), sizeof(int32_t) * DEM.nAlignedWidth);
	GDALClose(poDS);
	return (err == CE_None) ? 0 : -1;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	WriteTIFF_Float_Thinned
// [機能]	floatデータを空間間引きしてGeoTIFFに出力
// [引数]	pszPath 	: 出力先ファイル名
//			DEM			: DEM情報
//			pData		: 出力データ（nAlignedWidth×nHeight）
//			thinning	: 間引きステップ
//			nNoData		: 無効値
// [戻値]	0:成功 -1:失敗
// [備考]	値は間引き元の画素値。出力画素の中心が元画素の中心に一致するよう原点を補正する
// [作成]	2026/03/20	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int WriteTIFF_Float_Thinned(const char* pszPath, const DataDEM& DEM, float* pData, int thinning,float nNoData = -9999.0)
{
	if (thinning <= 1)
	{
		return WriteTIFF_Float(pszPath, DEM, pData);
	}

	const int		outW		= (DEM.nWidth  + thinning - 1) / thinning;
	const int		outH		= (DEM.nHeight + thinning - 1) / thinning;

	GDALDriver*		poDriver	= GetGDALDriverManager()->GetDriverByName("GTiff");
	if (!poDriver)
	{
		return -1;
	}
	char**			opts		= _MakeTiffOptions(DEM, 0);
	GDALDataset*	poDS		= poDriver->Create(pszPath, outW, outH, 1, GDT_Float32, opts);
	CSLDestroy(opts);
	if (!poDS)
	{
		return -1;
	}

	const double	dShift		= 0.5 * (thinning - 1);
	double			gt[6]		= { DEM.dLonOrigin - DEM.dResX * dShift, DEM.dResX * thinning, 0,
									DEM.dLatOrigin - DEM.dResY * dShift, 0, DEM.dResY * thinning };
	poDS->SetGeoTransform(gt);
	_SetSRS_JGD2011(poDS);

	GDALRasterBand*	poBand		= poDS->GetRasterBand(1);
	poBand->SetNoDataValue(nNoData);

	float*			pBuf		= (float*)_mm_malloc((size_t)outW * outH * sizeof(float), 64);
	if (!pBuf)
	{
		GDALClose(poDS);
		return -1;
	}

	for (int oy = 0; oy < outH; oy++)
	{
		int		iy	= oy * thinning;
		for (int ox = 0; ox < outW; ox++)
		{
			int		ix						= ox * thinning;
			pBuf[(size_t)oy * outW + ox]	= pData[(size_t)iy * DEM.nAlignedWidth + ix];
		}
	}

	CPLErr			err		= poBand->RasterIO(GF_Write, 0, 0, outW, outH,
								pBuf, outW, outH, GDT_Float32, sizeof(float), sizeof(float) * outW);
	_mm_free(pBuf);
	GDALClose(poDS);
	return (err == CE_None) ? 0 : -1;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	WriteTIFF_Int16_Thinned
// [機能]	int16データを空間間引きしてGeoTIFFに出力
// [引数]	pszPath 	: 出力先ファイル名
//			DEM			: DEM情報
//			pData		: 出力データ（nAlignedWidth×nHeight）
//			thinning	: 間引きステップ（1以下は間引きなし）
//			nNoData		: 無効値
// [戻値]	0:成功 -1:失敗
// [備考]	位置の扱いは WriteTIFF_Float_Thinned と同じ
// [作成]	2026/12/29	Claude（VER.0.4.8.000）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int WriteTIFF_Int16_Thinned(const char* pszPath, const DataDEM& DEM, int16_t* pData, int thinning, int16_t nNoData = INT16_MIN)
{
	if (thinning <= 1)
	{
		return WriteTIFF_Int16(pszPath, DEM, pData, nNoData);
	}

	// 間引き後のサイズ・位置を持つ空間情報を作り、既存関数で出力する-------------------------------
	const double	dShift	= 0.5 * (thinning - 1);
	DataDEM			DST		= DEM;
	DST.nWidth			= (DEM.nWidth  + thinning - 1) / thinning;
	DST.nHeight			= (DEM.nHeight + thinning - 1) / thinning;
	DST.nAlignedWidth	= DST.nWidth;
	DST.dLonOrigin		= DEM.dLonOrigin - DEM.dResX * dShift;
	DST.dLatOrigin		= DEM.dLatOrigin - DEM.dResY * dShift;
	DST.dResX			= DEM.dResX * thinning;
	DST.dResY			= DEM.dResY * thinning;

	int16_t*		pBuf	= (int16_t*)_mm_malloc((size_t)DST.nWidth * DST.nHeight * sizeof(int16_t), 64);
	if (!pBuf)
	{
		return -1;
	}
	for (int oy = 0; oy < DST.nHeight; oy++)
	{
		const int16_t*	pSrc	= pData + (size_t)oy * thinning * DEM.nAlignedWidth;
		for (int ox = 0; ox < DST.nWidth; ox++)
		{
			pBuf[(size_t)oy * DST.nWidth + ox]	= pSrc[(size_t)ox * thinning];
		}
	}
	const int	nRet	= WriteTIFF_Int16(pszPath, DST, pBuf, nNoData);
	_mm_free(pBuf);
	return nRet;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	sum_block_avx512（内部ヘルパー、WriteTIFF_Vector用）
// [機能]	step×step ブロックの値合計をAVX-512で算出
// [引数]	data			: 元データ配列
//			startX/startY	: ブロック左上座標
//			step			: ブロック1辺
//			fullWidth		: 元データの行幅
// [戻値]	ブロック内合計値
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline float sum_block_avx512(const float* data, int startX, int startY, int step, int fullWidth)
{
	__m512 sum_vec = _mm512_setzero_ps();
	for (int dy = 0; dy < step; dy++)
	{
		const float* row = &data[(startY + dy) * fullWidth + startX];
		int x = 0;
		for (; x <= step - 16; x += 16)
			sum_vec = _mm512_add_ps(sum_vec, _mm512_loadu_ps(&row[x]));
		if (x < step)
		{
			__mmask16 mask = (__mmask16)((1 << (step - x)) - 1);
			sum_vec = _mm512_add_ps(sum_vec, _mm512_maskz_loadu_ps(mask, &row[x]));
		}
	}
	return _mm512_reduce_add_ps(sum_vec);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	WriteTIFF_Vector
// [機能]	フローベクトルを2バンドGeoTIFFとQMLファイルで出力
// [引数]	pszPath : 出力先ファイル名
//			DEM	: DEM情報
//			pData	: 出力データ（nAlignedWidth×nHeight）
// [戻値]	0:成功 -1:失敗
// [備考]	なし
// [作成]	2026/03/20	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int WriteTIFF_Vector(const char* pszPath, const DataDEM& DEM, DataFlow& FL, int step)
{
	// 条件チェック=================================================================================
	if (step <= 0)
	{
		return -1;
	}

	char szTiffPath[2048];
	char szQMLPath[2048];
	sprintf(szTiffPath, "%s.tif", pszPath);
	sprintf(szQMLPath,  "%s.qml", pszPath);

	GDALDriver* poDriver = GetGDALDriverManager()->GetDriverByName("GTiff");
	if (!poDriver) return -1;

	int outW = DEM.nWidth  / step;
	int outH = DEM.nHeight / step;

	char** opts = nullptr;
	opts = CSLSetNameValue(opts, "COMPRESS", "DEFLATE");
	opts = CSLAddNameValue(opts, "ZLEVEL",   "4");
	opts = CSLSetNameValue(opts, "NUM_THREADS", "ALL_CPUS");		// 圧縮を並列化

	GDALDataset* poDS = poDriver->Create(szTiffPath, outW, outH, 2, GDT_Float32, opts);
	CSLDestroy(opts);
	if (!poDS) return -1;

	double gt[6] = { DEM.dLonOrigin, DEM.dResX * step, 0, DEM.dLatOrigin, 0, DEM.dResY * step };
	poDS->SetGeoTransform(gt);
	_SetSRS_JGD2011(poDS);						// ← 追加

	// AVX-512 による平均化
	float* pOutU = (float*)_mm_malloc(sizeof(float) * outW * outH, 64);
	float* pOutV = (float*)_mm_malloc(sizeof(float) * outW * outH, 64);
	float  inv_n2 = 1.0f / (float)(step * step);

	#pragma omp parallel for collapse(2)
	for (int y = 0; y < outH; y++)
	{
		for (int x = 0; x < outW; x++)
		{
			int srcX = x * step;
			int srcY = y * step;
			__m512 sumU = _mm512_setzero_ps();
			__m512 sumV = _mm512_setzero_ps();
			for (int dy = 0; dy < step; dy++)
			{
				size_t offset = (size_t)(srcY + dy) * DEM.nAlignedWidth + srcX;
				const float* pRowU = FL.pFlowU + offset;
				const float* pRowV = FL.pFlowV + offset;
				int k = 0;
				for (; k <= step - 16; k += 16)
				{
					sumU = _mm512_add_ps(sumU, _mm512_loadu_ps(pRowU + k));
					sumV = _mm512_add_ps(sumV, _mm512_loadu_ps(pRowV + k));
				}
				if (k < step)
				{
					__mmask16 mask = (__mmask16)((1 << (step - k)) - 1);
					sumU = _mm512_add_ps(sumU, _mm512_maskz_loadu_ps(mask, pRowU + k));
					sumV = _mm512_add_ps(sumV, _mm512_maskz_loadu_ps(mask, pRowV + k));
				}
			}
			pOutU[y * outW + x] = _mm512_reduce_add_ps(sumU) * inv_n2;
			pOutV[y * outW + x] = _mm512_reduce_add_ps(sumV) * inv_n2;
		}
	}

	for (int b = 1; b <= 2; b++)
	{
		GDALRasterBand* poBand = poDS->GetRasterBand(b);
		poBand->SetNoDataValue(std::nanf(""));
		float* pSrc = (b == 1) ? pOutU : pOutV;
		poBand->RasterIO(GF_Write, 0, 0, outW, outH, pSrc, outW, outH, GDT_Float32, 0, 0);
	}

	GDALRasterBand* poBandU = poDS->GetRasterBand(1);
	poBandU->SetDescription("u");
	poBandU->SetMetadataItem("standard_name", "eastward_velocity");
	poBandU->SetMetadataItem("units", "m s-1");
	poBandU->SetMetadataItem("axis", "X");

	GDALRasterBand* poBandV = poDS->GetRasterBand(2);
	poBandV->SetDescription("v");
	poBandV->SetMetadataItem("standard_name", "northward_velocity");
	poBandV->SetMetadataItem("units", "m s-1");
	poBandV->SetMetadataItem("axis", "Y");

	GDALClose(poDS);
	_mm_free(pOutU);
	_mm_free(pOutV);

	// QMLファイル生成
	FILE* fp = fopen(szQMLPath, "w");
	if (!fp) return -1;
	fprintf(fp,
		"<!DOCTYPE qgis PUBLIC 'http://mrcc.com/qgis.dtd' 'SYSTEM'>\n"
		"<qgis version=\"3.28\" hasScaleBasedVisibilityFlag=\"0\"\n"
		"      styleCategories=\"AllStyleCategories\">\n"
		"  <flags>\n"
		"    <Identifiable>1</Identifiable>\n"
		"    <Removable>1</Removable>\n"
		"    <Searchable>1</Searchable>\n"
		"  </flags>\n"
		"  <pipe>\n"
		"    <provider>\n"
		"      <resampling enabled=\"false\" maxOversampling=\"2\"\n"
		"                  zoomedInResamplingMethod=\"nearestNeighbour\"\n"
		"                  zoomedOutResamplingMethod=\"nearestNeighbour\"/>\n"
		"    </provider>\n"
		"    <rasterrenderer type=\"vectorfield\" opacity=\"1\"\n"
		"                    band=\"0\" alphaBand=\"-1\">\n"
		"      <rasterTransparency/>\n"
		"      <minMaxOrigin>\n"
		"        <limits>None</limits>\n"
		"        <extent>WholeRaster</extent>\n"
		"        <statAccuracy>Estimated</statAccuracy>\n"
		"        <cumulativeCutLower>0.02</cumulativeCutLower>\n"
		"        <cumulativeCutUpper>0.98</cumulativeCutUpper>\n"
		"        <stdDevFactor>2</stdDevFactor>\n"
		"      </minMaxOrigin>\n"
		"      <vectorfield xBand=\"1\" yBand=\"2\"\n"
		"                   scale=\"1000\"\n"
		"                   vectorFieldType=\"CartesianV\"\n"
		"                   angleOrientation=\"Clockwise\"\n"
		"                   angleUnits=\"Degrees\"\n"
		"                   colorRampShader=\"\"/>\n"
		"    </rasterrenderer>\n"
		"    <brightnesscontrast gamma=\"1\" contrast=\"0\" brightness=\"0\"/>\n"
		"    <huesaturation grayscaleMode=\"0\" colorizeBlue=\"128\"\n"
		"                   colorizeOn=\"0\" colorizeRed=\"255\"\n"
		"                   colorizeGreen=\"128\" colorizeStrength=\"100\"\n"
		"                   saturation=\"0\"/>\n"
		"    <rasterresampler maxOversampling=\"2\"/>\n"
		"    <resamplingStage>resamplingFilter</resamplingStage>\n"
		"  </pipe>\n"
		"  <blendMode>0</blendMode>\n"
		"</qgis>\n"
	);
	fclose(fp);
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	WriteVector_GeoPackage
// [機能]	フローベクトルをGeoPackage（点レイヤ）で出力
// [引数]	pszPath : 出力先ファイル名
//			DEM		: DEM情報
//			FL		: フロー解析結果（pFlowU/pFlowV、nAlignedWidth×nHeight）
//			dt		: フローの基準時刻（属性 year/month/day/hour に設定）
//			step	: 空間間引きステップ
// [戻値]	0:成功 -1:失敗
// [備考]	点の座標は画素の中心
// [作成]	2026/03/20	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int WriteVector_GeoPackage(const char* pszPath, const DataDEM& DEM, const DataFlow& FL, const DateTime& dt, int step)
{
	// 条件チェック=================================================================================
	if (step <= 0)
	{
		return -1;
	}

	GDALDriver* poDriver = GetGDALDriverManager()->GetDriverByName("GPKG");
	if (!poDriver) { printf("WriteVector_GeoPackage: GPKG driver not available\n"); return -1; }

	VSIUnlink(pszPath);
	GDALDataset* poDS = poDriver->Create(pszPath, 0, 0, 0, GDT_Unknown, nullptr);
	if (!poDS) { printf("WriteVector_GeoPackage: Create failed\n"); return -1; }

	OGRSpatialReference oSRS;
	oSRS.importFromEPSG(6668);				// ← JGD2011に統一

	OGRLayer* poLayer = poDS->CreateLayer("flow_vector", &oSRS, wkbPoint, nullptr);
	if (!poLayer) { GDALClose(poDS); return -1; }

	{ OGRFieldDefn f("flow_u",  OFTReal);    poLayer->CreateField(&f); }
	{ OGRFieldDefn f("flow_v",  OFTReal);    poLayer->CreateField(&f); }
	{ OGRFieldDefn f("speed",   OFTReal);    poLayer->CreateField(&f); }
	{ OGRFieldDefn f("dir_deg", OFTReal);    poLayer->CreateField(&f); }
	{ OGRFieldDefn f("year",    OFTInteger); poLayer->CreateField(&f); }
	{ OGRFieldDefn f("month",   OFTInteger); poLayer->CreateField(&f); }
	{ OGRFieldDefn f("day",     OFTInteger); poLayer->CreateField(&f); }
	{ OGRFieldDefn f("hour",    OFTInteger); poLayer->CreateField(&f); }

	const int    W    = DEM.nAlignedWidth;
	const double lon0 = DEM.dLonOrigin;
	const double lat0 = DEM.dLatOrigin;
	const double dlon = DEM.dResX;
	const double dlat = DEM.dResY;

	poLayer->StartTransaction();
	for (int y = 0; y < DEM.nHeight; y += step)
	{
		for (int x = 0; x < DEM.nWidth; x += step)
		{
			size_t idx = (size_t)y * W + x;
			if (DEM.pSeaMask[idx] == 0) continue;
			float u = FL.pFlowU[idx];
			float v = FL.pFlowV[idx];
			if (isnan(u) || isnan(v)) continue;

			double lon     = lon0 + (x + 0.5) * dlon;
			double lat     = lat0 + (y + 0.5) * dlat;
			float  speed   = sqrtf(u*u + v*v);
			float  dir_deg = atan2f(u, v) * (180.0f / 3.14159265f);
			if (dir_deg < 0.0f) dir_deg += 360.0f;

			OGRFeature* poFeat = OGRFeature::CreateFeature(poLayer->GetLayerDefn());
			OGRPoint pt(lon, lat);
			poFeat->SetGeometry(&pt);
			poFeat->SetField("flow_u",  (double)u);
			poFeat->SetField("flow_v",  (double)v);
			poFeat->SetField("speed",   (double)speed);
			poFeat->SetField("dir_deg", (double)dir_deg);
			poFeat->SetField("year",    (int)dt.year);
			poFeat->SetField("month",   (int)dt.month);
			poFeat->SetField("day",     (int)dt.day);
			poFeat->SetField("hour",    (int)dt.hour);
			poLayer->CreateFeature(poFeat);
			OGRFeature::DestroyFeature(poFeat);
		}
	}
	poLayer->CommitTransaction();
	GDALClose(poDS);
	return 0;
}
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	End of Code
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
