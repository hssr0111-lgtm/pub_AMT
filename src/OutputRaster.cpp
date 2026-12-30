//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	装置		:	AMT(Advanced Mesh Temperature）解析システム
//	ファイル名	:	OutputRaster.cpp
//	目的		:	GeoTIFF/GPKG/GRD系出力関数
//	作成		:	2026/06/14	Codex（P2-5）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#include <immintrin.h>
#include <omp.h>
#include <gdal_priv.h>
#include "gdal_priv.h"
#include "ogrsf_frmts.h"
#include "cpl_conv.h"
#include "cpl_string.h"

#pragma warning(disable : 4996)
#pragma clang diagnostic ignored "-Wunused-value"

#include "HsCommon.h"
#include "TMD.h"
#include "AMTCore.h"
#include "WriteGeoTIFF.h"
#include "WriteGRD.h"

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的	:	Output.cpp からラスタ・バイナリ出力系を分離（P2-5）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	OutputBoundMaskGeoTIFF
// [機能]	気温境界面マスクをuint8 GeoTIFFで出力する
//			mBoundPacked[idx_order[0]] の各bitを閾値別に展開：境界=1、非境界=0、海=255（NoData）
// [引数]	DEM  : DEMデータ
//			AN   : DataAnal（mBoundPacked/idx_order/nThresholds参照）
//			CFG  : ConfigCore（nOutGeoTIFF_Cont/szResultPath/szFileKey参照）
//			dt   : 現在日時（ファイル名・パス生成に使用）
// [戻値]	なし
// [備考]	CFG.geotiff.nOutGeoTIFF_Cont == 0 の場合は何もしない
//			出力先: BoundMask\%+03dC\%02d\KEY_bound_mask_YYYYMM_DD_HH_%+03dC.tif
//			NoData=255（海・無効）、有効陸地：境界=1、非境界=0
// [作成]	2026/04/05
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void OutputBoundMaskGeoTIFF(const DataDEM& DEM, const DataAnal& AN,
							const ConfigCore& CFG, const DateTime& dt)
{
	// 実行チェック=================================================================================
	if (CFG.geotiff.nOutGeoTIFF_Cont <= 0)		{	return;		}
	if (!AN.ring.mBoundPacked[0])				{	return;		}

	// 実装本体=====================================================================================
	CHsCrono crST;
	crST.Reset();

	const uint16_t*	pPacked	= AN.ring.mBoundPacked[GetCurrentTempSlot(AN)];
	const size_t	nPix	= DEM.total_allocated_pix;
	const int		nThr	= CFG.threshold.nCntThresholds;

	// uint8作業バッファ確保
	uint8_t* pBuf = (uint8_t*)_mm_malloc(nPix * sizeof(uint8_t), 64);
	if (!pBuf)
	{
		PRINTF("OutputBoundMaskGeoTIFF: malloc failed\n");
		return;
	}

	for (int c = 0; c < nThr; c++)
	{
		const int thr = (int)CFG.threshold.nvThresholds[c];

		// mBoundPackedのbit c を展開：境界=1、非境界=0、海=255
		#pragma omp parallel for schedule(static)
		for (size_t i = 0; i < nPix; i++)
		{
			if (!DEM.pSeaMask[i])
			{
				pBuf[i] = 255;		// NoData
			}
			else
			{
				pBuf[i] = (pPacked[i] >> c) & 1;	// 0 or 1
			}
		}

		// ディレクトリ生成・ファイル名決定
		CHsString strPath, strFile, strSub;
		strSub.Format("BoundMaskGeoTIFF" HS_SEP "%+03dC" HS_SEP "%02d", thr, dt.month);
		strPath = MakeSubDir(CFG, strSub
			.GetBuffer());
		strFile.Format("%s" HS_SEP "%s_bound_mask_%04d%02d_%02d_%02d_%+03dC.tif",
			strPath.GetBuffer(), CFG.path.szFileKey,
			dt.year, dt.month, dt.day, dt.hour, thr);

		// WriteTIFF_UInt8で出力（NoData=255）
		if (WriteTIFF_UInt8(strFile, DEM, pBuf, 255) < 0)
		{
			PRINTF("OutputBoundMaskGeoTIFF: failed %s\n", strFile.GetBuffer());
		}
	}
	_mm_free(pBuf);

	// 事後処理=====================================================================================
	g_TML.SetData(PROC_TM_Centroid, crST.msec());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	OutputTempGeoTIFF
// [機能]	気温結果をGeoTIFFに保存する
// [引数]	DEM 	: 空間参照情報
//			AN		: 解析情報（mShtTemp, idx_orderを参照）
//			CFG		: 共通解析条件設定（ConfigCore）
//			dt		: 出力対象時刻
//			nShtSlot: 出力対象の mShtTemp スロット
// [戻値]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void OutputTempGeoTIFF(const DataDEM& DEM, const DataAnal& AN, const ConfigCore& CFG, const DateTime& dt, int nShtSlot)
{
	// 条件チェック=================================================================================
	if (CFG.geotiff.nOutGeoTIFF_Temp < 1)
	{
		return;
	}
	if (nShtSlot < 0 || nShtSlot >= AN.ring.nShtTempSlots || AN.ring.mShtTemp[nShtSlot] == nullptr)
	{
		return;
	}
	// 実装本体=====================================================================================
	CHsCrono crST;
	CHsString	strPath, strFileName;

	// 気温（short）--------------------------------------------------------------------------------
	crST.Reset();
	strPath = MakeYearDir(CFG, "TemperatureGeoTIFF", dt.year);
	strFileName.Format("%s" HS_SEP "%s_Temperature_%04d%02d%02d_%02d.tif",
							strPath.GetBuffer(), CFG.path.szFileKey,
							dt.year, dt.month, dt.day, dt.hour);
	WriteTIFF_Int16_Thinned(strFileName, DEM, AN.ring.mShtTemp[nShtSlot], CFG.geotiff.nCfgGeoTIFF_ThinningXY);
	g_TML.SetData(PROC_TM_TemperatureGeoTIFF, crST.msec());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	OutputFlowGeoTIFF
// [機能]	ベクトル解析結果（FlowU/V/Diverg/Vorticity）をGeoTIFFに保存する
// [引数]	DEM/AN/FL/CFG(ConfigCore)/dt（基準時刻 t0=idx_order[1]）
// [戻値]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void OutputFlowGeoTIFF(const DataDEM& DEM, const DataAnal& AN, const DataFlow& FL, const ConfigCore& CFG, const DateTime& dt)
{
	// 条件チェック=================================================================================
	if (CFG.geotiff.nOutGeoTIFF_Flow < 1 || FL.pFlowU == nullptr || FL.pFlowV == nullptr)
	{
		return;
	}
	// 実装本体=====================================================================================
	CHsCrono crST;
	CHsString	strPath, strFileName;

	// FlowU----------------------------------------------------------------------------------------
	crST.Reset();
	strPath = MakeYearDir(CFG, "FlowUGeoTIFF", dt.year);
	strFileName.Format("%s" HS_SEP "%s_FlowU_%04d%02d%02d_%02d.tif",
							strPath.GetBuffer(), CFG.path.szFileKey,
							dt.year, dt.month, dt.day, dt.hour);
	WriteTIFF_Float_Thinned(strFileName, DEM, FL.pFlowU, CFG.geotiff.nCfgGeoTIFF_ThinningXY);
	g_TML.SetData(PROC_TM_FlowUGeoTIFF, crST.msec());

	// FlowV----------------------------------------------------------------------------------------
	crST.Reset();
	strPath = MakeYearDir(CFG, "FlowVGeoTIFF", dt.year);
	strFileName.Format("%s" HS_SEP "%s_FlowV_%04d%02d%02d_%02d.tif",
							strPath.GetBuffer(), CFG.path.szFileKey,
							dt.year, dt.month, dt.day, dt.hour);
	WriteTIFF_Float_Thinned(strFileName, DEM, FL.pFlowV, CFG.geotiff.nCfgGeoTIFF_ThinningXY);
	g_TML.SetData(PROC_TM_FlowVGeoTIFF, crST.msec());

	// Diverg---------------------------------------------------------------------------------------
	crST.Reset();
	strPath = MakeYearDir(CFG, "DivergGeoTIFF", dt.year);
	strFileName.Format("%s" HS_SEP "%s_Diverg_%04d%02d%02d_%02d.tif",
							strPath.GetBuffer(), CFG.path.szFileKey,
							dt.year, dt.month, dt.day, dt.hour);
	WriteTIFF_Float_Thinned(strFileName, DEM, FL.pDiverg, CFG.geotiff.nCfgGeoTIFF_ThinningXY);
	g_TML.SetData(PROC_TM_DivergGeoTIFF, crST.msec());

	// Vorticity------------------------------------------------------------------------------------
	crST.Reset();
	strPath = MakeYearDir(CFG, "VorticityGeoTIFF", dt.year);
	strFileName.Format("%s" HS_SEP "%s_Vorticity_%04d%02d%02d_%02d.tif",
							strPath.GetBuffer(), CFG.path.szFileKey,
							dt.year, dt.month, dt.day, dt.hour);
	WriteTIFF_Float_Thinned(strFileName, DEM, FL.pVorticity, CFG.geotiff.nCfgGeoTIFF_ThinningXY);
	g_TML.SetData(PROC_TM_VorticityGeoTIFF, crST.msec());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	OutputFlowGPKG
// [機能]	オプティカルフローの結果をGeoPackage(GPKG)に保存する
// [引数]	DEM/AN/FL/CFG(ConfigCore)/dt（基準時刻 t0=idx_order[1]）
// [戻値]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void OutputFlowGPKG(const DataDEM& DEM, const DataAnal& AN, const DataFlow& FL, const ConfigCore& CFG, const DateTime& dt)
{
	// 条件チェック=================================================================================
	if (CFG.gpkg.nOutGPKG_Flow < 1)				{	return;		}
	if (FL.pFlowU == nullptr)				{	return;		}
	if (FL.pFlowV == nullptr)				{	return;		}

	// 実装本体=====================================================================================
	CHsCrono		crST;
	CHsString	strPath, strFileName;

	// ファイル名設定===============================================================================
	strPath = MakeYearDir(CFG, "Vector", dt.year);

	// Vector=======================================================================================
	crST.Reset();
	strFileName.Format("%s" HS_SEP "%s_Vector_%04d%02d%02d_%02d.gpkg",
							strPath.GetBuffer(), CFG.path.szFileKey,
							dt.year, dt.month, dt.day, dt.hour);
	WriteVector_GeoPackage(strFileName, DEM, FL, dt, CFG.gpkg.nCfgGPKG_ThinningXY);
	g_TML.SetData(PROC_TM_VectorGPKG, crST.msec());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	OutputAnalyzeBinary
// [機能]	結果を専用バイナリファイル(GRD)に保存する
//			出力チャンネルはCFG.grd.szGrdChTags[]で指定（タグ名配列）、WriteGRDにそのまま渡す
// [引数]	DEM/AN/FL/CFG(ConfigCore)/dtWr（ファイル名に設定する時刻）
// [戻値]	なし
// [作成]	2026/03/20	渡辺　裕朗
// [修正]	2026/03/22	タグ指定方式に変更・BOUND追記処理廃止
//			2026/03/26	ベクトル解析未完了条件追加
//			2026/05/21	引数を AppConfig→ConfigCore に変更し amt.cpp から移動（Phase7-A）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void OutputAnalyzeBinary(const DataDEM& DEM, const DataAnal& AN, const DataFlow& FL, const ConfigCore& CFG, const DateTime& dtWr)
{
	// 条件チェック=================================================================================
	if (CFG.grd.nOutGRD < 1)			{	return;		}

	// 実装本体=====================================================================================
	CHsCrono		crST;
	crST.Reset();		// 計測開始（PROC_TM_OutputAnalyzeBinaryに使用）
	CHsString	strPath, strFileName;

	// ファイル名設定===============================================================================
	strPath = MakeYearDir(CFG,
			(CFG.anal.nAnalOptFlow > 0 ? "BIN_DATA" : "BIN_TEMP"), dtWr.year);
	strFileName.Format("%s" HS_SEP "%s_%04d%02d%02d.tva",
							 strPath.GetBuffer(),
							 CFG.path.szFileKey,
							 dtWr.year, dtWr.month, dtWr.day);

	// 出力（タグ列の構築・mode導出は WriteGRD 内部で CFG から実施、VER.0.4.6.413）=================
	if (WriteGRD(strFileName, DEM, AN, FL, dtWr, CFG))
	{
		PRINTF("OutputAnalyzeBinary: WriteGRD failed %s\n", strFileName.GetBuffer());
	}
	g_TML.SetData(PROC_TM_OutputAnalyzeBinary, crST.msec());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的	:	End of OutputRaster.cpp
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
