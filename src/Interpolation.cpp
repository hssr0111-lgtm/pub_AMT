//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	装置		:	AMT(Advanced Mesh Temperature）解析システム
//	ファイル名	:	Interpolation.cpp
//	目的		:	空間補完処理
//	作成		:	2026/03/19	渡辺　裕朗
//=====================================================================================================================
//	修正		:	dummy
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#include <immintrin.h>					// AVX-512
#include <omp.h>						// omp_get_max_threads / omp_get_thread_num
#include <cmath>
#include <gdal_priv.h>
#include "gdal_priv.h"
#include "ogrsf_frmts.h"				// OGR vector output用
#include "cpl_conv.h"
#include "cpl_string.h"

#pragma warning(disable:4996)	// fopen warning停止
#pragma clang diagnostic ignored "-Wunused-value"

#include "HsCommon.h"					// 共通クラス関連
#include "AMTCore.h"					// AMT共通構造体・定数・関数宣言
#include "WriteGRD.h"					// AMeDAS分析における独自バイナリフォーマット

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CalcInterpParams
// [機能]	観測点の実際の配置から barnes_kappa を自動計算し InterpConfig に設定
//			kappa = d_nn² × barnes_kappa_fac（CFG由来、デフォルト2.0、文献値5.052）
//			idw_power / rbf_sigma / barnes_gamma はCFG設定値をそのまま使用（ここでは変更しない）
// [引数]	DEM		: DEMデータ（グリッド中心緯度の経度メートル換算用）
//			DT		: AMeDASデータ（lats/lons設定済み）
//			ITR_CFG		: 書き込み先 InterpConfig（barnes_kappa_facを読み取り、barnes_kappaに書き込む）
//			CFG		: 共通設定（ConfigCore、引数規約統一のため受ける）
// [備考]	計算方法:
//			各観測点の最近傍観測点距離を求め、その平均を d_avg とする。
//			全点総当たりはO(N²)だが N<=2048 なので十分高速。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void CalcInterpParams(const DataDEM& DEM, DataAMeDAS& DT, InterpConfig& ITR_CFG, const ConfigCore& CFG)
{
	const int	nSt 	 = DT.count;
	const float kLatToM  = 111000.0f;
	const float lat_c	 = (float)(DEM.dLatOrigin + DEM.dResY * (DEM.nHeight * 0.5));
	const float kLonToM  = kLatToM * cosf(lat_c * 3.14159265f / 180.0f);

	// 各観測点の最近傍距離を求める（O(N²)、N<=2048なので約4M回）
	double sumNNdist = 0.0;
	int    nValid	 = 0;

	#pragma omp parallel for schedule(dynamic) reduction(+:sumNNdist, nValid)
	for (int i = 0; i < nSt; i++)
	{
		float	minDsq	= FLT_MAX;
		float	pLon	= DT.lons[i];
		float	pLat	= DT.lats[i];

		for (int j = 0; j < nSt; j++)
		{
			if (i == j)
			{
				continue;
			}
			float dx = (DT.lons[j] - pLon) * kLonToM;
			float dy = (DT.lats[j] - pLat) * kLatToM;
			float d2 = dx*dx + dy*dy;
			if (d2 < minDsq)
			{
				minDsq	= d2;
			}
		}

		if (minDsq < FLT_MAX)
		{
			sumNNdist	+= sqrt((double)minDsq);
			nValid++;
		}
	}

	if (nValid < 2)
	{
		PRINTF("CalcInterpParams: insufficient stations\n");
		return;
	}

	// 平均最近傍距離 d_nn [m]
	float d_nn	 = (float)(sumNNdist / nValid);

	// Barnes kappa: kappa = d_nn² × barnes_kappa_fac
	//	 デフォルト2.0が実用的な出発点（文献値は5.052）
	float kappa  = d_nn * d_nn * ITR_CFG.barnes_kappa_fac;

	ITR_CFG.barnes_kappa = kappa;

	PRINTF("CalcInterpParams: d_nn=%.1fm  kappa_fac=%.3f  kappa=%.3e\n",
		d_nn, ITR_CFG.barnes_kappa_fac, kappa);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	BuildNbrTable
// [機能]	近傍点探索・SoAテーブル構築を一括実行
//			PASS1: 全観測点の距離²を計算（AVX-512）
//			PASS2: 半径漸増で終了条件判定（4象限カバー + min_station点）
//			PASS3: 全観測点から距離昇順上位NBR_MAX点を選択
//			PASS4: SoA書き込み（pNbrN/pNbrIdx/pNbrD2/pNbrAltDiff/pLandLapse/pNbrCoastPx/pNbrCoastStn）
// [引数]	DEM	: DEMデータ
//			DT	: AMeDAS観測データ（年月別にロード済み）
//			AN	: 解析バッファ（pNbr*が初期化済み）
//			CFG	: 共通設定（GetLapseRate用の季節/緯度帯/時刻帯設定参照）
// [戻値]	なし
// [備考]	月1回呼び出し。手法共通テーブル（pNbrD2等）のみ構築。
//			pLandLapse（共通高度補正係数）はここで初期値を格納し、時刻帯変更時に更新
//			重み事前計算（pNbrW/pNbrAltW）はBuildWeightTable()で実施
// [作成]	2026/03/31
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void BuildNbrTable(const DataDEM& DEM, DataAMeDAS& DT, DataAnal& AN, const ConfigCore& CFG)
{
	const int	nSt			= DT.count;
	const int	nStAligned	= DT.alignedNum;
	const float kLatToM		= 111000.0f;
	const float lat_c		= (float)(DEM.dLatOrigin + DEM.dResY * (DEM.nHeight * 0.5));
	const float kLonToM		= kLatToM * cosf(lat_c * 3.14159265f / 180.0f);

	memset(AN.nbr.pNbrN, 0, (size_t)AN.nLandCount * sizeof(uint8_t));

	#pragma omp parallel
	{
		float*		dsqLocal   = (float*)_mm_malloc(nStAligned * sizeof(float),   64);
		// nStAligned が 16 倍数前提だが、未整列時の確保不足を防ぐため切上げ
		uint32_t*	quadPacked = (uint32_t*)_mm_malloc(((nStAligned + 15) / 16) * sizeof(uint32_t), 64);
		alignas(64)	float		d2tmp [NBR_MAX];
		alignas(64)	int32_t		idxTmp[NBR_MAX];
		#pragma omp for schedule(dynamic)
		for (int y = 0; y < DEM.nHeight; y++)
		{
			for (int x = 0; x < DEM.nWidth; x++)
			{
				size_t	fullIdx		= (size_t)y * DEM.nAlignedWidth + x;
				if (DEM.pSeaMask[fullIdx] == 0)
				{
					continue;
				}
				int landIdx = AN.pLandIdxMap[fullIdx];
				if (landIdx < 0)
				{
					continue;
				}

				float	px			= (float)(DEM.dLonOrigin + (double)x * DEM.dResX);
				float	py			= (float)(DEM.dLatOrigin + (double)y * DEM.dResY);
				float	hPx			= DEM.pElevation[fullIdx];

				__m512	vPx			= _mm512_set1_ps(px);
				__m512	vPy			= _mm512_set1_ps(py);
				__m512	vLonScale	= _mm512_set1_ps(kLonToM);
				__m512	vLatScale	= _mm512_set1_ps(kLatToM);

				// PASS1: 全観測点の距離²と象限を計算（AVX-512）------------------------------------
				for (int s = 0; s < nStAligned; s += 16)
				{
					__m512	vStX		= _mm512_load_ps(&DT.lons[s]);
					__m512	vStY		= _mm512_load_ps(&DT.lats[s]);
					__m512	vDx			= _mm512_mul_ps(_mm512_sub_ps(vStX, vPx), vLonScale);
					__m512	vDy			= _mm512_mul_ps(_mm512_sub_ps(vStY, vPy), vLatScale);
					__m512	vD2			= _mm512_fmadd_ps(vDx, vDx, _mm512_mul_ps(vDy, vDy));
					_mm512_store_ps(&dsqLocal[s], vD2);

					__mmask16	mX		= _mm512_cmp_ps_mask(vDx, _mm512_setzero_ps(), _CMP_LT_OQ);
					__mmask16	mY		= _mm512_cmp_ps_mask(vDy, _mm512_setzero_ps(), _CMP_LT_OQ);
					quadPacked[s/16]	= ((uint32_t)mY << 16) | (uint32_t)mX;
				}

				// PASS2: 半径漸増で終了条件を判定--------------------------------------------------
				float	R			= AN.pixctx.radius_init;
				bool	satisfied	= false;
				while (R <= AN.pixctx.radius_max)
				{
					float		rSq		= R * R;
					__m512		vRSq	= _mm512_set1_ps(rSq);
					uint8_t		qMask	= 0;
					int			cnt		= 0;
					for (int s = 0; s < nStAligned; s += 16)
					{
						__m512		vD2	= _mm512_load_ps(&dsqLocal[s]);
						__mmask16	mIn	= _mm512_cmp_ps_mask(vD2, vRSq, _CMP_LE_OQ);
						if (mIn == 0)
						{
							continue;
						}
						cnt				+= _mm_popcnt_u32((unsigned int)mIn);
						uint32_t	qp	= quadPacked[s/16];
						uint16_t	mXq	= (uint16_t)(qp & 0xFFFF);
						uint16_t	mYq	= (uint16_t)(qp >> 16);
						if (mIn & (~mXq) & (~mYq))
						{
							qMask |= (1<<0);
						}
						if (mIn &	mXq  & (~mYq))
						{
							qMask |= (1<<1);
						}
						if (mIn & (~mXq) &	 mYq )
						{
							qMask |= (1<<2);
						}
						if (mIn &	mXq  &	 mYq )
						{
							qMask |= (1<<3);
						}
						if (qMask == 0x0F && cnt >= AN.pixctx.min_station)
						{
							break;
						}
					}
					if (cnt >= AN.pixctx.min_station && qMask == 0x0F)
					{
						satisfied = true;
						break;
					}
					if (R >= AN.pixctx.extent_range && cnt >= AN.pixctx.extent_min_station)
					{
						satisfied = true;
						break;
					}
					R += (R < AN.pixctx.extent_range)
							? AN.pixctx.extent_step1
							: AN.pixctx.extent_step2;
				}
				if (!satisfied)
				{
					R = AN.pixctx.radius_max;
				}

				// PASS3: 全観測点から距離昇順上位NBR_MAX点を選択-----------------------------------
				int foundCount = 0;
				for (int s = 0; s < nSt; s++)
				{
					float	d2	= dsqLocal[s];
					if (foundCount < NBR_MAX)
					{
						d2tmp [foundCount]	= d2;
						idxTmp[foundCount]	= s;
						foundCount++;
						if (foundCount == NBR_MAX)
						{
							for (int i = 1; i < NBR_MAX; i++)
							{
								float		kd	= d2tmp [i];
								int32_t		ki	= idxTmp[i];
								int			j	= i - 1;
								while (j >= 0 && d2tmp[j] > kd)
								{
									d2tmp [j+1]		= d2tmp[j];
									idxTmp[j+1]		= idxTmp[j];
									j--;
								}
								d2tmp [j+1]		= kd;
								idxTmp[j+1]		= ki;
							}
						}
					}
					else if (d2 < d2tmp[NBR_MAX-1])
					{
						int		lo	= 0;
						int		hi	= NBR_MAX - 1;
						while (lo < hi)
						{
							int	mid		=(lo+hi)/2;
							if(d2tmp[mid]<=d2)
							{
								lo	= mid+1;
							}
							else
							{
								hi	= mid;
							}
						}
						for (int j = NBR_MAX-2; j >= lo; j--)
						{
							d2tmp [j+1]		= d2tmp[j];
							idxTmp[j+1]		= idxTmp[j];
						}
						d2tmp [lo]	= d2;
						idxTmp[lo]	= s;
					}
				}

				// PASS4: SoAテーブルへ書き込み-----------------------------------------------------
				const int	base			= landIdx * NBR_MAX;
				AN.nbr.pNbrN	  [landIdx]		= (uint8_t)foundCount;
				if (AN.nbr.pLandLapse)	{	AN.nbr.pLandLapse[landIdx] = GetLapseRate(AN, CFG, py, DT.month);	}
				if (AN.nbr.nNbrFloatMode & NBR_MODE_SRC_FLOAT)	{ AN.nbr.pNbrCoastPxF[landIdx] = DEM.pCoastDist[fullIdx]; }
				else										{ AN.nbr.pNbrCoastPx [landIdx] = CoastDistToU16(DEM.pCoastDist[fullIdx]); }
				for (int i = 0; i < foundCount; i++)
				{
					int		stIdx				= idxTmp[i];
					AN.nbr.pNbrIdx	  [base + i]	= (uint16_t)stIdx;
					AN.nbr.pNbrD2	  [base + i]	= d2tmp[i];
					const float	altDiff			= hPx - DT.alts[stIdx];
					if (AN.nbr.nNbrFloatMode & NBR_MODE_SRC_FLOAT)	{ AN.nbr.pNbrAltDiffF[base + i] = altDiff; }
					else										{ AN.nbr.pNbrAltDiff [base + i] = (int16_t)lroundf(altDiff * ALTDIFF_I16_SCALE); }
					int		sx					= DT.pixX[stIdx];
					int		sy					= DT.pixY[stIdx];
					const float	coastStn		=
						(sx >= 0 && sx < DEM.nWidth && sy >= 0 && sy < DEM.nHeight)
						? DEM.pCoastDist[(size_t)sy * DEM.nAlignedWidth + sx]
						: DEM.pCoastDist[fullIdx];	// DEM範囲外は海岸距離不明のため距離差0（補正係数1）とする
					if (AN.nbr.nNbrFloatMode & NBR_MODE_SRC_FLOAT)	{ AN.nbr.pNbrCoastStnF[base + i] = coastStn; }
					else										{ AN.nbr.pNbrCoastStn [base + i] = CoastDistToU16(coastStn); }
				}
				for (int i = foundCount; i < NBR_MAX; i++)
				{
					AN.nbr.pNbrIdx	   [base + i]	= 0;
					AN.nbr.pNbrD2	   [base + i]	= 0.0f;
					if (AN.nbr.nNbrFloatMode & NBR_MODE_SRC_FLOAT)	{ AN.nbr.pNbrAltDiffF [base + i] = 0.0f; AN.nbr.pNbrCoastStnF[base + i] = 0.0f; }
					else										{ AN.nbr.pNbrAltDiff  [base + i] = (int16_t)0; AN.nbr.pNbrCoastStn [base + i] = (uint16_t)0; }
				}
			}
		}
		_mm_free(dsqLocal);
		_mm_free(quadPacked);
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	TempToI16（static inline）
// [機能]	補間気温[℃]を mShtTemp 格納形式（int16、HSS_GRD_FAC_TEMP倍）へ変換する
//			NaN（欠測）は INT16_MIN とし、全補間経路（逐次/並列/Barnes2Pass/TPS）で欠測表現を統一する（P2-1、8-3）
// [引数]	fVal	: 補間気温 [℃]（NaN=欠測）
// [戻値]	int16格納値（欠測=INT16_MIN）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline int16_t TempToI16(float fVal)
{
	return isnan(fVal) ? (int16_t)INT16_MIN : (int16_t)lroundf(fVal * HSS_GRD_FAC_TEMP);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	WriteMissingTempPixel（static inline）
// [機能]	補間欠測ピクセルをfloat面/short面へ明示書込する
// [引数]	pDstTemp	: float気温面（nullptr可）
//			pShtTemp	: int16気温面（nullptr可）
//			fullIdx		: 全ピクセルインデックス
// [戻値]	なし
// [備考]	リングバッファ再利用時に前回値が残ることを防ぐ
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline void WriteMissingTempPixel(float* pDstTemp, int16_t* pShtTemp, size_t fullIdx)
{
	if (pDstTemp)
	{
		pDstTemp[fullIdx] = NAN;
	}
	if (pShtTemp)
	{
		pShtTemp[fullIdx] = (int16_t)INT16_MIN;
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	AddAreaCntBelow（static inline、8-2。P3-1 で CollectPixelStats から共用するため前方へ移動）
// [機能]	1ピクセル分の areaCnt 降順スキャン。閾値リスト昇順前提で、sVal を下回る閾値帯 c の
//			カウンタ pCnt[c] を加算する。sVal>=thr[c] になった時点で以降は全て>=のため break。
// [引数]	pCnt : 加算先カウンタ配列（閾値インデックス c でアクセス、全体は[AREA_DEF_MAX]行/エリアは[ai]行）
//			sVal : 中心ピクセル値（int16、HSS_GRD_FAC_TEMP倍）
//			thr  : 昇順の閾値リスト（AN.ring.nvThresholdsScaled）
//			nThr : 閾値数（CFG.threshold.nCntThresholds）
// [戻値]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline void AddAreaCntBelow(uint32_t* pCnt, int16_t sVal, const int16_t* thr, int nThr)
{
	for (int c = nThr - 1; c >= 0; c--)
	{
		if (sVal >= thr[c])
		{
			break;
		}
		pCnt[c]++;
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [構造体]	TlStat（P3-1、8-2）
// [機能]	スレッドローカル気温統計（min/max/sum/cnt）。逐次（InterpolationMain）・分離
//			（CalcBoundaryMaskAndCollect）・並列（CalcBoundaryMaskAndCollectMulti）の3集計実装で共用する。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	float	fMin;								// 最低気温 [℃]
	float	fMax;								// 最高気温 [℃]
	double	dSum;								// 合計 [℃]
	int		nCnt;								// 有効ピクセル数
} TlStat;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitTlStat（static inline、P3-1）
// [機能]	TlStat配列を初期値（min=FLT_MAX / max=-FLT_MAX / sum=0 / cnt=0）にする
// [引数]	tl	: 対象配列
//			n	: 要素数
// [戻値]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline void InitTlStat(TlStat* tl, int n)
{
	for (int a = 0; a < n; a++)
	{
		tl[a].fMin	= FLT_MAX;
		tl[a].fMax	= -FLT_MAX;
		tl[a].dSum	= 0.0;
		tl[a].nCnt	= 0;
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	MergeTlStatToArrays（static inline、P3-1）
// [機能]	TlStat配列 [0..AREA_DEF_MAX] を min/max/sum/cnt の4配列へマージする。
//			マージ先は AN.stats.fTempMin系（逐次/分離）と Multi Pool（pMultiTemp*Pool + オフセット）の両対応。
// [引数]	pMin/pMax/pSum/pCnt	: マージ先（各[OBTAIN_AREA]）
//			tl					: マージ元 [OBTAIN_AREA]
// [戻値]	なし
// [備考]	排他（omp critical等）は呼出側で確保すること
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline void MergeTlStatToArrays(float* pMin, float* pMax, double* pSum, int* pCnt, const TlStat* tl)
{
	for (int a = 0; a <= AREA_DEF_MAX; a++)
	{
		if (tl[a].nCnt > 0)
		{
			if (tl[a].fMin < pMin[a])	{	pMin[a] = tl[a].fMin;	}
			if (tl[a].fMax > pMax[a])	{	pMax[a] = tl[a].fMax;	}
			pSum[a] += tl[a].dSum;
			pCnt[a] += tl[a].nCnt;
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [構造体]	CollectCtx（P3-1、8-1）
// [機能]	1陸地ピクセル分の集計カーネル（CollectPixelStats）のループ不変コンテキスト。
//			nullptr のバッファは該当集計をスキップする。逐次/分離/並列の3実装で共用し、
//			ヒストグラム・気温統計・面積カウント・確率累積の3重実装を一本化する。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
typedef struct {
	uint32_t*		tlHist;						// スレッドローカル0.1℃ヒスト [(nHstAreas+1)×TEMP_HIST_BINS]。nullptr可
	TlStat*			tlStat;						// スレッドローカル統計 [OBTAIN_AREA]。nullptr可（tlHist有効時のみ参照）
	uint32_t*		tlAreaCnt;					// スレッドローカルareaCnt [OBTAIN_AREA×16]。nullptr可
	int				nHstAreas;					// tlHistのエリア数（全域インデックス = nHstAreas）
	const int16_t*	thrScaled;					// 閾値リスト（AN.ring.nvThresholdsScaled、HSS_GRD_FAC_TEMP倍・昇順）
	int				nThr;						// 有効閾値数
	int				nAnalProb;					// 確率方向（0:なし 1:lo 2:hi[pCountsM兼用] 3:両方）
	uint16_t*		pCountsM;					// 確率カウント面（lo、nAnalProb=2ではhi）。nullptr可
	uint16_t*		pValidM;					// 画素別の有効回数（nAnalProb=3時のみ非nullptr。hi＝有効回数－lo）
} CollectCtx;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CollectPixelStats（static inline、P3-1、8-1）
// [機能]	1陸地ピクセル分のヒストグラム・気温統計・面積カウント・確率累積を行う共通カーネル。
//			InterpolationMain / CalcBoundaryMaskAndCollect / CalcBoundaryMaskAndCollectMulti の
//			3重実装を本カーネルへ集約する（逐次/並列の集計挙動差の構造的防止）。
// [引数]	C			: ループ不変コンテキスト
//			fullIdx		: 全ピクセルインデックス（確率カウント面の行アドレス用）
//			sVal		: int16気温（HSS_GRD_FAC_TEMP倍）。呼出側で INT16_MIN（欠測）を除外して呼ぶこと
//			areaBits	: エリア所属ビットマスク（pAreaMask[fullIdx]、エリアなしは0）
// [戻値]	なし
// [備考]	確率カウント面はピクセル毎に単一スレッドが担当する前提で排他なし（既存実装と同一）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline void CollectPixelStats(const CollectCtx& C, size_t fullIdx, int16_t sVal, uint32_t areaBits)
{
	// ヒストグラム + 気温統計（全域 + エリア別）---------------------------------------------------
	if (C.tlHist)
	{
		const float	fVal	= (float)sVal / HSS_GRD_FAC_TEMP;
		const int	bin		= (int)((fVal - TEMP_HIST_MIN) / TEMP_HIST_RES);
		const int	binC	= (bin < 0) ? 0 : (bin >= TEMP_HIST_BINS ? TEMP_HIST_BINS - 1 : bin);
		C.tlHist[(size_t)C.nHstAreas * TEMP_HIST_BINS + binC]++;
		if (C.tlStat)
		{
			TlStat&	ts	= C.tlStat[AREA_DEF_MAX];
			if (fVal < ts.fMin)	{	ts.fMin = fVal;	}
			if (fVal > ts.fMax)	{	ts.fMax = fVal;	}
			ts.dSum	+= (double)fVal;
			ts.nCnt++;
		}
		uint32_t	ab	= areaBits;
		while (ab)
		{
			const int	ai	= __builtin_ctz(ab);
			if (ai < C.nHstAreas)
			{
				C.tlHist[(size_t)ai * TEMP_HIST_BINS + binC]++;
				if (C.tlStat)
				{
					TlStat&	ts	= C.tlStat[ai];
					if (fVal < ts.fMin)	{	ts.fMin = fVal;	}
					if (fVal > ts.fMax)	{	ts.fMax = fVal;	}
					ts.dSum	+= (double)fVal;
					ts.nCnt++;
				}
			}
			ab &= ab - 1;
		}
	}
	// 面積カウント（T < 閾値、AddAreaCntBelow による降順スキャン）---------------------------------
	if (C.tlAreaCnt)
	{
		AddAreaCntBelow(C.tlAreaCnt + (size_t)AREA_DEF_MAX * THR_DEF_MAX, sVal, C.thrScaled, C.nThr);
		uint32_t	ab	= areaBits;
		while (ab)
		{
			const int	ai	= __builtin_ctz(ab);
			if (ai < AREA_DEF_MAX)
			{
				AddAreaCntBelow(C.tlAreaCnt + (size_t)ai * THR_DEF_MAX, sVal, C.thrScaled, C.nThr);
			}
			ab &= ab - 1;
		}
	}
	// 確率累積（lo: T<閾値 降順+break / hi: T≥閾値 昇順+break。両方の時はloと有効回数だけ数える）-
	if (C.pCountsM)
	{
		if (C.nAnalProb != 2)
		{
			for (int c = C.nThr - 1; c >= 0; c--)
			{
				if (sVal >= C.thrScaled[c])
				{
					break;
				}
				C.pCountsM[fullIdx * C.nThr + c]++;
			}
		}
		else
		{
			for (int c = 0; c < C.nThr; c++)
			{
				if (sVal < C.thrScaled[c])
				{
					break;
				}
				C.pCountsM[fullIdx * C.nThr + c]++;
			}
		}
		if (C.pValidM)
		{
			C.pValidM[fullIdx]++;
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CalcWeight（インライン）
// [機能]	手法別の重みを距離²から計算
// [引数]	method	: INTERP_*	/  d2: 距離²[m²]  /  cfg: InterpConfig
// [戻値]	重み値（0以上）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline float CalcWeight(InterpMethod method, float d2, const InterpConfig& cfg)
{
	switch (method)
	{
	case INTERP_IDW:		return 1.0f / (d2 + EPS_D2);
	case INTERP_SHEPARD:	return powf(SHEPARD_D2_SCALE / (d2 + EPS_D2), cfg.idw_power * 0.5f);
	case INTERP_RBF_GAUSS:	return expf(-d2 / (2.0f * cfg.rbf_sigma * cfg.rbf_sigma));
	case INTERP_BARNES:	return expf(-d2 / cfg.barnes_kappa);
	case INTERP_KRIGING_S:
		{
			const float	range = sqrtf(cfg.barnes_kappa);
			if (range <= 0.0f)
			{
				return 0.0f;
			}
			const float	x = sqrtf(d2) / range;
			if (x < 1.0f)
			{
				return 1.0f - 1.5f * x + 0.5f * x * x * x;
			}
			// レンジ外（x>=1）は球形共分散としては0だが、ここでは uint16 量子化最小重み
			// (1/W_U16_SCALE) を床として返し、全近傍がレンジ外でも分母0（補間欠落）になるのを防ぐ。
			// ※KRIGING_OK の RHS 共分散ベクトルは KrigingSphericalCovFromD2（厳密に x>=1 で0）を使う。
			return 1.0f / W_U16_SCALE;
		}
	default:			return 0.0f;
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	KrigingSphericalCovFromD2
// [機能]	距離²とレンジから球形バリオグラム由来の共分散を返す（KRIGING_OK用）
// [引数]	d2		: 距離² [m²]
//			range	: 共分散レンジ [m]
// [戻値]	共分散（0.0〜1.0、x>=1 で 0）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline float KrigingSphericalCovFromD2(float d2, float range)
{
	if (range <= 0.0f)
	{
		return 0.0f;
	}
	const float	x = sqrtf(d2) / range;
	if (x < 1.0f)
	{
		return 1.0f - 1.5f * x + 0.5f * x * x * x;
	}
	return 0.0f;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	SolveKrigingLinearSystem
// [機能]	Ordinary Kriging の連立方程式をガウス・ジョルダン法で解く
// [引数]	a	: 拡大係数行列 [n×(n+1)]（破壊的に変更）
//			n	: 連立数（近傍点数+1）
//			x	: 解ベクトル出力先 [n]
// [戻値]	true:解けた / false:ピボット極小で失敗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static bool SolveKrigingLinearSystem(float a[KRIGING_OK_NBR + 1][KRIGING_OK_NBR + 2], int n, float* x)
{
	for (int col = 0; col < n; col++)
	{
		int		piv		= col;
		float	pivAbs	= fabsf(a[col][col]);
		for (int r = col + 1; r < n; r++)
		{
			const float v = fabsf(a[r][col]);
			if (v > pivAbs)
			{
				piv		= r;
				pivAbs	= v;
			}
		}
		if (pivAbs < 1.0e-8f)
		{
			return false;
		}
		if (piv != col)
		{
			for (int c = col; c <= n; c++)
			{
				const float tmp	= a[col][c];
				a[col][c]		= a[piv][c];
				a[piv][c]		= tmp;
			}
		}
		const float div = a[col][col];
		for (int c = col; c <= n; c++)
		{
			a[col][c] /= div;
		}
		for (int r = 0; r < n; r++)
		{
			if (r == col)
			{
				continue;
			}
			const float f = a[r][col];
			if (f == 0.0f)
			{
				continue;
			}
			for (int c = col; c <= n; c++)
			{
				a[r][c] -= f * a[col][c];
			}
		}
	}
	for (int i = 0; i < n; i++)
	{
		x[i] = a[i][n];
	}
	return true;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	StationPairD2
// [機能]	観測点間の距離²を計算
// [引数]	DT				: AMeDASデータ（lats/lons参照）
//			stA/stB			: 観測点インデックス
//			kLatToM/kLonToM	: 緯度/経度→メートル換算係数
// [戻値]	距離² [m²]
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline float StationPairD2(const DataAMeDAS& DT, int stA, int stB, float kLatToM, float kLonToM)
{
	const float dx = (DT.lons[stB] - DT.lons[stA]) * kLonToM;
	const float dy = (DT.lats[stB] - DT.lats[stA]) * kLatToM;
	return dx * dx + dy * dy;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	BuildKrigingOKWeightTable
// [機能]	全陸地ピクセルのOrdinary Kriging近似重みを月初に事前計算し pNbrWF へ格納
// [引数]	DEM	: DEMデータ
//			DT	: AMeDASデータ
//			AN	: 解析バッファ（pNbr*参照、pNbrWF書込）
// [戻値]	なし
// [備考]	float重み（NBR_MODE_W_FLOAT）必須。解失敗時はKRIGING_S重みへ退避
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void BuildKrigingOKWeightTable(const DataDEM& DEM, const DataAMeDAS& DT, DataAnal& AN)
{
	if (!AN.nbr.pNbrWF)
	{
		PRINTF("Error: KRIGING_OK requires float weight table (USE_NBR_FLOAT bit1)\n");
		return;
	}

	const float	range	= sqrtf(AN.interp.barnes_kappa);
	const float	coast_L	= AN.interp.coast_L;
	const float	kLatToM	= 111000.0f;
	const float	lat_c	= (float)(DEM.dLatOrigin + DEM.dResY * (DEM.nHeight * 0.5));
	const float	kLonToM	= kLatToM * cosf(lat_c * 3.14159265f / 180.0f);

	#pragma omp parallel for schedule(static)
	for (int i = 0; i < AN.nLandCount; i++)
	{
		const int	nAll	= AN.nbr.pNbrN[i];
		const int	nOK		= (nAll < KRIGING_OK_NBR) ? nAll : KRIGING_OK_NBR;
		const int	base	= i * NBR_MAX;
		if (nOK <= 0 || range <= 0.0f)
		{
			for (int k = 0; k < NBR_MAX; k++)
			{
				AN.nbr.pNbrWF[base + k] = 0.0f;
			}
			continue;
		}

		float	a[KRIGING_OK_NBR + 1][KRIGING_OK_NBR + 2] = {};
		float	x[KRIGING_OK_NBR + 1] = {};
		const int	sysN	= nOK + 1;
		const float	coastPx	= NbrGetCoastPx(AN, i);

		for (int r = 0; r < nOK; r++)
		{
			const int stR = AN.nbr.pNbrIdx[base + r];
			for (int c = 0; c < nOK; c++)
			{
				const int stC = AN.nbr.pNbrIdx[base + c];
				a[r][c] = (r == c)
					? (1.0f + KRIGING_OK_NUGGET)
					: KrigingSphericalCovFromD2(StationPairD2(DT, stR, stC, kLatToM, kLonToM), range);
			}
			a[r][nOK]	= 1.0f;
			float rhs	= KrigingSphericalCovFromD2(AN.nbr.pNbrD2[base + r], range);
			if (coast_L > 0.0f)
			{
				rhs *= GetCoastFactor(coastPx, NbrGetCoastStn(AN, base, r), coast_L);
			}
			a[r][sysN]	= rhs;
		}
		for (int c = 0; c < nOK; c++)
		{
			a[nOK][c] = 1.0f;
		}
		a[nOK][nOK]		= 0.0f;
		a[nOK][sysN]	= 1.0f;

		if (!SolveKrigingLinearSystem(a, sysN, x))
		{
			for (int k = 0; k < nAll; k++)
			{
				float w = CalcWeight(INTERP_KRIGING_S, AN.nbr.pNbrD2[base + k], AN.interp);
				if (coast_L > 0.0f)
				{
					w *= GetCoastFactor(coastPx, NbrGetCoastStn(AN, base, k), coast_L);
				}
				AN.nbr.pNbrWF[base + k] = w;
			}
			for (int k = nAll; k < NBR_MAX; k++)
			{
				AN.nbr.pNbrWF[base + k] = 0.0f;
			}
			continue;
		}

		for (int k = 0; k < nOK; k++)
		{
			AN.nbr.pNbrWF[base + k] = x[k];
		}
		for (int k = nOK; k < NBR_MAX; k++)
		{
			AN.nbr.pNbrWF[base + k] = 0.0f;
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CalcKrigingSFallbackValue
// [機能]	KRIGING_OK重みの有効和が小さい場合の KRIGING_S 重みによる補間値算出（退避）
// [引数]	AN			: 解析バッファ
//			pTemps		: 観測点気温配列
//			base		: 近傍テーブル基点（landIdx*NBR_MAX）
//			n			: 近傍点数
//			mFinal		: 有効近傍マスク
//			coastPx		: ピクセル海岸距離 [m]
//			fVal		: [out] 補間値
// [戻値]	true:有効値算出 / false:分母極小で無効
// [備考]	高度補正面（時刻帯キャッシュ→本体fallback）と coast_L は AN から導出する（引数削減、P3-8）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static bool CalcKrigingSFallbackValue(
	const DataAnal& AN,
	const float* pTemps,
	int base,
	int n,
	__mmask16 mFinal,
	float coastPx,
	float& fVal
)
{
	// 呼出側（InterpolationMain/Multi）と同じ参照規則で高度補正面・海岸補正スケールを導出
	const float*	pAltWF	= (AN.nbr.pCurNbrAltWF) ? AN.nbr.pCurNbrAltWF : AN.nbr.pNbrAltWF;
	const int16_t*	pAltW	= (AN.nbr.pCurNbrAltW) ? AN.nbr.pCurNbrAltW : AN.nbr.pNbrAltW;
	const float		coast_L	= AN.interp.coast_L;
	float	sumNum	= 0.0f;
	float	sumDen	= 0.0f;
	for (int k = 0; k < n; k++)
	{
		if ((mFinal & (1u << k)) == 0)
		{
			continue;
		}
		float	w = CalcWeight(INTERP_KRIGING_S, AN.nbr.pNbrD2[base + k], AN.interp);
		if (coast_L > 0.0f)
		{
			w *= GetCoastFactor(coastPx, NbrGetCoastStn(AN, base, k), coast_L);
		}
		const float altW = (AN.nbr.nNbrFloatMode & NBR_MODE_W_FLOAT)
			? pAltWF[base + k]
			: ((float)pAltW[base + k] / ALTW_I16_SCALE);
		const int	stIdx = AN.nbr.pNbrIdx[base + k];
		sumNum += w * (pTemps[stIdx] + altW);
		sumDen += w;
	}
	if (sumDen <= EPS_W)
	{
		return false;
	}
	fVal = sumNum / sumDen;
	return true;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [構造体]	LapseRegressionAccum
// [機能]	高度補正係数(lapse)単回帰の累積和（標高z・気温t の Σ）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
struct LapseRegressionAccum
{
	double	sumZ;
	double	sumT;
	double	sumZZ;
	double	sumZT;
	int		n;
};

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	AddLapseRegressionSample
// [機能]	lapse推定用回帰に1サンプル（標高z・気温t）を加算
// [引数]	acc	: 累積先
//			z	: 標高 [m]
//			t	: 気温 [℃]
// [戻値]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline void AddLapseRegressionSample(LapseRegressionAccum& acc, float z, float t)
{
	acc.sumZ	+= z;
	acc.sumT	+= t;
	acc.sumZZ	+= (double)z * z;
	acc.sumZT	+= (double)z * t;
	acc.n++;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	SolveLapseRegression
// [機能]	累積和から単回帰の傾き（lapse_rate）を解き、範囲クリップして返す
// [引数]	acc		: 累積和
//			rate	: [out] 推定lapse [℃/m]（LAPSE_EST_MIN/MAX_RATEでクリップ）
// [戻値]	true:推定成立 / false:サンプル不足または標高分散不足
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static bool SolveLapseRegression(const LapseRegressionAccum& acc, float& rate)
{
	if (acc.n < LAPSE_EST_MIN_SAMPLE)
	{
		return false;
	}
	const double	n		= (double)acc.n;
	const double	meanZ	= acc.sumZ / n;
	const double	meanT	= acc.sumT / n;
	const double	varZ	= acc.sumZZ / n - meanZ * meanZ;
	if (varZ < LAPSE_EST_MIN_ZVAR)
	{
		return false;
	}
	const double	covZT	= acc.sumZT / n - meanZ * meanT;
	float			b		= (float)(covZT / varZ);
	if (b < LAPSE_EST_MIN_RATE)			{	b = LAPSE_EST_MIN_RATE;	}
	else if (b > LAPSE_EST_MAX_RATE)	{	b = LAPSE_EST_MAX_RATE;	}
	rate = b;
	return true;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	GetTerrainSimilarityFactor
// [機能]	地形特徴量の類似度に基づくガウス重み係数を返す（TERRAIN_CORR=2）
// [引数]	targetTerrain	: 補間先ピクセルの地形特徴量
//			stationTerrain	: 観測点の地形特徴量
//			terrainL		: 類似度スケール
// [戻値]	0.0〜1.0の重み係数（無効値・terrainL<=0 で 1.0）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline float GetTerrainSimilarityFactor(float targetTerrain, float stationTerrain, float terrainL)
{
	if (terrainL <= 0.0f || !std::isfinite(targetTerrain) || !std::isfinite(stationTerrain))
	{
		return 1.0f;
	}
	const float d = targetTerrain - stationTerrain;
	return expf(-(d * d) / (2.0f * terrainL * terrainL));
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	EstimateLapseRateForMonth
// [機能]	月内観測値から高度補正係数を推定し、GetLapseRate()用の実行時テーブルへ格納する
// [引数]	DEM	: DEMデータ（陸海マスク・グリッド範囲参照）
//			DT	: AMeDASデータ（月内全時刻の標高・気温）
//			AN	: 解析バッファ（lapse推定結果 fLapseEstMonth/fLapseEstHour 書込）
//			CFG	: 共通設定（nLapseEstMode参照）
// [戻値]	なし
// [備考]	EST_MODE=0: 既存TABLEのみ。EST_MODE=1: 月別。EST_MODE=2: 月別×24時刻別。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void EstimateLapseRateForMonth(const DataDEM& DEM, const DataAMeDAS& DT, DataAnal& AN, const ConfigCore& CFG)
{
	AN.lapse.nLapseEstMonthValid = 0;
	AN.lapse.fLapseEstMonth = 0.0f;
	memset(AN.lapse.nLapseEstHourValid, 0, sizeof(AN.lapse.nLapseEstHourValid));
	memset(AN.lapse.fLapseEstHour, 0, sizeof(AN.lapse.fLapseEstHour));
	AN.lapse.nPrevHour = -1;
	AN.lapse.nPrevTimeBand = -1;
	AN.lapse.nPrevTerrainBand = -1;

	if (CFG.lapse.nLapseEstMode <= 0)
	{
		return;
	}

	LapseRegressionAccum	accM		= {};
	LapseRegressionAccum	accH[24]	= {};

	for (int si = 0; si < DT.count; si++)
	{
		const int	px = DT.pixX[si];
		const int	py = DT.pixY[si];
		if (px < 0 || px >= DEM.nWidth || py < 0 || py >= DEM.nHeight)
		{
			continue;
		}
		const size_t	fullIdx = (size_t)py * DEM.nAlignedWidth + px;
		if (!DEM.pSeaMask[fullIdx])
		{
			continue;
		}
		const float	z = DT.alts[si];
		if (!std::isfinite(z))
		{
			continue;
		}

		for (int d = 0; d < DT.Days; d++)
		{
			const AMeDAS_DAY& day = DT.DT[si * DT.Days + d];
			for (int h = 0; h < 24; h++)
			{
				const int16_t rawT = day.TimeData[h].Temp;
				if (rawT == INT16_MAX)
				{
					continue;
				}
				const float t = (float)rawT * 0.1f;
				AddLapseRegressionSample(accM, z, t);
				AddLapseRegressionSample(accH[h], z, t);
			}
		}
	}

	float rateM = 0.0f;
	if (SolveLapseRegression(accM, rateM))
	{
		AN.lapse.nLapseEstMonthValid = 1;
		AN.lapse.fLapseEstMonth = rateM;
	}

	int nHourValid = 0;
	if (CFG.lapse.nLapseEstMode >= 2)
	{
		for (int h = 0; h < 24; h++)
		{
			float rateH = 0.0f;
			if (SolveLapseRegression(accH[h], rateH))
			{
				AN.lapse.nLapseEstHourValid[h] = 1;
				AN.lapse.fLapseEstHour[h] = rateH;
				nHourValid++;
			}
		}
	}

	PRINTF("LAPSE EST_MODE=%d month=%s %.6f sample=%d hour_valid=%d/24\n",
			CFG.lapse.nLapseEstMode,
			AN.lapse.nLapseEstMonthValid ? "OK" : "NG",
			AN.lapse.fLapseEstMonth,
			accM.n,
			nHourValid);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	UpdateLandLapseTable
// [機能]	全補間手法共通の陸地ピクセル別lapseキャッシュを現在時刻条件で更新する
// [引数]	DEM	: DEMデータ（緯度算出用）
//			DT	: AMeDASデータ（月情報参照）
//			AN	: 解析バッファ（pLandLapse書込、lapse状態参照）
//			CFG	: 共通設定（GetLapseRate用）
// [戻値]	なし
// [備考]	EST_MODE=2では時刻ごとに値が変わるため、PARALLEL_SLICES=1に矯正して単一面で管理する。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void UpdateLandLapseTable(const DataDEM& DEM, const DataAMeDAS& DT, DataAnal& AN, const ConfigCore& CFG)
{
	if (!AN.nbr.pLandLapse)
	{
		return;
	}
	#pragma omp parallel for schedule(static)
	for (int i = 0; i < AN.nLandCount; i++)
	{
		size_t	fullIdx	= AN.pLandToFull[i];
		int		yi		= (int)(fullIdx / DEM.nAlignedWidth);
		float	lat		= (float)(DEM.dLatOrigin + yi * DEM.dResY);
		AN.nbr.pLandLapse[i]	= GetLapseRate(AN, CFG, lat, DT.month);
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	BuildAltWeightTable
// [機能]	高度補正・地形補正項のみ事前計算
//			pNbrAltW = lapse × altDiff + 地形補正項
// [引数]	DEM : DEMデータ
//			DT	: AMeDASデータ
//			AN	: 解析バッファ（pNbr*参照、pNbrAltW書き込み）
//			CFG	: 共通設定（地形補正などのエリア依存設定参照用）
// [戻値]	なし
// [備考]	時刻帯変化時に呼ぶ。pNbrWは更新しない
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void BuildAltWeightTable(const DataDEM& DEM, const DataAMeDAS& DT, DataAnal& AN, const ConfigCore& CFG)
{
	UpdateLandLapseTable(DEM, DT, AN, CFG);
	int			terrainSeason	= GetSeasonBand(DT.month, CFG.terrain.terrain_spring_month, CFG.terrain.terrain_summer_month, CFG.terrain.terrain_autumn_month);
	float		terrainCorr		= (CFG.terrain.nTerrainCorr == 1) ? CFG.terrain.terrain_corr_table[terrainSeason][AN.lapse.nCurTerrainBand] : 0.0f;
	const float	terrainClip		= CFG.terrain.fTerrainCorrClip;
	const float	terrainCoastMin	= CFG.terrain.fTerrainCorrCoastMin;
	const bool	useTerrainCorr	= (CFG.terrain.nTerrainCorr == 1)
								 && (terrainCorr != 0.0f)
								 && AN.pTerrainFeatureLand
								 && DT.pTerrainFeature;
	float*		pAltWF			= (AN.nbr.pCurNbrAltWF) ? AN.nbr.pCurNbrAltWF : AN.nbr.pNbrAltWF;
	int16_t*	pAltW			= (AN.nbr.pCurNbrAltW) ? AN.nbr.pCurNbrAltW : AN.nbr.pNbrAltW;

	#pragma omp parallel for schedule(static)
	for (int i = 0; i < AN.nLandCount; i++)
	{
		const int	n		= AN.nbr.pNbrN[i];
		const int	base	= i * NBR_MAX;
		float		lapse	= AN.nbr.pLandLapse ? AN.nbr.pLandLapse[i] : 0.0f;
		if (!AN.nbr.pLandLapse)
		{
			size_t	fullIdx	= AN.pLandToFull[i];
			int		yi		= (int)(fullIdx / DEM.nAlignedWidth);
			float	lat		= (float)(DEM.dLatOrigin + yi * DEM.dResY);
			lapse			= GetLapseRate(AN, CFG, lat, DT.month);
		}
		const float	coastPx	= NbrGetCoastPx(AN, i);
		const float	targetTerrain = useTerrainCorr ? AN.pTerrainFeatureLand[i] : NAN;
		const bool	useTerrainAtPixel = useTerrainCorr
									   && std::isfinite(targetTerrain)
									   && (terrainCoastMin <= 0.0f || coastPx >= terrainCoastMin);

		for (int k = 0; k < n; k++)
		{
			float	altW = lapse * NbrGetAltDiff(AN, base, k);
			if (useTerrainAtPixel)
			{
				const int	stIdx		= AN.nbr.pNbrIdx[base + k];
				const float	nbrTerrain	= DT.pTerrainFeature[stIdx];
				if (std::isfinite(nbrTerrain))
				{
					float terrainTerm = -terrainCorr * (targetTerrain - nbrTerrain);
					if (terrainClip > 0.0f)
					{
						if (terrainTerm > terrainClip)			{	terrainTerm = terrainClip;		}
						else if (terrainTerm < -terrainClip)	{	terrainTerm = -terrainClip;		}
					}
					altW += terrainTerm;
				}
			}
			if (AN.nbr.nNbrFloatMode & NBR_MODE_W_FLOAT)
			{
				pAltWF[base + k] = altW;
			}
			else
			{
				float v = altW * ALTW_I16_SCALE;
				if (v > 32767.0f)		{	v = 32767.0f;	}
				else if (v < -32768.0f)	{	v = -32768.0f;	}
				pAltW[base + k] = (int16_t)lroundf(v);
			}
		}
		for (int k = n; k < NBR_MAX; k++)
		{
			if (AN.nbr.nNbrFloatMode & NBR_MODE_W_FLOAT)	{	pAltWF[base + k] = 0.0f;				}
			else										{	pAltW [base + k] = (int16_t)0;			}
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	GetAltWCachePtr
// [機能]	指定キャッシュ面の pNbrAltWF（float）先頭ポインタを返す
// [引数]	AN		: 解析バッファ
//			band	: キャッシュ面番号（0=本体面、1以降=追加面）
// [戻値]	float重み面ポインタ（pNbrAltWF未確保時はnullptr）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline float* GetAltWCachePtr(DataAnal& AN, int band)
{
	if (!AN.nbr.pNbrAltWF)
	{
		return nullptr;
	}
	if (!AN.nbr.nAltWCache || band <= 0)
	{
		return AN.nbr.pNbrAltWF;
	}
	return AN.nbr.pNbrAltWFCache + (size_t)(band - 1) * (size_t)AN.nLandCount * NBR_MAX;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	GetAltWCachePtrI16
// [機能]	指定キャッシュ面の pNbrAltW（int16）先頭ポインタを返す
// [引数]	AN		: 解析バッファ
//			band	: キャッシュ面番号（0=本体面、1以降=追加面）
// [戻値]	int16重み面ポインタ（pNbrAltW未確保時はnullptr）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline int16_t* GetAltWCachePtrI16(DataAnal& AN, int band)
{
	if (!AN.nbr.pNbrAltW)
	{
		return nullptr;
	}
	if (!AN.nbr.nAltWCache || band <= 0)
	{
		return AN.nbr.pNbrAltW;
	}
	return AN.nbr.pNbrAltWCache + (size_t)(band - 1) * (size_t)AN.nLandCount * NBR_MAX;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	FindAltWCacheBand
// [機能]	lapse時刻帯・terrain時刻帯の組に対応するキャッシュ面番号を検索
// [引数]	AN			: 解析バッファ
//			lapseBand	: lapse時刻帯インデックス
//			terrainBand	: terrain時刻帯インデックス
// [戻値]	キャッシュ面番号（未一致時は-1）
// [備考]	未一致時に面0を返すと別時刻帯の補正値が使われるため、呼出側で必ず-1を判定する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline int FindAltWCacheBand(const DataAnal& AN, int lapseBand, int terrainBand)
{
	for (int b = 0; b < AN.nbr.nAltWCacheBands; b++)
	{
		if (AN.nbr.nAltWCacheLapseBand[b] == lapseBand && AN.nbr.nAltWCacheTerrainBand[b] == terrainBand)
		{
			return b;
		}
	}
	return -1;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	SetAltWCacheBand
// [機能]	現在参照する高度補正キャッシュ面を band に切り替える（pCurNbrAltW/F 更新）
// [引数]	AN		: 解析バッファ
//			band	: キャッシュ面番号（範囲外はクリップ）
// [戻値]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline void SetAltWCacheBand(DataAnal& AN, int band)
{
	if (!AN.nbr.nAltWCache)
	{
		AN.nbr.pCurNbrAltW = AN.nbr.pNbrAltW;
		AN.nbr.pCurNbrAltWF = AN.nbr.pNbrAltWF;
		AN.nbr.nCurAltWCacheBand = 0;
		return;
	}
	band = HsClip(band, 0, AN.nbr.nAltWCacheBands - 1);
	AN.nbr.nCurAltWCacheBand = band;
	AN.nbr.pCurNbrAltW = GetAltWCachePtrI16(AN, band);
	AN.nbr.pCurNbrAltWF = GetAltWCachePtr(AN, band);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	SetAltWCacheCurrentBand
// [機能]	現在時刻帯（lapse/terrain）に対応するキャッシュ面へ参照を切り替える
// [引数]	AN	: 解析バッファ（lapse.nCurTimeBand/nCurTerrainBand 参照）
// [戻値]	true:キャッシュ面へ切替済み、false:キャッシュ無効（呼出側で本体面の再計算が必要）
// [備考]	該当する面がない場合は警告してキャッシュを無効化し、以後は本体面を都度再計算する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static bool SetAltWCacheCurrentBand(DataAnal& AN)
{
	const int	band	= AN.nbr.nAltWCache ? FindAltWCacheBand(AN, AN.lapse.nCurTimeBand, AN.lapse.nCurTerrainBand) : -1;
	if (band < 0)
	{
		if (AN.nbr.nAltWCache)
		{
			PRINTF("WARNING: ALTW_CACHE に該当する時刻帯がないためキャッシュを無効化します（lapse=%d, terrain=%d）\n",
				   AN.lapse.nCurTimeBand, AN.lapse.nCurTerrainBand);
			AN.nbr.nAltWCache = 0;
		}
		AN.nbr.pCurNbrAltW = AN.nbr.pNbrAltW;
		AN.nbr.pCurNbrAltWF = AN.nbr.pNbrAltWF;
		AN.nbr.nCurAltWCacheBand = 0;
		return false;
	}
	SetAltWCacheBand(AN, band);
	return true;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	BuildAltWeightCache
// [機能]	全キャッシュ面（時刻帯別の高度/地形補正項）を月初に一括事前計算する
// [引数]	DEM	: DEMデータ
//			DT	: AMeDASデータ
//			AN	: 解析バッファ（pNbrAltWCache等書込）
//			CFG	: 共通設定（ConfigCore）
// [戻値]	なし
// [備考]	ALTW_CACHE無効時は本体面ポインタのみ設定して即return
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void BuildAltWeightCache(const DataDEM& DEM, const DataAMeDAS& DT, DataAnal& AN, const ConfigCore& CFG)
{
	if (!AN.nbr.nAltWCache)
	{
		AN.nbr.pCurNbrAltW = AN.nbr.pNbrAltW;
		AN.nbr.pCurNbrAltWF = AN.nbr.pNbrAltWF;
		return;
	}
	const int saveTimeBand		= AN.lapse.nCurTimeBand;
	const int saveTerrainBand	= AN.lapse.nCurTerrainBand;
	const int saveCacheBand		= AN.nbr.nCurAltWCacheBand;
	int16_t*  saveAltW			= AN.nbr.pCurNbrAltW;
	float*	  saveAltWF			= AN.nbr.pCurNbrAltWF;

	for (int b = 0; b < AN.nbr.nAltWCacheBands; b++)
	{
		AN.lapse.nCurTimeBand		= AN.nbr.nAltWCacheLapseBand[b];
		AN.lapse.nCurTerrainBand	= AN.nbr.nAltWCacheTerrainBand[b];
		SetAltWCacheBand(AN, b);
		BuildAltWeightTable(DEM, DT, AN, CFG);
	}

	AN.lapse.nCurTimeBand		= saveTimeBand;
	AN.lapse.nCurTerrainBand	= saveTerrainBand;
	AN.nbr.nCurAltWCacheBand = saveCacheBand;
	AN.nbr.pCurNbrAltW		= saveAltW;
	AN.nbr.pCurNbrAltWF		= saveAltWF;
	if (!SetAltWCacheCurrentBand(AN))
	{
		BuildAltWeightTable(DEM, DT, AN, CFG);
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	BuildWeightTable
// [機能]	手法別重みと高度補正の事前計算
//			pNbrW	 = CalcWeight(d²) × CoastFactor（coast_L>0時）
//			pNbrAltW = lapse × altDiff + 地形補正項
// [引数]	DEM : DEMデータ
//			DT	: AMeDASデータ
//			AN	: 解析バッファ（pNbr*参照、pNbrW/pNbrAltW書き込み）
//			CFG	: 共通設定（地形補正などのエリア依存設定参照用）
// [戻値]	なし
// [備考]	BuildNbrTable()の直後、および手法変更時に呼ぶ
//			Barnes2Pass・TPSは独自計算のため本テーブルは使用しない
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void BuildWeightTable(const DataDEM& DEM, const DataAMeDAS& DT, DataAnal& AN, const ConfigCore& CFG)
{
	const InterpMethod	method	= AN.interp.method;
	const float coast_L = AN.interp.coast_L;
	const bool	useTerrainWeight	= (CFG.terrain.nTerrainCorr == 2)
								 && (method == INTERP_BARNES)
								 && (CFG.terrain.fTerrainCorrL > 0.0f)
								 && AN.pTerrainFeatureLand
								 && DT.pTerrainFeature;
	const float terrainL			= CFG.terrain.fTerrainCorrL;
	const float terrainCoastMin		= CFG.terrain.fTerrainCorrCoastMin;
	BuildAltWeightTable(DEM, DT, AN, CFG);
	if (method == INTERP_KRIGING_OK)
	{
		BuildKrigingOKWeightTable(DEM, DT, AN);
		BuildAltWeightCache(DEM, DT, AN, CFG);
		return;
	}

	#pragma omp parallel for schedule(static)
	for (int i = 0; i < AN.nLandCount; i++)
	{
		const int	n		= AN.nbr.pNbrN[i];
		const int	base	= i * NBR_MAX;
		const float	coastPx	= NbrGetCoastPx(AN, i);
		const float	targetTerrain = useTerrainWeight ? AN.pTerrainFeatureLand[i] : NAN;
		const bool	useTerrainAtPixel = useTerrainWeight
									   && std::isfinite(targetTerrain)
									   && (terrainCoastMin <= 0.0f || coastPx >= terrainCoastMin);

		for (int k = 0; k < n; k++)
		{
			// 重みの事前計算（CalcWeight × CoastFactor）------------------------------------------
			float	w = CalcWeight(method, AN.nbr.pNbrD2[base + k], AN.interp);
			if (coast_L > 0.0f)
			{
				w *= GetCoastFactor(coastPx, NbrGetCoastStn(AN, base, k), coast_L);
			}
			if (useTerrainAtPixel)
			{
				const int	stIdx		= AN.nbr.pNbrIdx[base + k];
				const float	nbrTerrain	= DT.pTerrainFeature[stIdx];
				w *= GetTerrainSimilarityFactor(targetTerrain, nbrTerrain, terrainL);
			}
			if (AN.nbr.nNbrFloatMode & NBR_MODE_W_FLOAT)
			{
				AN.nbr.pNbrWF[base + k] = w;
			}
			else
			{
				int q = (int)lroundf(w * W_U16_SCALE);
				if (q == 0 && w > 0.0f)
				{
					q = 1;
				}
				else if (q > 65535)
				{
					q = 65535;
				}
				AN.nbr.pNbrW[base + k] = (uint16_t)q;
			}
		}
		// 未使用スロットを0クリア==================================================================
		for (int k = n; k < NBR_MAX; k++)
		{
			if (AN.nbr.nNbrFloatMode & NBR_MODE_W_FLOAT)	{ AN.nbr.pNbrWF[base + k] = 0.0f;			}
			else										{ AN.nbr.pNbrW [base + k] = (uint16_t)0;	}
		}
	}
	BuildAltWeightCache(DEM, DT, AN, CFG);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	ChgInterpMethod
// [機能]	補間手法を変更する。手法固有の作業バッファを必要時に確保する
// [引数]	DEM/DT : DEMデータ/AMeDASデータ（月情報・観測点座標参照）
//			AN     : DataAnal
//			nNewMode: 新しい補間手法定数（INTERP_*）
// [戻値]	実際に適用した補間手法定数（INTERP_*）
// [備考]	nNewMode==現在手法でも必要作業バッファが未確保なら確保またはフォールバック処理を行う
//			TemperatureInterpolation内のBuildWeightTableを強制再実行させるためnPreMethodをINTERP_UNKNOWNにリセット
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitInterpTPSWork（static、VER.0.4.6.172、5-B-6対応）
// [機能]	TPS用バッファ（tps.w/tps.stLon/tps.stLat）を観測点数分確保する。
//			旧 InitTPS（public）を static 化し ChgInterpMethod 経由に一本化（呼び出し漏れ防止）。
// [引数]	DT	: AMeDASデータ（観測点数 alignedNum）
//			AN	: DataAnal
// [戻値]	0:正常 -1:確保失敗
// [備考]	tps_* は DT.alignedNum 依存。確保要素数を tps.nCapacity に保持し、月替わりで観測点数が
//			増えて不足する場合は ChgInterpMethod から再度呼ばれて再確保する。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int InitInterpTPSWork(const DataAMeDAS& DT, DataAnal& AN)
{
	if (AN.tps.w)		{	_mm_free(AN.tps.w);			}
	if (AN.tps.stLon)	{	_mm_free(AN.tps.stLon);		}
	if (AN.tps.stLat)	{	_mm_free(AN.tps.stLat);		}
	AN.tps.nCapacity	= 0;

	AN.tps.w		= (double*)_mm_malloc(DT.alignedNum * sizeof(double), 64);
	AN.tps.stLon	= (double*)_mm_malloc(DT.alignedNum * sizeof(double), 64);
	AN.tps.stLat	= (double*)_mm_malloc(DT.alignedNum * sizeof(double), 64);
	if (!AN.tps.w || !AN.tps.stLon || !AN.tps.stLat)
	{
		PRINTF("Allocate Memory Failed(InitInterpTPSWork)\n");
		return -1;
	}
	AN.tps.nCapacity	= DT.alignedNum;
	AN.tps.valid	= false;
	memset(AN.tps.a, 0, sizeof(AN.tps.a));
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	EnsureAnalTempBuffer（static、VER.0.4.6.172、5-B-6対応）
// [機能]	pAnalTemp（float中間バッファ）を未確保なら確保する。Barnes2Pass/TPS が一時バッファとして使用。
//			通常Barnes等では未確保nullptrが正常。
// [引数]	DEM	: DEMデータ（バッファサイズ）
//			AN	: DataAnal
// [戻値]	0:正常 -1:確保失敗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int EnsureAnalTempBuffer(const DataDEM& DEM, DataAnal& AN)
{
	if (AN.pAnalTemp)		{	return 0;	}	// 確保済みなら何もしない
	AN.pAnalTemp = (float*)_mm_malloc(DEM.total_allocated_pix * sizeof(float), 64);
	if (!AN.pAnalTemp)
	{
		PRINTF("Allocate Memory Failed(EnsureAnalTempBuffer) : pAnalTemp\n");
		return -1;
	}
	// 未計算ピクセル（近傍0点等）の未初期化値参照を防止（InitAnal経由の確保と同規約、P2-2）
	NanInitFloatAVX512(AN.pAnalTemp, DEM.total_allocated_pix);
	return 0;
}

InterpMethod ChgInterpMethod(const DataDEM& DEM, const DataAMeDAS& DT, DataAnal& AN, InterpMethod nNewMode)
{
	// 実行チェック=================================================================================
	const bool	bNeedTpsWork		= (nNewMode == INTERP_TPS && (!AN.tps.w || AN.tps.nCapacity < DT.alignedNum));
	const bool	bNeedTempSurface	= ((nNewMode == INTERP_BARNES2PASS || nNewMode == INTERP_TPS) && !HasFloatTempSurface(AN));
	if (AN.interp.method == nNewMode && !bNeedTpsWork && !bNeedTempSurface)	{	return AN.interp.method;		}

	const InterpMethod	nReqMode	= nNewMode;
	// 補間手法別の必要バッファを確保（TPSを選択しない限り tps_* は確保しない＝メモリ節約、5-B-6）=
	// 確保失敗時はバッファ不要の INTERP_BARNES へフォールバックして継続する（NULL面への書込防止、P2-2）
	// TPS: tps_* バッファ（未確保または容量不足時。ChgInterpMethod経由に一本化、呼び出し漏れ防止）
	if (bNeedTpsWork)
	{
		if (InitInterpTPSWork(DT, AN) < 0)
		{
			PRINTF("WARNING: TPS作業バッファ確保失敗のため INTERP_BARNES へフォールバックして継続します\n");
			nNewMode = INTERP_BARNES;
		}
	}
	// Barnes2Pass/TPS: pAnalTemp 一時バッファ（未確保時のみ補完）
	if (nNewMode == INTERP_BARNES2PASS || nNewMode == INTERP_TPS)
	{
		if (EnsureAnalTempBuffer(DEM, AN) < 0)
		{
			PRINTF("WARNING: pAnalTemp確保失敗のため INTERP_BARNES へフォールバックして継続します\n");
			nNewMode = INTERP_BARNES;
		}
	}
	AN.interp.method	= nNewMode;
	AN.nbr.nPreMethod		= INTERP_UNKNOWN;	// BuildWeightTable強制再実行
	if (nReqMode != nNewMode)
	{
		PRINTF("WARNING: requested interpolation method %s -> actual %s\n",
			   GetInterpMethodName(nReqMode), GetInterpMethodName(nNewMode));
	}
	return AN.interp.method;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	BuildPixelContext
// [機能]	BuildNbrTable + BuildWeightTableのラッパ（呼び出し側との互換性維持）
//			VER.0.4.6.175 で amt.cpp から Interpolation.cpp へ移動（Phase7-A、補間準備の責務集約）。
//			引数を AppConfig→ConfigCore に変更（補間準備に必要なのは ConfigCore のみ）。
// [引数]	DEM		: 空間参照情報
//			AMD		: AMeDAS観測データ（年月別にロード済みのもの）
//			AN		: 解析情報（mShtTemp, mBoundPacked, idx_orderを参照）
//			CFG		: 解析基本設定（ConfigCore）
// [作成]	2026/03/31	SoA化に伴いBuildNbrTable+BuildWeightTable呼び出しに統一
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void BuildPixelContext(const DataDEM& DEM, DataAMeDAS& AMD, DataAnal& AN, const ConfigCore& CFG)
{
	PRINTF("BuildNbrTable -> ");
	BuildNbrTable(DEM, AMD, AN, CFG);
	// 重みテーブルを手法に合わせて事前計算（Barnes2Pass・TPSは除く）
	const InterpMethod method = AN.interp.method;
	if (method != INTERP_BARNES2PASS && method != INTERP_TPS)
	{
		BuildWeightTable(DEM, AMD, AN, CFG);
		AN.nbr.nPreMethod = method; // 手法変更検出フラグを更新
	}
	else
	{
		AN.nbr.nPreMethod = INTERP_UNKNOWN; // 次回TemperatureInterpolation時に再判定
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	MergeHistU32AVX512（static inline、VER.0.4.6.470以降、8-2）
// [機能]	uint32 ヒストグラム src[nBins] を dst[nBins] へ加算する。16幅で総和0のブロックはスキップ（AVX-512）、
//			末端 16未満はスカラー加算。InterpolationMain / CalcBoundaryMaskAndCollect / …Multi の
//			スレッドローカル→集約マージ（計6箇所）の同一ボイラープレートを集約（②ダウンサンプルは変種が異なるため非対象）。
// [引数]	dst : 加算先先頭  /  src : 加算元先頭  /  nBins : 要素数
// [戻値]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline void MergeHistU32AVX512(uint32_t* dst, const uint32_t* src, size_t nBins)
{
	size_t b = 0;
	for (; b + 16 <= nBins; b += 16)
	{
		__m512i vSrc = _mm512_loadu_si512((const __m512i*)&src[b]);
		if (_mm512_reduce_add_epi32(vSrc) == 0)
		{
			continue;
		}
		_mm512_storeu_si512((__m512i*)&dst[b],
			_mm512_add_epi32(_mm512_loadu_si512((const __m512i*)&dst[b]), vSrc));
	}
	for (; b < nBins; b++)
	{
		if (src[b])
		{
			dst[b] += src[b];
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InterpolationMain
// [機能]	全手法共通の気温補間ループ（IDW/Shepard/RBF/Barnes/Barnes_HQ統一実装）
//			AVX-512 SIMD化：16近傍点を1命令で一括処理
//			pNbrW/pNbrAltWの事前計算済みテーブルを参照
//			補間完了後にpAnalTemp/mShtTemp[idx_order[0]]/確率累積を同時書き込み
// [引数]	DEM/DT/AN
// [備考]	Barnes 2Pass・TPSは別関数（InterpolationBarnes2Pass/InterpolationTPS）
//			useAltW=true : pNbrAltWを使用（高度補正あり、通常モード）
//			useAltW=false: vAltW=0（高度補正なし、3種同時計算2回目用）
//			pDst: 結果書き込み先（nullptr時はAN.pAnalTemp。Barnes2Pass/TPS経路では確保済み前提）
//			ヒストグラム組み込み時にatomicではfalse sharing発生し、スレッドローカル化
//				⇒速度改善とともに不規則な速度低下が減少
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void InterpolationMain(const DataDEM& DEM, DataAMeDAS& DT, DataAnal& AN, const ConfigCore& CFG)
{
	float*		pDstTemp	= AN.pAnalTemp;
	int16_t*	pShtTemp	= AN.ring.mShtTemp[AN.ring.idx_order[0]];
	const float* pAltWF		= (AN.nbr.pCurNbrAltWF) ? AN.nbr.pCurNbrAltWF : AN.nbr.pNbrAltWF;
	const int16_t* pAltW	= (AN.nbr.pCurNbrAltW) ? AN.nbr.pCurNbrAltW : AN.nbr.pNbrAltW;
	const int	nThr		= CFG.threshold.nCntThresholds;
	const bool	bKrigingOK	= (AN.interp.method == INTERP_KRIGING_OK);
	// 確率累積は1回目（高度補正あり）のみ
	uint16_t*	pCountsM	= AN.prob.pCountsM;
	uint16_t*	pValidM		= AN.prob.pValidM;

	// 気温統計用スレッドローカルヒストグラム（AN.area.pTlHistPoolを再利用、calloc/free廃止）
	// tlHistレイアウト: [0～nHstAreas-1]=エリア別, [nHstAllIdx]=全域
	const bool   bTempHist    = (AN.stats.pTempHistBuf && AN.area.pTlHistPool);
	const int    nHstAreas    = CFG.area.nAreas;				// 実エリア数
	const int    nHstAllIdx   = nHstAreas;				// 全域インデックス（エリアの直後）
	const size_t histSzActual = (size_t)(nHstAreas + 1) * TEMP_HIST_BINS;
	const float fDenMin = (AN.interp.method == INTERP_SHEPARD) ? DEN_MIN_SHEPARD : DEN_MIN_STD;	// 重み合計の有効下限
	// 毎ステップ使用分のみmemsetでゼロ初期化（確保はInitAnal済み）
	if (bTempHist)
	{
		memset(AN.area.pTlHistPool, 0,
			(size_t)AN.area.nTlHistThreads * histSzActual * sizeof(uint32_t));
		for (int a = 0; a < OBTAIN_AREA; a++)
		{
			AN.stats.fTempMin[a] = FLT_MAX;	AN.stats.fTempMax[a] = -FLT_MAX;
			AN.stats.dTempSum[a] = 0.0;		AN.stats.nTempCnt[a] = 0;
		}
	}

	// areaCnt集計（T<threshold[c]のピクセル数、CalcAreaStatへの受け渡し）
	// pAreaCntBufはInitAnalで確保済み、毎ステップここでゼロ初期化
	const bool bAreaCnt = (AN.area.pAreaCntBuf != nullptr);
	if (bAreaCnt)
	{
		memset(AN.area.pAreaCntBuf, 0, (size_t)OBTAIN_AREA * THR_DEF_MAX * sizeof(uint32_t));
	}

	#pragma omp parallel
	{
		// 自スレッドのバッファ先頭ポインタ（AN.area.pTlHistPoolから参照）
		uint32_t* tlHist = bTempHist
			? AN.area.pTlHistPool + (size_t)omp_get_thread_num() * histSzActual
			: nullptr;
		TlStat	tlStat[OBTAIN_AREA];
		if (bTempHist)
		{
			InitTlStat(tlStat, OBTAIN_AREA);
		}
		// memsetは parallel外で一括実施済みのため不要
		// areaCntスレッドローカル配列（OBTAIN_AREA×16×4B≒2KB、L1キャッシュ内）
		uint32_t tlAreaCnt[OBTAIN_AREA][THR_DEF_MAX] = {};
		// 集計カーネルコンテキスト（ループ不変、P3-1）------------------------------------------------
		CollectCtx	CCTX;
		CCTX.tlHist			= tlHist;
		CCTX.tlStat			= bTempHist ? tlStat : nullptr;
		CCTX.tlAreaCnt		= bAreaCnt ? &tlAreaCnt[0][0] : nullptr;
		CCTX.nHstAreas		= nHstAreas;
		CCTX.thrScaled		= AN.ring.nvThresholdsScaled;
		CCTX.nThr			= nThr;
		CCTX.nAnalProb		= CFG.anal.nAnalProb;
		CCTX.pCountsM		= pCountsM;
		CCTX.pValidM		= pValidM;
		// ピクセル単位の計算=======================================================================
		// ここが速度の試行ポイント
		#pragma omp for schedule(dynamic, 1024)
//		#pragma omp for schedule(static)
//		#pragma omp for schedule(guided)
		for (int i = 0; i < AN.nLandCount; i++)
		{
			const int	 n		 = AN.nbr.pNbrN[i];
			const size_t fullIdx = AN.pLandToFull[i];
			if (n == 0)
			{
				WriteMissingTempPixel(pDstTemp, pShtTemp, fullIdx);
				continue;
			}

			const int	 base	 = i * NBR_MAX;

			// 16点インデックスを一括ロード → gather（uint16→int32拡張）--------------------------
			__m512i		vIdx32	= _mm512_cvtepu16_epi32(_mm256_loadu_si256((__m256i*)&AN.nbr.pNbrIdx[base]));
			// マスクなし gather: 未使用レーン (k>=n) は BuildNbrTable で pNbrIdx[base+k]=0 に
			// クリアされる（Interpolation.cpp:307 付近）ので、必ず DT.fTemps[0] を読む。
			// alignedNum > 0 が成り立つ限り fTemps[0] は有効領域。実際の集計は mValid & mCount で
			// 後段で除外するため数値結果には影響しない。
			__m512		vT		= _mm512_i32gather_ps(vIdx32, DT.fTemps, 4);
			// 有効マスク：NaN除外 & n点以内--------------------------------------------------------
			__mmask16	mValid	= _mm512_cmp_ps_mask(vT, vT, _CMP_EQ_OQ);
			__mmask16	mCount	= (n >= 16) ? 0xFFFF : (uint16_t)((1u << n) - 1);
			__mmask16	mFinal	= mValid & mCount;
			if (mFinal == 0)
			{
				WriteMissingTempPixel(pDstTemp, pShtTemp, fullIdx);
				continue;
			}
				// pNbrW/pNbrAltW: float直接ロード（float版）またはuint16/int16→float変換（int版）----------
			__m512		vW, vAltW;
			if (AN.nbr.nNbrFloatMode & NBR_MODE_W_FLOAT)
			{
				vW    = _mm512_loadu_ps(&AN.nbr.pNbrWF   [base]);
				vAltW = _mm512_loadu_ps(&pAltWF[base]);
			}
			else
			{
				vW    = _mm512_mul_ps(
							_mm512_cvtepi32_ps(_mm512_cvtepu16_epi32(
								_mm256_loadu_si256((__m256i*)&AN.nbr.pNbrW[base]))),
							_mm512_set1_ps(1.0f / W_U16_SCALE));
				vAltW = _mm512_mul_ps(
							_mm512_cvtepi32_ps(_mm512_cvtepi16_epi32(
								_mm256_loadu_si256((__m256i*)&pAltW[base]))),
							_mm512_set1_ps(1.0f / ALTW_I16_SCALE));
			}
			// Tadj = T + AltW（lapse*altDiff事前計算済み）-----------------------------------------
			__m512		vTadj	= _mm512_add_ps(vT, vAltW);
			// sumNum = Σ(w * Tadj)、sumDen = Σ(w)------------------------------------------------
			__m512		vWm		= _mm512_maskz_mul_ps(mFinal, vW, vTadj);
			__m512		vWd		= _mm512_maskz_mul_ps(mFinal, vW, _mm512_set1_ps(1.0f));
			float		sumNum	= _mm512_reduce_add_ps(vWm);
			float		sumDen	= _mm512_reduce_add_ps(vWd);
			float		fVal	= (fabsf(sumDen) > fDenMin) ? (sumNum / sumDen) : NAN;
			if (bKrigingOK && fabsf(sumDen) < KRIGING_OK_FALLBACK_DEN)
			{
				const float coastPx = NbrGetCoastPx(AN, i);
				if (!CalcKrigingSFallbackValue(AN, DT.fTemps, base, n, mFinal, coastPx, fVal))
				{
					fVal = NAN;
				}
			}
			// 結果バッファ書き込み-----------------------------------------------------------------
			if (pDstTemp)
			{
				pDstTemp[fullIdx]	= fVal;
			}
			int16_t		sVal	= TempToI16(fVal);
			if (pShtTemp)
			{
				pShtTemp[fullIdx]	= sVal;
			}

			// 統計・面積カウント・確率の集計（共通カーネル、P3-1）--------------------------------
			// 欠測（INT16_MIN）は集計対象外（分離/並列パスと統一。旧実装は確率のみ欠測を
			// 誤カウントしていたが、本統一で解消）
			if (sVal != (int16_t)INT16_MIN)
			{
				const uint32_t	areaBits	= AN.area.pAreaMask ? AN.area.pAreaMask[fullIdx] : 0;
				CollectPixelStats(CCTX, fullIdx, sVal, areaBits);
			}
		} // end omp for

		// スレッドローカルヒストグラムをAN.stats.pTempHistBuf系にマージ==================================
		if (bTempHist)
		{
			#pragma omp critical
			{
				MergeTlStatToArrays(AN.stats.fTempMin, AN.stats.fTempMax,
									AN.stats.dTempSum, AN.stats.nTempCnt, tlStat);
			}
		}

		if (bTempHist && tlHist)
		{
			#pragma omp critical
			{
				// 中央値用（0.1℃/1000bins）: pTempHistBuf のみ AVX-512マージ ──────────-
				// エリア別（0～nHstAreas-1）
				const size_t nAreaBins = (size_t)nHstAreas * TEMP_HIST_BINS;
				MergeHistU32AVX512(AN.stats.pTempHistBuf, tlHist, nAreaBins);
				// 全域（tlHist[nHstAllIdx*BINS] → AN.stats.pTempHistBuf[AREA_DEF_MAX*BINS]）
				const size_t srcBase = (size_t)nHstAllIdx  * TEMP_HIST_BINS;
				const size_t dstBase = (size_t)AREA_DEF_MAX * TEMP_HIST_BINS;
				MergeHistU32AVX512(AN.stats.pTempHistBuf + dstBase, tlHist + srcBase, TEMP_HIST_BINS);

				// 出力用（0.5℃/200bins）: 5fine→1coarseダウンサンプルで Hour/Day/Mth/All へ ──-
				if (AN.stats.pTHistHourBuf)
				{
					// エリア別（0～nHstAreas-1）
					for (int a = 0; a < nHstAreas; a++)
					{
						const size_t	fBase	= (size_t)a * TEMP_HIST_BINS;
						const size_t	cBase	= (size_t)a * THIST_BINS;
						for (int cb = 0; cb < THIST_BINS; cb++)
						{
							const int    fb		= cb * 5;
							const uint32_t s	= tlHist[fBase+fb]   + tlHist[fBase+fb+1]
											 	+ tlHist[fBase+fb+2] + tlHist[fBase+fb+3]
											 	+ tlHist[fBase+fb+4];
							if (!s)
							{
								continue;
							}
							AN.stats.pTHistHourBuf[cBase+cb] += s;
							AN.stats.pTHistDayBuf [cBase+cb] += (uint64_t)s;
							AN.stats.pTHistMthBuf [cBase+cb] += (uint64_t)s;
							AN.stats.pTHistAllBuf [cBase+cb] += (uint64_t)s;
						}
					}
					// 全域
					const size_t cDstBase = (size_t)AREA_DEF_MAX * THIST_BINS;
					for (int cb = 0; cb < THIST_BINS; cb++)
					{
						const int    fb = cb * 5;
						const uint32_t s = tlHist[srcBase+fb]   + tlHist[srcBase+fb+1]
										 + tlHist[srcBase+fb+2] + tlHist[srcBase+fb+3]
										 + tlHist[srcBase+fb+4];
						if (!s) { continue; }
						AN.stats.pTHistHourBuf[cDstBase+cb] += s;
						AN.stats.pTHistDayBuf [cDstBase+cb] += (uint64_t)s;
						AN.stats.pTHistMthBuf [cDstBase+cb] += (uint64_t)s;
						AN.stats.pTHistAllBuf [cDstBase+cb] += (uint64_t)s;
					}
				}
			}
		}
		// tlAreaCntをAN.area.pAreaCntBufにマージ（2KB×スレッド数、criticalで十分）
		if (bAreaCnt)
		{
			#pragma omp critical
			{
				for (int ai = 0; ai <= AREA_DEF_MAX; ai++)
				{
					for (int c = 0; c < 16; c++)
					{
						AN.area.pAreaCntBuf[(size_t)ai * THR_DEF_MAX + c] += tlAreaCnt[ai][c];
					}
				}
			}
		}
	} // end omp parallel

	// 1ステップ分カウント（全陸地ピクセル共通スカラー。全点欠測の時刻は確率の分母に含めない）=====
	if (pCountsM && HasValidTempSurface(AN, AN.ring.idx_order[0]))
	{
		AN.prob.nValidM++;
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InterpolationMainMulti
// [機能]	N時刻分の補間をピクセルループを共有して一括処理（pNbr*テーブルをN時刻で再利用）
//			pNbr*はL3超のため1回ストリームしてN時刻分演算→帯域効率をN倍に改善
// [引数]	DEM			: DEMデータ
//			ppFTemps	: 各時刻の観測気温配列ポインタ [nBatch]（DT.pfTempsArr[0..nBatch-1]）
//			ppDst		: 各時刻の書き込み先mShtTempスロット [nBatch]
//			nBatch		: 並列時刻数
//			AN			: DataAnal（pNbr*テーブル参照）
//			CFG			: 補間設定
// [備考]	areaCnt・ヒストグラムはこの関数では収集しない（CalcBoundaryMaskAndCollectMultiで別途集計）
//			Barnes2Pass/TPS非対応（通常Barnes等のみ）
// [作成]	2026/04/12	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void InterpolationMainMulti(
	const DataDEM& DEM,
	float* const* ppFTemps,
	int16_t** ppDst,
	int nBatch,
	DataAnal& AN,
	const ConfigCore& CFG
)
{
	const float* pAltWF = (AN.nbr.pCurNbrAltWF) ? AN.nbr.pCurNbrAltWF : AN.nbr.pNbrAltWF;
	const int16_t* pAltW = (AN.nbr.pCurNbrAltW) ? AN.nbr.pCurNbrAltW : AN.nbr.pNbrAltW;
	const bool bKrigingOK = (AN.interp.method == INTERP_KRIGING_OK);
	const float fDenMin = (AN.interp.method == INTERP_SHEPARD) ? DEN_MIN_SHEPARD : DEN_MIN_STD;	// 重み合計の有効下限
	#pragma omp parallel for schedule(dynamic, 1024)
	for (int i = 0; i < AN.nLandCount; i++)
	{
		const int	n		= AN.nbr.pNbrN[i];
		const size_t fullIdx = AN.pLandToFull[i];
		if (n == 0)
		{
			for (int t = 0; t < nBatch; t++)
			{
				WriteMissingTempPixel(nullptr, ppDst[t], fullIdx);
			}
			continue;
		}

		const int	 base	 = i * NBR_MAX;

		// pNbr*を1回ロード（N時刻で共有）----------------------------------------------------------
		__m512i		vIdx32	= _mm512_cvtepu16_epi32(
									_mm256_loadu_si256(
										(__m256i*)&AN.nbr.pNbrIdx[base]));
		__m512		vW, vAltW;
			if (AN.nbr.nNbrFloatMode & NBR_MODE_W_FLOAT)
			{
				vW    = _mm512_loadu_ps(&AN.nbr.pNbrWF   [base]);
				vAltW = _mm512_loadu_ps(&pAltWF[base]);
			}
			else
			{
				vW    = _mm512_mul_ps(
									_mm512_cvtepi32_ps(_mm512_cvtepu16_epi32(
										_mm256_loadu_si256((__m256i*)&AN.nbr.pNbrW[base]))),
									_mm512_set1_ps(1.0f / W_U16_SCALE));
				vAltW = _mm512_mul_ps(
									_mm512_cvtepi32_ps(_mm512_cvtepi16_epi32(
										_mm256_loadu_si256((__m256i*)&pAltW[base]))),
									_mm512_set1_ps(1.0f / ALTW_I16_SCALE));
			}
		__mmask16	mCount	= (n >= 16) ? 0xFFFF : (uint16_t)((1u << n) - 1);

		// N時刻分を同一pNbr*データで処理-----------------------------------------------------------
		for (int t = 0; t < nBatch; t++)
		{
			__m512		vT		= _mm512_i32gather_ps(vIdx32, ppFTemps[t], 4);
			__mmask16	mValid	= _mm512_cmp_ps_mask(vT, vT, _CMP_EQ_OQ);
			__mmask16	mFinal	= mValid & mCount;
			// 欠測時はINT16_MINを明示書込し、リングバッファの前時刻残留値を防ぐ（逐次パスと統一、P2-1）
			if (mFinal == 0)
			{
				WriteMissingTempPixel(nullptr, ppDst[t], fullIdx);
				continue;
			}
			__m512		vTadj	= _mm512_add_ps(vT, vAltW);
			__m512		vWm		= _mm512_maskz_mul_ps(mFinal, vW, vTadj);
			__m512		vWd		= _mm512_maskz_mul_ps(mFinal, vW, _mm512_set1_ps(1.0f));
			float		sumNum	= _mm512_reduce_add_ps(vWm);
			float		sumDen	= _mm512_reduce_add_ps(vWd);
			float		fVal;
			if (bKrigingOK && fabsf(sumDen) < KRIGING_OK_FALLBACK_DEN)
			{
				const float coastPx = NbrGetCoastPx(AN, i);
				if (!CalcKrigingSFallbackValue(AN, ppFTemps[t], base, n, mFinal, coastPx, fVal))
				{
					if (ppDst[t])
					{
						ppDst[t][fullIdx] = (int16_t)INT16_MIN;
					}
					continue;
				}
			}
			else if (fabsf(sumDen) <= fDenMin)
			{
				if (ppDst[t])
				{
					ppDst[t][fullIdx] = (int16_t)INT16_MIN;
				}
				continue;
			}
			else
			{
				fVal = sumNum / sumDen;
			}
			if (ppDst[t])
			{
				ppDst[t][fullIdx] = TempToI16(fVal);
			}
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	EnsureWeightTableForStep
// [機能]	手法変更または時刻帯変化時に、補間重み・高度補正関連テーブルを必要分だけ更新する
// [引数]	DEM		: DEMデータ
//			DT		: AMeDASデータ
//			AN		: 解析バッファ
//			CFG		: 共通設定（ConfigCore）
// [戻値]	なし
// [備考]	TemperatureInterpolation / TemperatureInterpolationMulti の重複ロジックを統合。
//			Barnes2Pass/TPSはpNbrAltWを通らないため共通lapseキャッシュのみ更新する。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void EnsureWeightTableForStep(const DataDEM& DEM, DataAMeDAS& DT, DataAnal& AN, const ConfigCore& CFG)
{
	CHsCrono crST;
	crST.Reset();

	const InterpMethod	method			= AN.interp.method;
	const bool			bBandChanged	= (AN.lapse.nCurTimeBand != AN.lapse.nPrevTimeBand)
									   || (CFG.lapse.nLapseEstMode == 2 && AN.lapse.nCurHour != AN.lapse.nPrevHour)
									   || (CFG.terrain.nTerrainCorr > 0 && AN.lapse.nCurTerrainBand != AN.lapse.nPrevTerrainBand);

	if (AN.nbr.nPreMethod != method || bBandChanged)
	{
		if (method == INTERP_BARNES2PASS || method == INTERP_TPS)
		{
			UpdateLandLapseTable(DEM, DT, AN, CFG);
		}
		if (method != INTERP_BARNES2PASS && method != INTERP_TPS)
		{
			if (AN.nbr.nPreMethod != method)
			{
				BuildWeightTable(DEM, DT, AN, CFG);
			}
			else if (!SetAltWCacheCurrentBand(AN))
			{
				BuildAltWeightTable(DEM, DT, AN, CFG);
			}
		}
		AN.nbr.nPreMethod			= method;
		AN.lapse.nPrevHour			= AN.lapse.nCurHour;
		AN.lapse.nPrevTimeBand		= AN.lapse.nCurTimeBand;
		AN.lapse.nPrevTerrainBand	= AN.lapse.nCurTerrainBand;
	}
	g_TML.SetData(PROC_TM_ChangeAltParam, crST.msec());
}


//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	TemperatureInterpolationMulti
// [機能]	複数時刻（nBatch）を一括補間する並列パス。手法変更/時刻帯変化時の重み再計算を内包
// [引数]	DEM		: DEMデータ
//			DT		: AMeDASデータ（pfTempsArr に各時刻気温セット済み）
//			AN		: 解析バッファ（pNbr*参照、mShtTemp各スロット書込）
//			CFG		: 共通設定（ConfigCore）
//			pSlots	: 書込先mShtTempスロット番号配列 [nBatch]
//			nBatch	: 並列時刻数
// [戻値]	なし
// [備考]	Barnes2Pass/TPS非対応（通常Barnes等のみ）。areaCnt/Hist/Probは別途集計
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void TemperatureInterpolationMulti(
	const DataDEM& DEM,
	DataAMeDAS& DT,
	DataAnal& AN,
	const ConfigCore& CFG,
	const int* pSlots,
	int nBatch
)
{
	// 条件チェック=================================================================================
	if (nBatch <= 0)	{	return;		}

	// 手法変更 or 時刻帯変化時の BuildWeightTable（TemperatureInterpolation と同一ロジック）=========
	CHsCrono crST;
	EnsureWeightTableForStep(DEM, DT, AN, CFG);

	// ppFTemps / ppDst 配列構築====================================================================
	crST.Reset();
	float*   ppFTemps[SHTEMP_SLOTS_MAX];
	int16_t* ppDst   [SHTEMP_SLOTS_MAX];
	for (int t = 0; t < nBatch; t++)
	{
		ppFTemps[t]		= DT.pfTempsArr[t];
		ppDst[t]		= AN.ring.mShtTemp[pSlots[t]];
	}

	// 並列補間実行=================================================================================
	InterpolationMainMulti(DEM, ppFTemps, ppDst, nBatch, AN, CFG);
	g_TML.SetData(PROC_TM_TemperatureInterpolation, crST.msec());
	AN.nFgFlow = 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// InitTPS は VER.0.4.6.172 で InitInterpTPSWork（static）に統合し ChgInterpMethod 経由に一本化（5-B-6）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CalcBoundaryMaskCoreInt16
// [機能]	pSht（int16気温スライス）から pPacked へ境界マスクを生成する内部ヘルパー
//			気温場から各閾値の境界マスクを生成
//			x方向・y方向いずれかで閾値をまたぐピクセルを境界(1)とする
//			海・欠損はNODATA(0)
// [引数]	DEM		: DEMデータ（SeaMask参照）
//			AN		: DataAnal（nvThresholds参照）
//			CFG		: 共通設定（nCntThresholds参照）
//			pSht	: 参照する気温スライス（int16、HSS_GRD_FAC_TEMP倍、mShtTemp[...]）
//			pPacked	: 境界ビット書込先（uint16ビットパック）
// [戻値]  なし
// [作成]	2026/03/22	渡辺　裕朗
// [備考]	int16スライス版のSIMD実装
//			1999～2001年、1月
//			　　PROB_MODE    = 1
//			　　CENTROID     = 1
//			　　AREA_STAT    = 1
//			　　画像出力なし
//			全体 秒、CalcBoundaryMask平均msec.、TemperatureInterpolation平均msec.
//			CalcBoundaryMask()SIMD化前
//			北海道　： 77.025、 2.67、 27.22
//			日本全国：507.928、41.37、128.06
//			CalcBoundaryMask()SIMD化後
//			北海道　： 73.826、 1.79、 26.72
//			日本全国：470.254、26.76、127.76
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// AddAreaCntBelow は P3-1 で CollectPixelStats（共通集計カーネル）から共用するためファイル前方へ移動。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CalcBoundaryBits（static inline、VER.0.4.6.413、8-1）
// [機能]	1陸地ピクセルの等温線境界ビットを算出（中心と右/下隣で T<閾値 マスクをXOR）。
//			CalcBoundaryMaskCoreInt16 / CalcBoundaryMaskAndCollect / CalcBoundaryMaskAndCollectMulti の
//			3コピーを共通化。vThrI/mValid32 は呼出側がループ前に1回構築して渡す。
// [引数]	pSht     : 参照する気温スライス（int16、HSS_GRD_FAC_TEMP倍）
//			idx/x/y  : 対象ピクセルの全インデックス・列・行
//			nW/nH/nWA: グリッド幅/高/アライン幅
//			pSeaMask : 陸海マスク（1=陸）
//			sVal     : 中心ピクセル値（pSht[idx]、呼出側で INT16_MIN 除外済み前提）
//			vThrI    : int16×32 に展開した閾値（前半16本有効）
//			mValid32 : 有効閾値マスク
// [戻値]	境界ビット（bit c=閾値c の境界。右/下に有効近傍が無ければ 0）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline uint16_t CalcBoundaryBits(
	const int16_t* pSht, size_t idx, int x, int y,
	int nW, int nH, int nWA, const uint8_t* pSeaMask,
	int16_t sVal, __m512i vThrI, __mmask32 mValid32)
{
	const bool has_x = (x + 1 < nW) && pSht[idx + 1]   != INT16_MIN && pSeaMask[idx + 1];
	const bool has_y = (y + 1 < nH) && pSht[idx + nWA] != INT16_MIN && pSeaMask[idx + nWA];
	if (!has_x && !has_y)
	{
		return 0;
	}
	// lo: sVal < thr[c] → bit c（前半16bit = 閾値0〜15）
	const __mmask32	lo32	= _mm512_mask_cmplt_epi16_mask(mValid32, _mm512_set1_epi16(sVal), vThrI);
	const uint16_t	lo		= (uint16_t)(lo32 & 0xFFFF);
	uint16_t		bits	= 0;
	if (has_x)
	{
		const __mmask32	lx32	= _mm512_mask_cmplt_epi16_mask(mValid32, _mm512_set1_epi16(pSht[idx + 1]), vThrI);
		bits |= (uint16_t)(lo ^ (lx32 & 0xFFFF));
	}
	if (has_y)
	{
		const __mmask32	ly32	= _mm512_mask_cmplt_epi16_mask(mValid32, _mm512_set1_epi16(pSht[idx + nWA]), vThrI);
		bits |= (uint16_t)(lo ^ (ly32 & 0xFFFF));
	}
	return bits;
}

static void CalcBoundaryMaskCoreInt16(const DataDEM& DEM, const DataAnal& AN, const ConfigCore& CFG,
									  const int16_t* pSht, uint16_t* pPacked)
{
	const int	nWA		= DEM.nAlignedWidth;
	const int	nW		= DEM.nWidth;
	const int	nH		= DEM.nHeight;
	const int	nThr	= CFG.threshold.nCntThresholds;

	memset(pPacked, 0, DEM.total_allocated_pix * sizeof(uint16_t));

	// 閾値をint16に変換（HSS_GRD_FAC_TEMP=500、精度0.002℃）
	// 余剰レーンはSHRT_MAX（比較に影響しない）
	alignas(64) int16_t thrI16[32] = {};
	for (int c = 0; c < 32; c++)
	{
		thrI16[c] = (c < nThr) ? AN.ring.nvThresholdsScaled[c] : INT16_MAX;
	}
	// AVX-512で16閾値を一括保持（int16×32→2本のzmm）
	// 前半16本（zmm0）のみ使用（nThr≦16）
	const __m512i vThrI = _mm512_loadu_si512((__m512i*)thrI16);
	// 有効閾値マスク
	const __mmask32 mValid32 = (nThr >= 16)
								? 0x0000FFFF
								: (uint32_t)((1u << nThr) - 1);

	// pLandToFull で陸地ピクセルのみループ
	#pragma omp parallel for schedule(dynamic, 1024)
	for (int i = 0; i < AN.nLandCount; i++)
	{
		const size_t  idx = AN.pLandToFull[i];
		const int16_t T   = pSht[idx];
		if (T == INT16_MIN) 	// 無効値
		{
			continue;
		}
		const int x = (int)(idx % nWA);
		const int y = (int)(idx / nWA);
		pPacked[idx] = CalcBoundaryBits(pSht, idx, x, y, nW, nH, nWA, DEM.pSeaMask, T, vThrI, mValid32);
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]  CalcBoundaryMaskAndCollect
// [機能]  気温場からエリア集計（AreaCnt/Hist/Prob）を実行。WITH_MASK時のみ各閾値の境界マスクも同時生成
//		   x方向・y方向いずれかで閾値をまたぐピクセルを境界(1)とする / 海・欠損はNODATA(0)
// [引数]  DEM	    : DEMデータ（SeaMask参照）
//		   AN	    : DataAnal（pShtTemp読込、mBoundPacked[idx_order[0]]書込）
//		   CFG	    : 実行時設定情報
//		   nCollectMode : BOUNDARY_COLLECT_WITH_MASK=マスク+集計、BOUNDARY_COLLECT_STATS_ONLY=集計のみ
// [戻値]  なし
// [備考]  BOUNDARY_COLLECT_STATS_ONLY は逐次B2P/TPS用。境界マスクは外側で CalcBoundaryMaskOnly() が生成する
// [作成]	2026/03/22	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CalcBoundaryMaskOnly
// [機能]	mShtTemp[idx_order[0]] から mBoundPacked[idx_order[0]] のみ更新する
// [備考]	逐次補間パスでは InterpolationMain が面積/ヒストグラム/確率を既に集計済みのため、
//			CalcBoundaryMaskAndCollect を呼ぶと二重集計になる。境界系出力用にマスクだけ更新する。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void CalcBoundaryMaskOnly(const DataDEM& DEM, DataAnal& AN, const ConfigCore& CFG)
{
	if (!AN.ring.mBoundPacked[0])					{	return;		}
	if (!AN.ring.mShtTemp[AN.ring.idx_order[0]])		{	return;		}

	CHsCrono crST;
	crST.Reset();

	CalcBoundaryMaskCoreInt16(DEM, AN, CFG, AN.ring.mShtTemp[AN.ring.idx_order[0]], AN.ring.mBoundPacked[AN.ring.idx_order[0]]);
	g_TML.SetData(PROC_TM_CalcBoundaryMaskAndCollect, crST.msec());
}

void CalcBoundaryMaskAndCollect(const DataDEM& DEM, DataAnal& AN, const ConfigCore& CFG, BoundaryCollectMode nCollectMode)
{
	// 実行チェック=================================================================================
	// ※mBoundPacked==NULLでもAreaCnt/TempHist/Prob集計は実行が必要なため
	//   全フラグをここで評価し、何もすることがない場合のみ早期リターン
	const bool		bWithMask	= (nCollectMode == BOUNDARY_COLLECT_WITH_MASK);
	const bool		bBoundMask	= (AN.ring.mBoundPacked[0] != nullptr) && bWithMask;	// STATS_ONLYなら集計のみ（8-5統一）
	const bool		bAreaCnt	= (AN.area.pAreaCntBuf != nullptr);
	const bool		bHist		= (AN.stats.pTempHistBuf && AN.area.pTlHistPool);
	const bool		bProb		= (AN.prob.pCountsM != nullptr);
	if (!bBoundMask && !bAreaCnt && !bHist && !bProb)
	{
		return;
	}

	// 実装本体=====================================================================================
	CHsCrono crALL;
	crALL.Reset();
	CHsCrono crST;

	const int		nWA			= DEM.nAlignedWidth;
	const int		nW			= DEM.nWidth;
	const int		nH			= DEM.nHeight;
	const int		nThr		= CFG.threshold.nCntThresholds;
	const int16_t*	pSht		= AN.ring.mShtTemp[AN.ring.idx_order[0]];
	// STATS_ONLY（B2P/TPS逐次）時 bBoundMask=false となり pPacked=nullptr＝集計のみ。境界マスクは外側 CalcBoundaryMaskOnly で一律生成（8-5統一）
	uint16_t*		pPacked		= bBoundMask ? AN.ring.mBoundPacked[AN.ring.idx_order[0]] : nullptr;

	const bool		bAreaMask	= (AN.area.pAreaMask != nullptr);
	// 確率のlo/hi方向判定はCollectPixelStats（カーネル）内のnAnalProb分岐に集約（P3-1）

	// ① 各バッファ初期化==========================================================================
	if (pPacked)
	{
		memset(pPacked, 0, DEM.total_allocated_pix * sizeof(uint16_t));
	}
	if (bAreaCnt)
	{
		memset(AN.area.pAreaCntBuf, 0, (size_t)OBTAIN_AREA * THR_DEF_MAX * sizeof(uint32_t));
	}

	const int		nHstAreas		= CFG.area.nAreas;
	const int		nHstAllIdx		= nHstAreas;					// tlHist内の全域インデックス
	const size_t	histSzActual	= (size_t)(nHstAreas + 1) * TEMP_HIST_BINS;
	if (bHist)
	{
		memset(AN.area.pTlHistPool, 0, (size_t)AN.area.nTlHistThreads * histSzActual * sizeof(uint32_t));
		// 時別直接統計リセット（CalcBoundaryMaskAndCollect冒頭で各ステップ前にリセット）
		for (int a = 0; a < OBTAIN_AREA; a++)
		{
			AN.stats.fTempMin[a] = FLT_MAX;	AN.stats.fTempMax[a] = -FLT_MAX;
			AN.stats.dTempSum[a] = 0.0;		AN.stats.nTempCnt[a] = 0;
		}
	}

	// ② AVX-512 閾値ベクトル準備（CalcBoundaryMaskCoreInt16 と同一）==============================
	alignas(64) int16_t thrI16[32] = {};
	for (int c = 0; c < 32; c++)
	{
		thrI16[c] = (c < nThr) ? AN.ring.nvThresholdsScaled[c] : INT16_MAX;
	}
	const __m512i   vThrI    = _mm512_loadu_si512((__m512i*)thrI16);
	const __mmask32 mValid32 = (nThr >= 16) ? 0x0000FFFF : (uint32_t)((1u << nThr) - 1);

	// ③ 並列ループ（pSht・pAreaMask を1回ずつ読む）===============================================
	#pragma omp parallel
	{
		uint32_t  tlAreaCnt[OBTAIN_AREA][THR_DEF_MAX] = {};
		uint32_t* tlHist	= bHist
							? AN.area.pTlHistPool + (size_t)omp_get_thread_num() * histSzActual
							: nullptr;
		// 気温統計スレッドローカル（bHist と同条件）
		TlStat	tlStat[OBTAIN_AREA];
		if (bHist)
		{
			InitTlStat(tlStat, OBTAIN_AREA);
		}
		// 集計カーネルコンテキスト（ループ不変、P3-1）------------------------------------------------
		CollectCtx	CCTX;
		CCTX.tlHist			= tlHist;
		CCTX.tlStat			= bHist ? tlStat : nullptr;
		CCTX.tlAreaCnt		= bAreaCnt ? &tlAreaCnt[0][0] : nullptr;
		CCTX.nHstAreas		= nHstAreas;
		CCTX.thrScaled		= AN.ring.nvThresholdsScaled;
		CCTX.nThr			= nThr;
		CCTX.nAnalProb		= CFG.anal.nAnalProb;
		CCTX.pCountsM		= bProb ? AN.prob.pCountsM : nullptr;
		CCTX.pValidM		= AN.prob.pValidM;

		#pragma omp for schedule(static)
		for (int i = 0; i < AN.nLandCount; i++)
		{
			const size_t  idx  = AN.pLandToFull[i];
			const int16_t sVal = pSht[idx];
			if (sVal == INT16_MIN)
			{
				continue;
			}

			const int	x		= (int)(idx % nWA);
			const int	y		= (int)(idx / nWA);

			// LoopTask1:CalcBoundaryMask（mBoundPacked確保時のみ、共通ヘルパへ集約 8-1）-----------
			if (pPacked)
			{
				pPacked[idx] = CalcBoundaryBits(pSht, idx, x, y, nW, nH, nWA, DEM.pSeaMask, sVal, vThrI, mValid32);
			}

			// LoopTask2:統計・面積カウント・確率の集計（共通カーネル、P3-1）-----------------------
			const uint32_t areaBits = bAreaMask ? AN.area.pAreaMask[idx] : 0;
			CollectPixelStats(CCTX, idx, sVal, areaBits);
		}

		// AreaCnt スレッドローカル → pAreaCntBuf マージ-------------------------------------------
		if (bAreaCnt)
		{
			#pragma omp critical
			{
				for (int a = 0; a < CFG.area.nAreas; a++)
				{
					for (int c = 0; c < nThr; c++)
					{
						AN.area.pAreaCntBuf[(size_t)a * THR_DEF_MAX + c] += tlAreaCnt[a][c];
					}
				}
				for (int c = 0; c < nThr; c++)
				{
					AN.area.pAreaCntBuf[(size_t)AREA_DEF_MAX * THR_DEF_MAX + c] += tlAreaCnt[AREA_DEF_MAX][c];
				}
			}
		}
		// TempStat スレッドローカル → AN マージ------------------------------------------------
		if (bHist)
		{
			#pragma omp critical
			{
				MergeTlStatToArrays(AN.stats.fTempMin, AN.stats.fTempMax,
									AN.stats.dTempSum, AN.stats.nTempCnt, tlStat);
			}
		}
	} // end omp parallel

	// ④ Hist スレッドローカル → pTempHistBuf マージ（スレッドループ×AVX-512加算）===============
	if (bHist)
	{
		for (int tid = 0; tid < AN.area.nTlHistThreads; tid++)
		{
			const uint32_t*	tlHist		= AN.area.pTlHistPool + (size_t)tid * histSzActual;
			const size_t	nAreaBins	= (size_t)nHstAreas * TEMP_HIST_BINS;
			MergeHistU32AVX512(AN.stats.pTempHistBuf, tlHist, nAreaBins);
			const size_t	srcBase		= (size_t)nHstAllIdx  * TEMP_HIST_BINS;
			const size_t	dstBase		= (size_t)AREA_DEF_MAX * TEMP_HIST_BINS;
			MergeHistU32AVX512(AN.stats.pTempHistBuf + dstBase, tlHist + srcBase, TEMP_HIST_BINS);
		}

		// ⑤ pTempHistBuf→ 出力用バッファダウンサンプル===========================================
		// （0.1℃/1000bins）→（0.5℃/200bins）
		if (AN.stats.pTHistHourBuf)
		{
			for (int a = 0; a < nHstAreas; a++)
			{
				const size_t fBase = (size_t)a * TEMP_HIST_BINS;
				const size_t cBase = (size_t)a * THIST_BINS;
				for (int cb = 0; cb < THIST_BINS; cb++)
				{
					const int      fb = cb * 5;
					const uint32_t s  = AN.stats.pTempHistBuf[fBase+fb]   + AN.stats.pTempHistBuf[fBase+fb+1]
									  + AN.stats.pTempHistBuf[fBase+fb+2] + AN.stats.pTempHistBuf[fBase+fb+3]
									  + AN.stats.pTempHistBuf[fBase+fb+4];
					if (!s)
					{
						continue;
					}
					AN.stats.pTHistHourBuf[cBase+cb] += s;
					AN.stats.pTHistDayBuf [cBase+cb] += (uint64_t)s;
					AN.stats.pTHistMthBuf [cBase+cb] += (uint64_t)s;
					AN.stats.pTHistAllBuf [cBase+cb] += (uint64_t)s;
				}
			}
			const size_t fBaseAll = (size_t)AREA_DEF_MAX * TEMP_HIST_BINS;
			const size_t cBaseAll = (size_t)AREA_DEF_MAX * THIST_BINS;
			for (int cb = 0; cb < THIST_BINS; cb++)
			{
				const int      fb = cb * 5;
				const uint32_t s  = AN.stats.pTempHistBuf[fBaseAll+fb]   + AN.stats.pTempHistBuf[fBaseAll+fb+1]
								  + AN.stats.pTempHistBuf[fBaseAll+fb+2] + AN.stats.pTempHistBuf[fBaseAll+fb+3]
								  + AN.stats.pTempHistBuf[fBaseAll+fb+4];
				if (!s) { continue; }
				AN.stats.pTHistHourBuf[cBaseAll+cb] += s;
				AN.stats.pTHistDayBuf [cBaseAll+cb] += (uint64_t)s;
				AN.stats.pTHistMthBuf [cBaseAll+cb] += (uint64_t)s;
				AN.stats.pTHistAllBuf [cBaseAll+cb] += (uint64_t)s;
			}
		}
	}

	// 1ステップ分カウント（全陸地ピクセル共通スカラー。全点欠測の時刻は確率の分母に含めない）=====
	if (bProb && HasValidTempSurface(AN, AN.ring.idx_order[0]))
	{
		AN.prob.nValidM++;
	}
	// 事後処理=====================================================================================
	g_TML.SetData(PROC_TM_CalcBoundaryMaskAndCollect, crALL.msec());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CalcBoundaryMaskAndCollectMulti
// [機能]	CalcBoundaryMaskAndCollect の N 時刻同時処理版
//			nBatch 個のスロットを 1 並列ループで処理し、pCountsM/nValidM を一括更新する。
//			各スロットのAreaCnt/TempHistはpMultiAreaCntPool/pMultiTempHistPoolに格納する。
//			処理後 AN.multi.Activate()（nMultiSubStep=0）状態にセットする。
// [引数]	DEM         : DEMデータ
//			AN          : DataAnal（mShtTemp/mBoundPacked/pMultiXxxPool 参照）
//			CFG         : 共通設定
//			pBatchSlots : 処理するスロット番号配列 [nBatch]
//			nBatch      : バッチ数（1 以上 nParallelSlices 以下）
// [戻値]	なし
// [備考]	CalcAreaStat を本関数の後に呼ぶこと（pBoundPackedとpMultiAreaCntPoolが必要）
//			OutputTempStatHour/OutputTempHistHour は AN.multi.SubStep() でプールを切り替えて参照する
// [作成]	2026/04/17	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void CalcBoundaryMaskAndCollectMulti(const DataDEM& DEM, DataAnal& AN, const ConfigCore& CFG, const int* pBatchSlots, int nBatch)
{
	// 実行チェック=================================================================================
	const bool		bBoundMask	= HasBoundaryMaskSurface(AN);
	const bool		bAreaCnt	= HasMultiAreaCntPool(AN);
	const bool		bHist		= HasMultiTempHistPool(AN);
	const bool		bProb		= HasMonthlyProbCounts(AN);
	if (!bBoundMask && !bAreaCnt && !bHist && !bProb)
	{
		AN.multi.Deactivate();
		return;
	}

	// 実装本体=====================================================================================
	CHsCrono crALL;
	crALL.Reset();

	const int		nWA		= DEM.nAlignedWidth;
	const int		nW		= DEM.nWidth;
	const int		nH		= DEM.nHeight;
	const int		nThr	= CFG.threshold.nCntThresholds;
	const size_t	nPix	= DEM.total_allocated_pix;

	// 各バッチスロットへのポインタ準備=============================================================
	const int16_t*	pShts[SHTEMP_SLOTS_MAX]		= {};
	uint16_t*		pPackeds[SHTEMP_SLOTS_MAX]	= {};
	for (int b = 0; b < nBatch; b++)
	{
		pShts[b]	= AN.ring.mShtTemp[pBatchSlots[b]];
		pPackeds[b]	= bBoundMask ? AN.ring.mBoundPacked[pBatchSlots[b]] : nullptr;
	}

	const bool		bAreaMask	= (AN.area.pAreaMask != nullptr);
	const bool		bAreaBits	= bBoundMask && bAreaCnt;	// CalcAreaStat用の境界の有無・欠測数も集計する

	const int		nHstAreas	= CFG.area.nAreas;
	const int		nHstAllIdx	= nHstAreas;
	const size_t	histSzStep	= (size_t)(nHstAreas + 1) * TEMP_HIST_BINS;	// スレッド単位サイズ
	const int		nMaxThr		= AN.area.nTlHistThreads;

	// ① 各バッファ初期化==========================================================================
	for (int b = 0; b < nBatch; b++)
	{
		if (pPackeds[b])
		{
			memset(pPackeds[b], 0, nPix * sizeof(uint16_t));
		}
		if (bAreaCnt)
		{
			memset(AN.multi.pMultiAreaCntPool + (size_t)b * OBTAIN_AREA * THR_DEF_MAX, 0,
				   OBTAIN_AREA * THR_DEF_MAX * sizeof(uint32_t));
		}
	}
	if (bHist)
	{
		memset(AN.multi.pMultiTlHistPool, 0,
			   (size_t)nBatch * nMaxThr * histSzStep * sizeof(uint32_t));
	}
	const bool bStat = bHist && HasMultiTempStatPool(AN);
	if (bStat)
	{
		const size_t statSz = (size_t)nBatch * OBTAIN_AREA;
		for (size_t k = 0; k < statSz; k++)
		{
			AN.multi.pMultiTempMinPool[k] = FLT_MAX;
			AN.multi.pMultiTempMaxPool[k] = -FLT_MAX;
			AN.multi.pMultiTempSumPool[k] = 0.0;
			AN.multi.pMultiTempCntPool[k] = 0;
		}
	}

	// ② AVX-512 閾値ベクトル準備（CalcBoundaryMaskAndCollect と同一）=============================
	alignas(64) int16_t thrI16[32] = {};
	for (int c = 0; c < 32; c++)
	{
		thrI16[c] = (c < nThr) ? AN.ring.nvThresholdsScaled[c] : INT16_MAX;
	}
	const __m512i	vThrI		= _mm512_loadu_si512((__m512i*)thrI16);
	const __mmask32	mValid32	= (nThr >= 16) ? 0x0000FFFF : (uint32_t)((1u << nThr) - 1);
	const __m256i	vThrHalf	= _mm512_castsi512_si256(vThrI);	// 閾値は16個以下なので前半だけ使う
	const __m256i	vOne		= _mm256_set1_epi16(1);

	AN.multi.bAreaBitsReady		= bAreaBits;
	memset(AN.multi.aBoundBits, 0, sizeof(AN.multi.aBoundBits));
	memset(AN.multi.aMissCnt,   0, sizeof(AN.multi.aMissCnt));

	// ③ 並列ループ（pShts[b] × nBatch を 1 パスで処理）==========================================
	#pragma omp parallel
	{
		const int	tid		= omp_get_thread_num();

		// スレッドローカル areaCnt ヒープ確保（OBTAIN_AREA×16×nBatch）---------------------------
		uint32_t*	tlAreaCnt	= bAreaCnt
			? (uint32_t*)_mm_malloc((size_t)nBatch * OBTAIN_AREA * THR_DEF_MAX * sizeof(uint32_t), 64)
			: nullptr;
		if (tlAreaCnt)
		{
			memset(tlAreaCnt, 0, (size_t)nBatch * OBTAIN_AREA * THR_DEF_MAX * sizeof(uint32_t));
		}
		// スレッドローカル TempStat ヒープ確保（nBatch×OBTAIN_AREA、共通 TlStat を使用 P3-1）----
		TlStat*	tlStat	= bStat
			? (TlStat*)_mm_malloc((size_t)nBatch * OBTAIN_AREA * sizeof(TlStat), 64)
			: nullptr;
		if (tlStat)
		{
			InitTlStat(tlStat, nBatch * OBTAIN_AREA);
		}
		// エリア別の境界の有無・欠測数（CalcAreaStat用）-----------------------------------------
		uint16_t	tlBoundBits[SHTEMP_SLOTS_MAX][OBTAIN_AREA]	= {};
		uint32_t	tlMissCnt[SHTEMP_SLOTS_MAX][OBTAIN_AREA]	= {};
		// 集計カーネルコンテキスト（バッチ別、ループ不変、P3-1）----------------------------------
		CollectCtx	vCCTX[SHTEMP_SLOTS_MAX];
		for (int b = 0; b < nBatch; b++)
		{
			vCCTX[b].tlHist			= bHist
									? AN.multi.pMultiTlHistPool + ((size_t)b * nMaxThr + tid) * histSzStep
									: nullptr;
			vCCTX[b].tlStat			= tlStat ? tlStat + (size_t)b * OBTAIN_AREA : nullptr;
			vCCTX[b].tlAreaCnt		= tlAreaCnt ? tlAreaCnt + (size_t)b * OBTAIN_AREA * THR_DEF_MAX : nullptr;
			vCCTX[b].nHstAreas		= nHstAreas;
			vCCTX[b].thrScaled		= AN.ring.nvThresholdsScaled;
			vCCTX[b].nThr			= nThr;
			vCCTX[b].nAnalProb		= CFG.anal.nAnalProb;
			vCCTX[b].pCountsM		= nullptr;		// 確率は下のループで全時刻をまとめて数える
			vCCTX[b].pValidM		= nullptr;
		}

		#pragma omp for schedule(static)
		// 陸地ピクセルのみ解析---------------------------------------------------------------------
		for (int i = 0; i < AN.nLandCount; i++)
		{
			const size_t	idx			= AN.pLandToFull[i];
			const int		x			= (int)(idx % nWA);
			const int		y			= (int)(idx / nWA);
			const uint32_t	areaBits	= bAreaMask ? AN.area.pAreaMask[idx] : 0;
			__m256i			vCntLo		= _mm256_setzero_si256();	// 閾値別: T<閾値 の時刻数
			int				nVal		= 0;						// 有効な時刻数

			// 複数時間の同時解析-------------------------------------------------------------------
			for (int b = 0; b < nBatch; b++)
			{
				const int16_t sVal = pShts[b][idx];
				if (sVal == INT16_MIN)
				{
					if (bAreaBits)
					{
						AddAreaBits(tlBoundBits[b], tlMissCnt[b], areaBits, 0, true);
					}
					continue;
				}

				// LoopTask1:CalcBoundaryMask（mBoundPacked確保時のみ、共通ヘルパへ集約 8-1）-------
				if (pPackeds[b])
				{
					const uint16_t	nBits	= CalcBoundaryBits(pShts[b], idx, x, y, nW, nH, nWA, DEM.pSeaMask, sVal, vThrI, mValid32);
					pPackeds[b][idx] = nBits;
					if (nBits && bAreaBits)
					{
						AddAreaBits(tlBoundBits[b], tlMissCnt[b], areaBits, nBits, false);
					}
				}

				// LoopTask2:統計・面積カウントの集計（共通カーネル、P3-1）-------------------------
				CollectPixelStats(vCCTX[b], idx, sVal, areaBits);

				// LoopTask3:確率（全時刻分を数えてから、画素ごとに1回だけ加算する）----------------
				if (bProb)
				{
					const __mmask16	mLo	= _mm256_mask_cmplt_epi16_mask((__mmask16)mValid32, _mm256_set1_epi16(sVal), vThrHalf);
					vCntLo = _mm256_mask_add_epi16(vCntLo, mLo, vCntLo, vOne);
					nVal++;
				}
			}
			// 確率カウント面への加算（nAnalProb=2は T>=閾値 の時刻数＝有効な時刻数－lo）-----------
			if (nVal > 0)
			{
				uint16_t*		pCnt	= AN.prob.pCountsM + idx * nThr;
				const __m256i	vAdd	= (CFG.anal.nAnalProb == 2) ? _mm256_sub_epi16(_mm256_set1_epi16((short)nVal), vCntLo) : vCntLo;
				const __m256i	vOld	= _mm256_maskz_loadu_epi16((__mmask16)mValid32, pCnt);
				_mm256_mask_storeu_epi16(pCnt, (__mmask16)mValid32, _mm256_add_epi16(vOld, vAdd));
				if (AN.prob.pValidM)
				{
					AN.prob.pValidM[idx] += (uint16_t)nVal;
				}
			}
		}

		// エリア別の境界の有無・欠測数のマージ-----------------------------------------------------
		if (bAreaBits)
		{
			#pragma omp critical
			{
				for (int b = 0; b < nBatch; b++)
				{
					for (int a = 0; a < OBTAIN_AREA; a++)
					{
						AN.multi.aBoundBits[b][a]	|= tlBoundBits[b][a];
						AN.multi.aMissCnt[b][a]		+= tlMissCnt[b][a];
					}
				}
			}
		}
		// AreaCnt スレッドローカル → pMultiAreaCntPool マージ-------------------------------------
		if (bAreaCnt && tlAreaCnt)
		{
			#pragma omp critical
			{
				for (int b = 0; b < nBatch; b++)
				{
					uint32_t*		dst	= AN.multi.pMultiAreaCntPool + (size_t)b * OBTAIN_AREA * THR_DEF_MAX;
					const uint32_t*	src	= tlAreaCnt + (size_t)b * OBTAIN_AREA * THR_DEF_MAX;
					for (int a = 0; a < CFG.area.nAreas; a++)
					{
						for (int c = 0; c < nThr; c++)
						{
							dst[(size_t)a * THR_DEF_MAX + c] += src[(size_t)a * THR_DEF_MAX + c];
						}
					}
					for (int c = 0; c < nThr; c++)
					{
						dst[(size_t)AREA_DEF_MAX * THR_DEF_MAX + c] += src[(size_t)AREA_DEF_MAX * THR_DEF_MAX + c];
					}
				}
			}
			_mm_free(tlAreaCnt);
		}
		// TempStat スレッドローカル → pMultiTempXxxPool マージ-----------------------------------
		if (bStat && tlStat)
		{
			#pragma omp critical
			{
				for (int b = 0; b < nBatch; b++)
				{
					MergeTlStatToArrays(AN.multi.pMultiTempMinPool + (size_t)b * OBTAIN_AREA,
										AN.multi.pMultiTempMaxPool + (size_t)b * OBTAIN_AREA,
										AN.multi.pMultiTempSumPool + (size_t)b * OBTAIN_AREA,
										AN.multi.pMultiTempCntPool + (size_t)b * OBTAIN_AREA,
										tlStat + (size_t)b * OBTAIN_AREA);
				}
			}
			_mm_free(tlStat);
		}
	} // end omp parallel

	// ④ Hist スレッドローカル → pMultiTempHistPool マージ（バッチ別）============================
	if (bHist)
	{
		for (int b = 0; b < nBatch; b++)
		{
			uint32_t*		dstHist		= AN.multi.pMultiTempHistPool
										+ (size_t)b * OBTAIN_AREA * TEMP_HIST_BINS;
			memset(dstHist, 0, (size_t)OBTAIN_AREA * TEMP_HIST_BINS * sizeof(uint32_t));
			const size_t	nAreaBins	= (size_t)nHstAreas * TEMP_HIST_BINS;

			for (int tid = 0; tid < nMaxThr; tid++)
			{
				const uint32_t* tlHist	= AN.multi.pMultiTlHistPool
										+ ((size_t)b * nMaxThr + tid) * histSzStep;
				// エリア別マージ-------------------------------------------------------------------
				MergeHistU32AVX512(dstHist, tlHist, nAreaBins);
				// 全域マージ-----------------------------------------------------------------------
				const size_t srcBase = (size_t)nHstAllIdx  * TEMP_HIST_BINS;
				const size_t dstBase = (size_t)AREA_DEF_MAX * TEMP_HIST_BINS;
				MergeHistU32AVX512(dstHist + dstBase, tlHist + srcBase, TEMP_HIST_BINS);
			}
		}

		// ⑤ pMultiTempHistPool → pMultiTHistHourPool ダウンサンプル + Day/Mth/All 累積===========
		if (AN.multi.pMultiTHistHourPool)
		{
			for (int b = 0; b < nBatch; b++)
			{
				const uint32_t*	srcHist		= AN.multi.pMultiTempHistPool
											+ (size_t)b * OBTAIN_AREA * TEMP_HIST_BINS;
				uint32_t*		dstHour		= AN.multi.pMultiTHistHourPool
											+ (size_t)b * OBTAIN_AREA * THIST_BINS;
				memset(dstHour, 0, (size_t)OBTAIN_AREA * THIST_BINS * sizeof(uint32_t));

				for (int a = 0; a < nHstAreas; a++)
				{
					const size_t fBase = (size_t)a * TEMP_HIST_BINS;
					const size_t cBase = (size_t)a * THIST_BINS;
					for (int cb = 0; cb < THIST_BINS; cb++)
					{
						const int		fb	= cb * 5;
						const uint32_t	s	= srcHist[fBase+fb]   + srcHist[fBase+fb+1]
											+ srcHist[fBase+fb+2] + srcHist[fBase+fb+3]
											+ srcHist[fBase+fb+4];
						if (!s)
						{
							continue;
						}
						dstHour[cBase + cb] += s;
					}
				}
				// 全域スロット
				{
					const size_t fBase = (size_t)AREA_DEF_MAX * TEMP_HIST_BINS;
					const size_t cBase = (size_t)AREA_DEF_MAX * THIST_BINS;
					for (int cb = 0; cb < THIST_BINS; cb++)
					{
						const int		fb	= cb * 5;
						const uint32_t	s	= srcHist[fBase+fb]   + srcHist[fBase+fb+1]
											+ srcHist[fBase+fb+2] + srcHist[fBase+fb+3]
											+ srcHist[fBase+fb+4];
						if (!s)
						{
							continue;
						}
						dstHour[cBase + cb] += s;
					}
				}
				// Day/Mth/All 累積（CalcBoundaryMaskAndCollect の⑤と同様）
				if (AN.stats.pTHistDayBuf && AN.stats.pTHistMthBuf && AN.stats.pTHistAllBuf)
				{
					for (int a = 0; a < nHstAreas; a++)
					{
						const size_t cBase = (size_t)a * THIST_BINS;
						for (int cb = 0; cb < THIST_BINS; cb++)
						{
							if (dstHour[cBase + cb])
							{
								AN.stats.pTHistDayBuf[cBase + cb] += (uint64_t)dstHour[cBase + cb];
								AN.stats.pTHistMthBuf[cBase + cb] += (uint64_t)dstHour[cBase + cb];
								AN.stats.pTHistAllBuf[cBase + cb] += (uint64_t)dstHour[cBase + cb];
							}
						}
					}
					const size_t cBaseAll = (size_t)AREA_DEF_MAX * THIST_BINS;
					for (int cb = 0; cb < THIST_BINS; cb++)
					{
						if (dstHour[cBaseAll + cb])
						{
							AN.stats.pTHistDayBuf[cBaseAll + cb] += (uint64_t)dstHour[cBaseAll + cb];
							AN.stats.pTHistMthBuf[cBaseAll + cb] += (uint64_t)dstHour[cBaseAll + cb];
							AN.stats.pTHistAllBuf[cBaseAll + cb] += (uint64_t)dstHour[cBaseAll + cb];
						}
					}
				}
				// Day/Mth/All 直接統計累積（per-slotの値をglobalバッファへ）
				if (bStat)
				{
					const float*  sMin = AN.multi.pMultiTempMinPool + (size_t)b * OBTAIN_AREA;
					const float*  sMax = AN.multi.pMultiTempMaxPool + (size_t)b * OBTAIN_AREA;
					const double* sSum = AN.multi.pMultiTempSumPool + (size_t)b * OBTAIN_AREA;
					const int*    sCnt = AN.multi.pMultiTempCntPool + (size_t)b * OBTAIN_AREA;
					for (int a = 0; a <= AREA_DEF_MAX; a++)
					{
						if (sCnt[a] > 0)
						{
							if (sMin[a] < AN.stats.fTempMinDay[a])	{ AN.stats.fTempMinDay[a] = sMin[a]; }
							if (sMax[a] > AN.stats.fTempMaxDay[a])	{ AN.stats.fTempMaxDay[a] = sMax[a]; }
							AN.stats.dTempSumDay[a] += sSum[a];		AN.stats.nTempCntDay[a] += sCnt[a];
							if (sMin[a] < AN.stats.fTempMinMth[a])	{ AN.stats.fTempMinMth[a] = sMin[a]; }
							if (sMax[a] > AN.stats.fTempMaxMth[a])	{ AN.stats.fTempMaxMth[a] = sMax[a]; }
							AN.stats.dTempSumMth[a] += sSum[a];		AN.stats.nTempCntMth[a] += sCnt[a];
							if (sMin[a] < AN.stats.fTempMinAll[a])	{ AN.stats.fTempMinAll[a] = sMin[a]; }
							if (sMax[a] > AN.stats.fTempMaxAll[a])	{ AN.stats.fTempMaxAll[a] = sMax[a]; }
							AN.stats.dTempSumAll[a] += sSum[a];		AN.stats.nTempCntAll[a] += sCnt[a];
						}
					}
				}
			}
		}
	}

	// nBatchステップ分カウント（全陸地ピクセル共通スカラー。全点欠測の時刻は確率の分母に含めない）
	if (bProb)
	{
		for (int b = 0; b < nBatch; b++)
		{
			if (HasValidTempSurface(AN, pBatchSlots[b]))
			{
				AN.prob.nValidM++;
			}
		}
	}
	// 事後処理=====================================================================================
	g_TML.SetData(PROC_TM_CalcBoundaryMaskAndCollect, crALL.msec());
	AN.multi.Activate();								// VER.0.4.6.167、8-12対応
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// TemperatureSetInt16 は VER.0.4.6.499 で削除（呼び出し0のデッドコード、P3-5）。
// int16化は各補間関数（InterpolationMain/Multi/Barnes2Pass/TPS）が TempToI16 で直接実施する。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CalcTPSCoeff
// [機能]	Thin Plate Spline の係数を計算
//			観測点座標と気温から (N+3) × (N+3) の線形方程式を解く
//			TemperatureInterpolationの前（SetCalcTemp後）に呼ぶ
// [引数]	DT			: AMeDASデータ（fTemps設定済み）
//			AN			: DataAnal（tps.w, tps.a に結果を格納）
//			pTempOverride: nullptr時はDT.fTempsを使用。高度補正済み気温を渡す場合に指定
// [備考]	ガウス消去法（N≦2048、メモリ約34MB）
// [作成]	2026/03/19	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void CalcTPSCoeff(DataAMeDAS& DT, DataAnal& AN, const float* pTempOverride)
{
	// 事前処理=====================================================================================
	AN.tps.valid = false;

	// 有効点のインデックスを収集===================================================================
	std::vector<int> validIdx;
	validIdx.reserve(DT.count);
	for (int i = 0; i < DT.count; i++)
	{
		if (!isnan(DT.fTemps[i]))
		{
			validIdx.push_back(i);
		}
	}
	const int N  = (int)validIdx.size();
	if (N < 4)
	{
		PRINTF("CalcTPSCoeff: too few valid stations (%d)\n", N);
		return;
	}
	// 作業バッファの範囲外書込み防止（通常は ChgInterpMethod の再確保により成立しない）------------
	if (N > AN.tps.nCapacity)
	{
		PRINTF("CalcTPSCoeff: work buffer too small (N=%d, capacity=%d)\n", N, AN.tps.nCapacity);
		return;
	}

	// 有効点の平均緯度で kLonToKm を計算（InterpolationTPS 側と基準を統一）------------------------
	const double	kLatToKm	= 111.0;
	double			lat_sum		= 0;
	for (int ii = 0; ii < N; ii++)
	{
		lat_sum += DT.lats[validIdx[ii]];
	}
	const double	kLonToKm	= kLatToKm * cos(lat_sum / N * 3.14159265 / 180.0);

	const int M  = N + 3;
	const int M1 = M + 1;

	// 有効点の座標をtps.stLon/Latに格納============================================================
	for (int ii = 0; ii < N; ii++)
	{
		int		i			= validIdx[ii];
		AN.tps.stLon[ii]	= DT.lons[i] * kLonToKm;
		AN.tps.stLat[ii]	= DT.lats[i] * kLatToKm;
	}
	// 有効点数をtps_nに保存（InterpolationTPSで使用）----------------------------------------------
	AN.tps.n = N;  // 有効観測点数

	// 行列確保=====================================================================================
	double*	A	= (double*)_mm_malloc((size_t)M * M1 * sizeof(double), 64);
	if (!A)
	{
		PRINTF("CalcTPSCoeff: alloc failed\n");
		return;
	}
	memset(A, 0, (size_t)M * M1 * sizeof(double));

	auto phi = [](double r) -> double
	{
		return (r < 1e-10) ? 0.0 : r * r * log(r);
	};

	// K行列（有効点N×N）==========================================================================
	for (int ii = 0; ii < N; ii++)
	{
		for (int jj = 0; jj < N; jj++)
		{
			double	dx		= AN.tps.stLon[ii] - AN.tps.stLon[jj];
			double	dy		= AN.tps.stLat[ii] - AN.tps.stLat[jj];
			A[ii * M1 + jj]	= phi(sqrt(dx*dx + dy*dy));
		}
		A[ii * M1 + N + 0]	= 1.0;
		A[ii * M1 + N + 1]	= AN.tps.stLon[ii];
		A[ii * M1 + N + 2]	= AN.tps.stLat[ii];
		A[ii * M1 + M]		= (double)(pTempOverride ? pTempOverride[validIdx[ii]] : DT.fTemps[validIdx[ii]]);	// NaNなし保証
	}
	for (int ii = 0; ii < N; ii++)
	{
		A[ii * M1 + ii]		+= (double)AN.interp.tps_lambda;
		A[(N+0) * M1 + ii]	= 1.0;
		A[(N+1) * M1 + ii]	= AN.tps.stLon[ii];
		A[(N+2) * M1 + ii]	= AN.tps.stLat[ii];
	}

	// ガウス消去法（部分ピボット、double）=========================================================
	for (int col = 0; col < M; col++)
	{
		int		pivot	= col;
		double	maxVal	= fabs(A[col * M1 + col]);
		for (int row = col + 1; row < M; row++)
		{
			double	v	= fabs(A[row * M1 + col]);
			if (v > maxVal)
			{
				maxVal	= v;
				pivot	= row;
			}
		}
		if (maxVal < 1e-14)
		{
			PRINTF("CalcTPSCoeff: singular\n");
			_mm_free(A); return;
		}
		if (pivot != col)
			for (int j = 0; j <= M; j++)
			{
				std::swap(A[col * M1 + j], A[pivot * M1 + j]);
			}

		double inv = 1.0 / A[col * M1 + col];
		for (int row = col + 1; row < M; row++)
		{
			double factor = A[row * M1 + col] * inv;
			if (fabs(factor) < 1e-15)
			{
				continue;
			}
			for (int j = col; j <= M; j++)
			{
				A[row * M1 + j] -= factor * A[col * M1 + j];
			}
		}
	}

	// 後退代入（double）===========================================================================
	double* x = (double*)_mm_malloc(M * sizeof(double), 64);
	if (!x)
	{
		// tps.valid=false のまま戻る → 呼出元 InterpolationTPS が現スロットを欠測化する（P2-3）
		PRINTF("CalcTPSCoeff: alloc failed(x)\n");
		_mm_free(A);
		return;
	}
	for (int i = M - 1; i >= 0; i--)
	{
		double sum = A[i * M1 + M];
		for (int j = i + 1; j < M; j++)
		{
			sum -= A[i * M1 + j] * x[j];
		}
		x[i]	= sum / A[i * M1 + i];
	}

	for (int i = 0; i < N; i++)
	{
		AN.tps.w[i]	= x[i];
	}
	AN.tps.a[0]	= x[N + 0];
	AN.tps.a[1]	= x[N + 1];
	AN.tps.a[2]	= x[N + 2];
	AN.tps.valid = true;

	// 事後処理=====================================================================================
	_mm_free(x);
	_mm_free(A);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InterpolationTPS
// [機能]	TPS（Thin Plate Spline）法による補間
// [引数]	DEM		: DEM情報
//			DT 		: AMeDAS観測データと計算元データ
//			AN 		: 解析バッファ（tps係数参照、mShtTemp/pAnalTemp書込）
//			CFG		: 共通設定（GetLapseRate用）
//			dt		: 対象日時
// [戻値]	なし
// [備考]	なし
// [作成]	2026/03/18	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void InterpolationTPS(const DataDEM& DEM, DataAMeDAS& DT, DataAnal& AN, const ConfigCore& CFG, const DateTime& dt)
{
	(void)dt;	// 現状未参照（係数は CalcTPSCoeff、補間計算は緯度経度ベース）。引数統一のため受ける。
	// 高度補正: 観測点気温を海面高度(0m)に換算してTPS係数を計算=====================================
	// T_adj[si] = T[si] - lapse_si * DT.alts[si]
	std::vector<float> T_adj(DT.alignedNum, NAN);
	for (int si = 0; si < DT.count; si++)
	{
		float T = DT.fTemps[si];
		if (!isnan(T))
		{
			float lapse_si		= GetLapseRate(AN, CFG, DT.lats[si], DT.month);
			T_adj[si]			= T - lapse_si * DT.alts[si];
		}
	}

	// TPS: 係数を毎時刻計算（高度補正済み気温を使用）===============================================
	CalcTPSCoeff(DT, AN, T_adj.data());
	if (!AN.tps.valid)
	{
		// 係数計算失敗時は現スロットを欠測で埋め、リングバッファの前時刻残留値が
		// 「現在の気温」として出力・集計されるのを防ぐ（P2-1）
		int16_t*	pShtInv	= AN.ring.mShtTemp[AN.ring.idx_order[0]];
		#pragma omp parallel for schedule(static)
		for (int i = 0; i < AN.nLandCount; i++)
		{
			const size_t	fullIdx	= AN.pLandToFull[i];
			if (AN.pAnalTemp)
			{
				AN.pAnalTemp[fullIdx]	= NAN;
			}
			if (pShtInv)
			{
				pShtInv[fullIdx]	= (int16_t)INT16_MIN;
			}
		}
		return;
	}

	const double	kLatToKm = 111.0;

	// 有効観測点の平均緯度でcos補正（CalcTPSCoeffと同じ計算）======================================
	double			lat_sum		= 0.0;
	int				lat_n		= 0;
	for (int i = 0; i < DT.count; i++)
	{
		if (!isnan(DT.fTemps[i]))
		{
			lat_sum += DT.lats[i];
			lat_n++;
		}
	}
	const double	kLonToKm	= (lat_n > 0)
								? kLatToKm * cos(lat_sum / lat_n * 3.14159265 / 180.0)
								: kLatToKm * cos(43.5 * 3.14159265 / 180.0);			// フォールバック（北海道中心）

	const int		N	= AN.tps.n;

	auto phi = [](double r) -> double
	{
		if (r < 1e-10)
		{
			return 0.0;
		}
		return r * r * log(r);
	};

	int16_t*		pShtTemp	= AN.ring.mShtTemp[AN.ring.idx_order[0]];

	// 各メッシュループ処理=========================================================================
	#pragma omp parallel for schedule(dynamic, 512)
	for (int i = 0; i < AN.nLandCount; i++)
	{
		size_t	fullIdx	= AN.pLandToFull[i];
		// ピクセル座標（メートル）
		int		yi		= (int)(fullIdx / DEM.nAlignedWidth);
		int		xi		= (int)(fullIdx % DEM.nAlignedWidth);
		double	px		= (double)(DEM.dLonOrigin + xi * DEM.dResX) * kLonToKm;
		double	py		= (double)(DEM.dLatOrigin + yi * DEM.dResY) * kLatToKm;

		double T = AN.tps.a[0]
				+ AN.tps.a[1] * px
				+ AN.tps.a[2] * py;

		for (int k = 0; k < N; k++)
		{
			double	dx	= px - AN.tps.stLon[k];
			double	dy	= py - AN.tps.stLat[k];
			double	r	= sqrt(dx*dx + dy*dy);
			T			+= AN.tps.w[k] * phi(r);
		}
		// 高度補正: 海面気温推定値にピクセル高度分を加算----------------------------------------------
		float	lat_px	= (float)(DEM.dLatOrigin + yi * DEM.dResY);
		float	lapse	= AN.nbr.pLandLapse ? AN.nbr.pLandLapse[i] : GetLapseRate(AN, CFG, lat_px, DT.month);
		float	fVal	= (float)T + lapse * DEM.pElevation[fullIdx];
		// 結果バッファ書き込み---------------------------------------------------------------------
		AN.pAnalTemp[fullIdx]	= fVal;
		if (pShtTemp)
		{
			pShtTemp[fullIdx]	= TempToI16(fVal);
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InterpolationBarnes2Pass
// [機能]	Barnes法による補間（2Pass、SoA参照版）
//			第1パス: 全グリッドに通常Barnes補間
//			第2パス: 観測点残差を γκ で再補間して第1パスに加算
// [引数]	DEM/DT/AN/day/hour
// [備考]	TPSと同位置づけ（将来の観測点密度向上時に有効）
//			残差は観測点標高で評価する（メッシュ標高で評価すると標高差×減率が残差に混入する）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void InterpolationBarnes2Pass(const DataDEM& DEM, DataAMeDAS& DT, DataAnal& AN, const ConfigCore& CFG, const DateTime& dt)
{
	(void)dt;	// 現状未参照（時刻帯は AN.lapse.nCurTimeBand 経由）。引数統一のため受ける。
	const float kappa		= AN.interp.barnes_kappa;
	const float gamma		= AN.interp.barnes_gamma;
	const float kappa2		= kappa * gamma;
	const float coast_L 	= AN.interp.coast_L;
	int16_t*	pShtTemp	= AN.ring.mShtTemp[AN.ring.idx_order[0]];

	// 第1パス: SoAテーブルを使ったBarnes補間=======================================================
	#pragma omp parallel for schedule(dynamic, 512)
	for (int i = 0; i < AN.nLandCount; i++)
	{
		const int n = AN.nbr.pNbrN[i];
		if (n == 0)
		{
			// 未計算ピクセルを欠測で明示し、月跨ぎ等での残留値参照を防ぐ（P2-1）
			AN.pAnalTemp[AN.pLandToFull[i]] = NAN;
			continue;
		}
		const int	base	= i * NBR_MAX;
		float		lapse	= AN.nbr.pLandLapse ? AN.nbr.pLandLapse[i] : 0.0f;
		if (!AN.nbr.pLandLapse)
		{
			size_t	fullIdx	= AN.pLandToFull[i];
			int		yi		= (int)(fullIdx / DEM.nAlignedWidth);
			float	lat		= (float)(DEM.dLatOrigin + yi * DEM.dResY);
			lapse			= GetLapseRate(AN, CFG, lat, DT.month);
		}
		const float	coastPx	= NbrGetCoastPx(AN, i);
		float		sumNum	= 0.0f, sumDen = 0.0f;
		for (int k = 0; k < n; k++)
		{
			float T = DT.fTemps[AN.nbr.pNbrIdx[base + k]];
			if (isnan(T))
			{
				continue;
			}
			float	Tadj	= T + lapse * NbrGetAltDiff(AN, base, k);
			float	w		= expf(-AN.nbr.pNbrD2[base + k] / kappa);
			if (coast_L > 0.0f)
			{
				w *= GetCoastFactor(coastPx, NbrGetCoastStn(AN, base, k), coast_L);
			}
			sumNum			+= w * Tadj;
			sumDen			+= w;
		}
		AN.pAnalTemp[AN.pLandToFull[i]] = (sumDen > EPS_W) ? sumNum / sumDen : NAN;
	}

	// 残差計算: 各観測点での第1パス推定値と実測値の差（自身を除外して再計算）======================
	float* eps = (float*)_mm_malloc(DT.alignedNum * sizeof(float), 64);
	if (!eps)
	{
		return;
	}

	for (int si = 0; si < DT.count; si++)
	{
		eps[si] = 0.0f;
		float Tobs = DT.fTemps[si];
		if (isnan(Tobs))
		{
			continue;
		}
		int		ix		= DT.pixX[si];
		int		iy		= DT.pixY[si];
		if (ix < 0 || ix >= DEM.nWidth || iy < 0 || iy >= DEM.nHeight)
		{
			continue;
		}
		int		landIdx	= AN.pLandIdxMap[(size_t)iy * DEM.nAlignedWidth + ix];
		if (landIdx < 0)
		{
			continue;
		}

		const int	base	= landIdx * NBR_MAX;
		const int	n		= AN.nbr.pNbrN[landIdx];
		const float	lapse	= GetLapseRate(AN, CFG, DT.lats[si], DT.month);
		const float	coastPx	= NbrGetCoastPx(AN, landIdx);
		float		sumNum	= 0.0f, sumDen = 0.0f;
		for (int k = 0; k < n; k++)
		{
			int sk = AN.nbr.pNbrIdx[base + k];
			if (sk == si)
			{
				continue;
			}
			float T = DT.fTemps[sk];
			if (isnan(T))
			{
				continue;
			}
			float	Tadj	= T + lapse * (DT.alts[si] - DT.alts[sk]);
			float	w		= expf(-AN.nbr.pNbrD2[base + k] / kappa);
			if (coast_L > 0.0f)
			{
				w *= GetCoastFactor(coastPx, NbrGetCoastStn(AN, base, k), coast_L);
			}
			sumNum			+= w * Tadj;
			sumDen			+= w;
		}
		eps[si]				= Tobs - ((sumDen > EPS_W) ? sumNum / sumDen : Tobs);
	}
	for (int si = DT.count; si < DT.alignedNum; si++)
	{
		eps[si]	= 0.0f;
	}

	// 第2パス: 残差を γκ で補間して第1パスに加算=================================================
	#pragma omp parallel for schedule(dynamic, 512)
	for (int i = 0; i < AN.nLandCount; i++)
	{
		const int	n		= AN.nbr.pNbrN[i];
		size_t fullIdx = AN.pLandToFull[i];
		float  T1	   = AN.pAnalTemp[fullIdx];
		if (n == 0 || isnan(T1))
		{
			// 欠測時はINT16_MINを明示書込し、リングバッファの前時刻残留値を防ぐ（逐次Barnes系と統一、P2-1）
			if (pShtTemp)
			{
				pShtTemp[fullIdx] = (int16_t)INT16_MIN;
			}
			continue;
		}
		// 近傍点処理-------------------------------------------------------------------------------
		const int	base	= i * NBR_MAX;
		const float	coastPx	= NbrGetCoastPx(AN, i);
		float sumNum = 0.0f, sumDen = 0.0f;
		for (int k = 0; k < n; k++)
		{
			int		si	= AN.nbr.pNbrIdx[base + k];
			if (isnan(DT.fTemps[si]))
			{
				continue;
			}
			float	w	= expf(-AN.nbr.pNbrD2[base + k] / kappa2);
			if (coast_L > 0.0f)
			{
				w	*= GetCoastFactor(coastPx, NbrGetCoastStn(AN, base, k), coast_L);
			}
			sumNum	+= w * eps[si];
			sumDen	+= w;
		}
		// 補間気温---------------------------------------------------------------------------------
		float	fVal	= T1 + ((sumDen > EPS_W) ? sumNum / sumDen : 0.0f);
		// 結果バッファ書き込み---------------------------------------------------------------------
		AN.pAnalTemp[fullIdx]	= fVal;
		if (pShtTemp)
		{
			pShtTemp[fullIdx]	= TempToI16(fVal);
		}
	}
	// 事後処理=====================================================================================
	_mm_free(eps);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	TemperatureInterpolation
// [機能]	補間計算のメイン。AN.interp.methodで手法を切り替える。
//			IDW/Shepard/RBF/Barnes/Barnes_HQ → BuildWeightTable → InterpolationMain
//			Barnes2Pass → InterpolationBarnes2Pass（別関数）
//			TPS 		→ InterpolationTPS（別関数）
// [引数]	DEM/DT/AN/day/hour
// [作成]	2026/03/31
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void TemperatureInterpolation(const DataDEM& DEM, DataAMeDAS& DT, DataAnal& AN,
		const ConfigCore& CFG, const DateTime& dt)
{
	SetCalcTemp(DT, dt);
	AN.nFgFlow = 0;

	// 時刻帯インデックスを設定（GetLapseRate / BuildWeightTable で参照）
	// RunOneMonth 以外の呼出経路（RunEvalInterp / RunOptimParams 等）では事前設定がないため
	// ここで毎回設定して時刻帯ズレを防止する
	AN.lapse.nCurHour			= HsClip(dt.hour, 0, 23);
	AN.lapse.nCurTimeBand		= GetTimeBand(CFG, dt.hour);
	AN.lapse.nCurTerrainBand	= GetTerrainBand(CFG, dt.hour);

	const InterpMethod method = AN.interp.method;
	// 手法変更時にログ出力（手法名は g_InterpMethodInfo テーブル参照、VER.0.4.6.172、8-8対応）======
	if (AN.nbr.nPreMethod != method)
	{
		PRINTF("%s\n", GetInterpMethodJaName(method));
	}

	// 手法変更 or 時刻帯変化時にテーブル再計算====================================================
	CHsCrono crST;
	EnsureWeightTableForStep(DEM, DT, AN, CFG);

	// 補間方法別実行振り分け=========================================================================
	crST.Reset();
	// Barnes2Pass==================================================================================
	if (method == INTERP_BARNES2PASS)
	{
		InterpolationBarnes2Pass(DEM, DT, AN, CFG, dt);
		g_TML.SetData(PROC_TM_TemperatureInterpolation, crST.msec());
		// 集計のみ。境界マスクは外側 CalcBoundaryMaskOnly で一律生成（8-5統一、逐次B2P/TPSの二重マスク計算を解消）
		CalcBoundaryMaskAndCollect(DEM, AN, CFG, BOUNDARY_COLLECT_STATS_ONLY);
	}
	// TPS==========================================================================================
	else if (method == INTERP_TPS)
	{
		InterpolationTPS(DEM, DT, AN, CFG, dt);
		g_TML.SetData(PROC_TM_TemperatureInterpolation, crST.msec());
		// 集計のみ。境界マスクは外側 CalcBoundaryMaskOnly で一律生成（8-5統一、逐次B2P/TPSの二重マスク計算を解消）
		CalcBoundaryMaskAndCollect(DEM, AN, CFG, BOUNDARY_COLLECT_STATS_ONLY);
	}
	// IDW/Barnes等（AreaCnt/Hist/Prob集計は InterpolationMain 内で実施）=========================
	else
	{
		InterpolationMain(DEM, DT, AN, CFG);
		g_TML.SetData(PROC_TM_TemperatureInterpolation, crST.msec());
	}
	// ※全手法とも本関数は「気温面＋集計」まで。境界マスク生成は呼出側の CalcBoundaryMaskOnly に一律委譲（8-5統一）
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	End of Code
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
