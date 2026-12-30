//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	装置		:	AMT(Advanced Mesh Temperature）解析システム
//	ファイル名	:	Output.cpp
//	目的		:	各種出力関数
//	作成		:	2026/05/26	Codex
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#include <string>
#include <algorithm>
#include <cmath>
#include <immintrin.h>
#include <omp.h>
#include <memory>
#include <vector>
#include <gdal_priv.h>
#include <png.h>
#include "gdal_priv.h"
#include "ogrsf_frmts.h"
#include "cpl_conv.h"
#include "cpl_string.h"

#pragma warning(disable : 4996)
#pragma clang diagnostic ignored "-Wunused-value"

#include "HsCommon.h"
#include "AMTCore.h"
#include "WriteGeoTIFF.h"
#include "WriteGRD.h"
#include "TMD.h"
#include "LogStDatNetCDF.h"
#include "HourlyStatNetCDF.h"
#include "HsOutputPNG.h"

//---------------------------------------------------------------------------------------------------------------------
//	目的:	試行用
//---------------------------------------------------------------------------------------------------------------------
#define	PNG_MODE		2						// 0:デフォルト、1:NO_FILETR、2:1+CR Lebel=1

//---------------------------------------------------------------------------------------------------------------------
//	目的:	 出力系グローバル状態
//	方針:	 Output.cpp内の出力状態は file-static OutputContext に集約する。公開関数は直接 g_OUT を参照し、
//			 別コンテキスト注入が必要な場合を除き、薄い Core(OutputContext&) ラッパ構造は追加しない。
//---------------------------------------------------------------------------------------------------------------------
struct OutputContext
{
	CHsTextOut			aTOUT[TOUT_MAX_CNT];	// 解析結果テキスト出力用
	CLogStDatNetCDF		logStDat;				// 観測点別気温ログ（NetCDF）
	CThrStatHourNC		ncThrStatHr;			// threshold_stat_hourly.nc
	CTempStatHourNC		ncTempStatHr;			// temp_stat_hourly.nc
	CTempHistHourNC		ncTempHistHr;			// temp_hist_hourly.nc
	CBoundCentroidNC	ncBoundCentroid;		// bound_centroid.nc
	CHsTextRenderer		TR;						// PNG画像情報インサート用文字列描画定義
	CHsImageLegend		IL1;					// 気温マップ画像凡例
	CHsImageLegend		IL2;					// 確率マップ画像凡例
	CHsImageLegend		IL3;					// 等温線画像凡例
};

static OutputContext	g_OUT;					// 出力系状態集約先

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	BlitLegendRow
// [機能]	1行分の画素バッファに凡例画像（CHsImageLegend）の該当行を貼り付ける。
// [引数]	row			: 1行分の画素バッファ
//			y			: 行Y座標
//			rowWidth	: 可視画像幅（凡例X位置の自動フィット基準）
//			pIL			: 凡例画像（NULL/未生成時は何もしない）
// [戻値]	なし
// [備考]	旧 SavePNG8 の凡例インポーズ処理を集約。COutputPNG::overlayRow から呼ぶ。
//			IMPOSE_X はマージPNG（横2倍）と単独PNG（横1倍）で共有のため、設定X位置で右端をはみ出す場合は
//			画像幅に合わせて右寄せクランプし、狭い画像（例:北海道単独ContourPNG）でも凡例を必ず表示する。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void BlitLegendRow(uint8_t* row, int y, int rowWidth, const CHsImageLegend* pIL)
{
	if (!pIL || !pIL->pImg)
	{
		return;
	}
	int nOff = y - pIL->nImgPosY;
	if (nOff >= 0 && nOff < pIL->nHeight)
	{
		// X位置を画像幅に自動フィット（右端はみ出し時は右寄せ、左端未満は0クランプ）----------------
		int posX = pIL->nImgPosX;
		if (posX + pIL->nWidth > rowWidth)
		{
			posX = rowWidth - pIL->nWidth;
		}
		if (posX < 0)
		{
			posX = 0;
		}
		int cpy_width = pIL->nWidth;
		if (posX + cpy_width > rowWidth)
		{
			cpy_width = rowWidth - posX;
		}
		if (cpy_width > 0)
		{
			memcpy(&row[posX], pIL->pImg + (size_t)nOff * pIL->nWidth, cpy_width * sizeof(uint8_t));
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [クラス]	COutputPNG
// [機能]	CHsOutputPNG の AMT派生。文字描画（CHsTextRenderer）と凡例画像（CHsImageLegend 最大2枚）の
//			インポーズを overlayRow() で注入し、気温＋等温線マージPNG（横2倍）と等温線PNGの行生成を buildRow8() で行う。
// [備考]	AMTプロジェクト固有型への依存を本クラスへ閉じ込める（基底 CHsOutputPNG は非依存）。
//			merge出力時は SetMergedParams()、等温線出力時は SetContourParams() で行生成パラメータを設定してから保存する。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
class COutputPNG : public CHsOutputPNG
{
private:
	// オーバーレイ用---------------------------------------------------------------------------------
	CHsTextRenderer*		m_pTR;				// 文字描画レンダラ（NULLで文字なし）
	std::string				m_strText;			// インポーズする文字列（生成時の m_pTR->strText の写し）
	const CHsImageLegend*	m_pILa;				// 凡例1（NULLでなし）
	const CHsImageLegend*	m_pILb;				// 凡例2（NULLでなし）
	// マージPNG行生成用（buildRow8）-----------------------------------------------------------------
	const DataDEM*			m_pDEM;				// 陸海マスク参照用
	const int16_t*			m_pSht;				// 左側:気温int16ソース（NULLで等温線だけの画像）
	const uint16_t*			m_pPacked;			// 右側:等温線境界マスク
	int						m_nW;				// 片側可視幅
	int						m_nWA;				// 片側行ストライド
	float					m_fTempScale;		// 気温→インデックス変換係数
	float					m_fTempOffsetSht;	// 気温→インデックスオフセット（int16スケール）

protected:
	//-----------------------------------------------------------------------------------------------------------------
	// [関数]	overlayRow
	// [機能]	文字列＋凡例（最大2枚）を1行へインポーズする。
	// [引数]	row		: 1行分の画素バッファ
	//			y		: 行Y座標
	//			width	: 可視画像幅
	// [戻値]	なし
	// [備考]	なし
	//-----------------------------------------------------------------------------------------------------------------
	void overlayRow(uint8_t* row, int y, int width) override
	{
		if (m_pTR)
		{
			int textTop		= m_pTR->nImgFontPosY - 4;
			int textBottom	= m_pTR->nImgFontPosY + m_pTR->nImgFontHeight + 4;
			if (y >= textTop && y < textBottom)
			{
				m_pTR->renderTextRow(row, y, width, m_strText, m_pTR->nImgFontPosX, m_pTR->nImgFontPosY, 254);
			}
		}
		BlitLegendRow(row, y, width, m_pILa);
		BlitLegendRow(row, y, width, m_pILb);
	}

	//-----------------------------------------------------------------------------------------------------------------
	// [関数]	buildRow8
	// [機能]	気温＋等温線マージPNGの横2倍1行（左:気温0-236/右:等温線237-252）、
	//			または等温線PNGの1行（閾値0～15）を生成する。
	// [引数]	row		: 1行分の画素バッファ（ストライド = 2×m_nWA、可視幅 = 2×m_nW）
	//			y		: 行Y座標
	// [戻値]	なし
	// [備考]	SetMergedParams() または SetContourParams() でパラメータ設定済みであること。
	//			右側画像は左側の可視幅直後（m_nW）から詰めて配置し、行末にアライメント余白を置く。
	//-----------------------------------------------------------------------------------------------------------------
	void buildRow8(uint8_t* row, int y) override
	{
		const DataDEM& DEM = *m_pDEM;
		// 等温線だけの画像-------------------------------------------------------------------------
		if (!m_pSht)
		{
			const size_t	base	= (size_t)y * m_nWA;
			for (int x = 0; x < m_nW; x++)
			{
				const uint16_t	bits	= m_pPacked[base + x];
				row[x]	= !DEM.pSeaMask[base + x] ? 255 : bits ? (uint8_t)__builtin_ctz(bits) : 253;
			}
			return;
		}
		// 気温＋等温線の画像-----------------------------------------------------------------------
		for (int x = 0; x < m_nW; x++)
		{
			const size_t idx = (size_t)y * m_nWA + x;
			if (!DEM.pSeaMask[idx])
			{
				row[x]			= 255;		// 左:海
				row[m_nW + x]	= 255;		// 右:海
				continue;
			}
			// 左側:気温分布（int16 → 0～236）-----------------------------------------------------
			{
				const int16_t sht = m_pSht[idx];
				if (sht == (int16_t)SHRT_MIN)
				{
					row[x] = 253;
				}
				else
				{
					const float v	= ((float)sht - m_fTempOffsetSht) * m_fTempScale;
					const int	vi	= (int)v;
					row[x] = (uint8_t)(vi < 0 ? 0 : vi > 236 ? 236 : vi);
				}
			}
			// 右側:等温線（境界マスク → 237～252/253）-------------------------------------------
			{
				const uint16_t	bits	= m_pPacked[idx];
				row[m_nW + x]			= bits ? (uint8_t)(237 + __builtin_ctz(bits)) : 253;
			}
		}
		// アライメント余白（行末）-----------------------------------------------------------------
		for (int x = 2 * m_nW; x < 2 * m_nWA; x++)
		{
			row[x]			= 255;
		}
	}

public:
	//-----------------------------------------------------------------------------------------------------------------
	// [関数]	COutputPNG（コンストラクタ）
	// [機能]	PNG最適化モード・出力エンジン・文字レンダラ・凡例（最大2枚）を設定する。
	// [引数]	nPngMode	: PNG最適化モード（0/1/2）
	//			nEngine		: PNG出力エンジン（0:libpng、1:並列zlib）
	//			pTR			: 文字描画レンダラ（NULLで文字なし）
	//			pILa		: 凡例1（省略可）
	//			pILb		: 凡例2（省略可）
	// [戻値]	なし
	// [備考]	文字列は生成時の pTR->strText を写して持つ（複数枚を同時に作る時、画像ごとに違う日時を描くため）。
	//			行生成パラメータは SetMergedParams() / SetContourParams() で別途設定する。
	//-----------------------------------------------------------------------------------------------------------------
	COutputPNG(int nPngMode, int nEngine, CHsTextRenderer* pTR,
			   const CHsImageLegend* pILa = nullptr, const CHsImageLegend* pILb = nullptr)
		: CHsOutputPNG(nPngMode, nEngine), m_pTR(pTR), m_strText(pTR ? pTR->strText : std::string()), m_pILa(pILa), m_pILb(pILb),
		  m_pDEM(nullptr), m_pSht(nullptr), m_pPacked(nullptr),
		  m_nW(0), m_nWA(0), m_fTempScale(0.0f), m_fTempOffsetSht(0.0f)
	{
	}

	//-----------------------------------------------------------------------------------------------------------------
	// [関数]	SetMergedParams
	// [機能]	buildRow8（マージPNG横2倍行生成）に必要なパラメータを設定する。
	// [引数]	pDEM			: 陸海マスク参照用DEM
	//			pSht			: 左側:気温int16ソース
	//			pPacked			: 右側:等温線境界マスク
	//			nW				: 片側可視幅
	//			nWA				: 片側行ストライド
	//			fTempScale		: 気温→インデックス変換係数
	//			fTempOffsetSht	: 気温→インデックスオフセット（int16スケール）
	// [戻値]	なし
	// [備考]	SaveByBuilder8() 呼出前に設定すること。
	//-----------------------------------------------------------------------------------------------------------------
	void SetMergedParams(const DataDEM* pDEM, const int16_t* pSht, const uint16_t* pPacked,
						 int nW, int nWA, float fTempScale, float fTempOffsetSht)
	{
		m_pDEM			= pDEM;
		m_pSht			= pSht;
		m_pPacked		= pPacked;
		m_nW			= nW;
		m_nWA			= nWA;
		m_fTempScale	= fTempScale;
		m_fTempOffsetSht = fTempOffsetSht;
	}

	//-----------------------------------------------------------------------------------------------------------------
	// [関数]	SetContourParams
	// [機能]	buildRow8（等温線PNGの行生成）に必要なパラメータを設定する。
	// [引数]	pDEM			: 陸海マスク参照用DEM
	//			pPacked			: 等温線境界マスク
	//			nW				: 可視幅
	//			nWA				: 行ストライド
	// [戻値]	なし
	// [備考]	保存の呼出前に設定すること。
	//-----------------------------------------------------------------------------------------------------------------
	void SetContourParams(const DataDEM* pDEM, const uint16_t* pPacked, int nW, int nWA)
	{
		SetMergedParams(pDEM, nullptr, pPacked, nW, nWA, 0.0f, 0.0f);
	}
};

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	ResetImageLegend
// [機能]	画像凡例設定を既定値へ戻す
// [引数]	IL	: 対象凡例
// [戻値]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void ResetImageLegend(CHsImageLegend& IL)
{
	IL.Free();
	IL.nWidthBarBIN		= 1;
	IL.nHeightBar		= 20;
	IL.nImgFontHeight	= 0;
	IL.nImgPosX			= 0;
	IL.nImgPosY			= 0;
	IL.szFontPath[0]	= '\0';
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitOutputRenderDefaults
// [機能]	出力レンダリング系状態（PNG文字描画・凡例）を既定値へ戻す
// [引数]	なし
// [戻値]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void InitOutputRenderDefaults()
{
	OutputContext& CTX 		= g_OUT;
	CTX.TR.nImgFontHeight	= 0;
	CTX.TR.nImgFontPosX		= 0;
	CTX.TR.nImgFontPosY		= 0;
	CTX.TR.strText.clear();

	ResetImageLegend(CTX.IL1);
	ResetImageLegend(CTX.IL2);
	ResetImageLegend(CTX.IL3);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	LoadOutputRenderConfig
// [機能]	PNG文字描画・凡例設定をcfgから読み込む
// [引数]	ReadINI	: 読込済みINI
// [戻値]	0:正常 / -1:フォント初期化失敗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int LoadOutputRenderConfig(CHsIniFile& ReadINI)
{
	OutputContext& CTX 		= g_OUT;
	// [PNG_OPT] 画像日時インポーズ関連=============================================================
	char		szFontPath[512];			// フォントファイルパス
	{	// PNG画像日時インポーズ用フォント高さ（0でなし）
		ReadINI.GetInt32("PNG_OPT", "FONT_HEIGHT",		CTX.TR.nImgFontHeight);
		CTX.TR.nImgFontHeight	= HsClip(CTX.TR.nImgFontHeight, 0, 1000);
	}
	{	// PNG画像日時インポーズ用位置X座標
		ReadINI.GetInt32("PNG_OPT", "IMPOSE_X",			CTX.TR.nImgFontPosX);
		CTX.TR.nImgFontPosX	= HsClip(CTX.TR.nImgFontPosX, 0, 99999);
	}
	{	// PNG画像日時インポーズ用位置Y座標
		ReadINI.GetInt32("PNG_OPT", "IMPOSE_Y",			CTX.TR.nImgFontPosY);
		CTX.TR.nImgFontPosY	= HsClip(CTX.TR.nImgFontPosY, 0, 99999);
	}
	{	// PNG画像日時インポーズ用フォントパス
		ReadINI.GetString("PNG_OPT", "FONT_PATH",		szFontPath, 511);
		// PNG画像日時インポーズ用初期化
		if (CTX.TR.nImgFontHeight > 0)
		{
			if (!CTX.TR.Init(szFontPath, CTX.TR.nImgFontHeight))
			{
				PRINTF("font init error\n");
				return -1;
			}
		}
	}
	// [LEGEND_TP]気温マップ画像用凡例情報==========================================================
	ReadINI.GetString("LEGEND_TP", "FONT_PATH",		CTX.IL1.szFontPath, 511);
	{	// 気温マップ画像の凡例フォント高さ（0でなし）
		ReadINI.GetInt32("LEGEND_TP", "FONT_HEIGHT",	CTX.IL1.nImgFontHeight);
		CTX.IL1.nImgFontHeight	= HsClip(CTX.IL1.nImgFontHeight, 0, 9999);
	}
	{	// 凡例位置X座標
		ReadINI.GetInt32("LEGEND_TP", "IMPOSE_X",		CTX.IL1.nImgPosX);
		CTX.IL1.nImgPosX	= HsClip(CTX.IL1.nImgPosX, 0, 99999);
	}
	{	//凡例位置Y座標
		ReadINI.GetInt32("LEGEND_TP", "IMPOSE_Y",		CTX.IL1.nImgPosY);
		CTX.IL1.nImgPosY	= HsClip(CTX.IL1.nImgPosY, 0, 99999);
	}
	{	// 凡例バー高さは0～1000の範囲でクリップ
		ReadINI.GetInt32("LEGEND_TP", "BAR_HIGHT",		CTX.IL1.nHeightBar);
		CTX.IL1.nHeightBar	= HsClip(CTX.IL1.nHeightBar, 0, 1000);
	}
	{	// 凡例バーBIN幅は1～100の範囲でクリップ
		ReadINI.GetInt32("LEGEND_TP", "BAR_BIN_WIDTH",	CTX.IL1.nWidthBarBIN);
		CTX.IL1.nWidthBarBIN	= HsClip(CTX.IL1.nWidthBarBIN, 1, 100);
	}

	// [LEGEND_PROB]確率マップ画像用凡例情報========================================================
	ReadINI.GetString("LEGEND_PR", "FONT_PATH",		CTX.IL2.szFontPath, 511);
	{
		ReadINI.GetInt32("LEGEND_PR", "FONT_HEIGHT",	CTX.IL2.nImgFontHeight);
		CTX.IL2.nImgFontHeight	= HsClip(CTX.IL2.nImgFontHeight, 0, 9999);
	}
	{	// 凡例位置X座標
		ReadINI.GetInt32("LEGEND_PR", "IMPOSE_X",		CTX.IL2.nImgPosX);
		CTX.IL2.nImgPosX	= HsClip(CTX.IL2.nImgPosX, 0, 99999);
	}
	{	// 凡例位置Y座標
		ReadINI.GetInt32("LEGEND_PR", "IMPOSE_Y",		CTX.IL2.nImgPosY);
		CTX.IL2.nImgPosY	= HsClip(CTX.IL2.nImgPosY, 0, 99999);
	}
	{	// 凡例バー高さは0～1000の範囲でクリップ
		ReadINI.GetInt32("LEGEND_PR", "BAR_HIGHT",		CTX.IL2.nHeightBar);
		CTX.IL2.nHeightBar	= HsClip(CTX.IL2.nHeightBar, 0, 1000);
	}
	{	// 凡例バーBIN幅は1～100の範囲でクリップ
		ReadINI.GetInt32("LEGEND_PR", "BAR_BIN_WIDTH",	CTX.IL2.nWidthBarBIN);
		CTX.IL2.nWidthBarBIN	= HsClip(CTX.IL2.nWidthBarBIN, 1, 100);
	}

	// [LEGEND_TP_CONT]等温線画像用凡例情報=========================================================
	ReadINI.GetString("LEGEND_TC", "FONT_PATH",		CTX.IL3.szFontPath, 511);
	{
		ReadINI.GetInt32("LEGEND_TC", "FONT_HEIGHT",	CTX.IL3.nImgFontHeight);
		CTX.IL3.nImgFontHeight	= HsClip(CTX.IL3.nImgFontHeight, 0, 9999);
	}
	{	// 凡例位置X座標
		ReadINI.GetInt32("LEGEND_TC", "IMPOSE_X",		CTX.IL3.nImgPosX);
		CTX.IL3.nImgPosX	= HsClip(CTX.IL3.nImgPosX, 0, 99999);
	}
	{	// 凡例位置Y座標
		ReadINI.GetInt32("LEGEND_TC", "IMPOSE_Y",		CTX.IL3.nImgPosY);
		CTX.IL3.nImgPosY	= HsClip(CTX.IL3.nImgPosY, 0, 99999);
	}
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitOutputLegends
// [機能]	現在のCFGと凡例設定から凡例画像を初期化する
// [引数]	CFG	: 共通設定
// [戻値]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void InitOutputLegends(const ConfigCore& CFG)
{
	OutputContext& CTX 		= g_OUT;
	CTX.IL1.Init(CFG, CFG.png.nOutPNG_Temp > 1 ? 2 : 1);
	CTX.IL2.Init(CFG, 3);
	CTX.IL3.Init(CFG, CFG.png.nOutPNG_Temp > 1 ? 5 : 4);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	MakeYearDir
// [機能]	出力ディレクトリ「{szResultPath}{szSubdir}\YYYY」を組み立て、存在しなければ作成して返す
// [引数]	CFG			: ConfigCore（szResultPath 参照）
//			szSubdir	: サブディレクトリ名（例: "TemperatureGeoTIFF"）
//			year		: 年（4桁）
// [戻値]	末尾「\」なしのディレクトリパス（ファイル名連結用）
// [備考]	szResultPath は末尾「\」前提。`%s%s\\%04d` で組み立てるため、szSubdir に内部「\」を含めても可
// [作成]	2026/05/17	VER.0.4.6.162
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
CHsString MakeYearDir(const ConfigCore& CFG, const char* szSubdir, int year)
{
	CHsString strPath;
	strPath.Format("%s%s" HS_SEP "%04d", CFG.path.szResultPath, szSubdir ? szSubdir : "", year);
	HsPathExistCheck(strPath);
	return strPath;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	MakeSubDir
// [機能]	出力ディレクトリ「{szResultPath}{szSubdir}」を組み立て、存在しなければ作成して返す
// [引数]	CFG			: ConfigCore（szResultPath 参照）
//			szSubdir	: サブディレクトリ名（例: "StNbrDump", "ProbGeoTIFF\\Lo"）
// [戻値]	末尾「\」なしのディレクトリパス
// [備考]	szSubdir に内部「\」を含めて多段ディレクトリ指定可
// [作成]	2026/05/17	VER.0.4.6.162
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
CHsString MakeSubDir(const ConfigCore& CFG, const char* szSubdir)
{
	CHsString strPath;
	strPath.Format("%s%s", CFG.path.szResultPath, szSubdir ? szSubdir : "");
	HsPathExistCheck(strPath);
	return strPath;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	GetRunMonthString
// [機能]  	月文字列生成
// [引数]	CFG  : ConfigCore
//			RCFG : ConfigRun
// [戻値]	生成した文字列
// [備考]	なし
// [作成]	2026/04/30	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
CHsString GetRunMonthString(const ConfigRun& RCFG)
{
	char szMonths[64] = "";
	for (int i = 0; i < RCFG.nTargetMonths; i++)
	{
		char tmp[8];
		sprintf(tmp, i == 0 ? "%d" : "-%d", RCFG.nTargetMonthList[i]);
		strcat(szMonths, tmp);
	}
	CHsString strRes	= szMonths;
	return strRes;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	GetTotalPeriodLabel
// [機能]	全期間統計（気温統計・ヒストグラムのtotal）の期間ラベルを生成
// [引数]	RCFG	: ConfigRun
// [戻値]	「開始年-終了年_月-月…」形式の文字列
// [備考]	CONTINUOUS では MULTI_YEAR/MULTI_MONTH が無関係なため、実際の解析期間から求める。
//			tools/cnv_thist_nc2tsv.py・cnv_tstat_nc2tsv.py の make_total_key と同じ書式・月順にすること
// [作成]	2026/12/29	Claude（VER.0.4.8.000）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static CHsString GetTotalPeriodLabel(const ConfigRun& RCFG)
{
	CHsString	strRes;
	if (RCFG.nRunMode != RUN_MODE_CONTINUOUS)
	{
		CHsString	strMnth	= GetRunMonthString(RCFG);
		strRes.Format("%04d-%04d_%s", RCFG.nYearStart, RCFG.nYearEnd, strMnth.GetBuffer());
		return strRes;
	}
	// 期間内の月を出現順に列挙（重複なし）---------------------------------------------------------
	DateTime	dt			= { RCFG.nStartYear, RCFG.nStartMonth, RCFG.nStartDay, RCFG.nStartHour };
	int			nYearEnd	= dt.year;
	bool		bUsed[13]	= {};
	CHsString	strMonths;
	for (int i = 0; i < RCFG.nRunCount; i++)
	{
		nYearEnd	= dt.year;
		if (!bUsed[dt.month])
		{
			CHsString	strTmp;
			strTmp.Format(strMonths.IsEmpty() ? "%d" : "-%d", dt.month);
			strMonths		+= strTmp.GetBuffer();
			bUsed[dt.month]	= true;
		}
		DateTimeAdvance(&dt);
	}
	strRes.Format("%04d-%04d_%s", RCFG.nStartYear, nYearEnd, strMonths.GetBuffer());
	return strRes;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	GetRunStemName
// [機能]  	実行種別に応じた出力ファイル名の共通ステム（拡張子・接尾辞なし）を生成
// [引数]  	CFG		: ConfigCore
//			RCFG	: ConfigRun
// [戻値]	生成した文字列（{RESULT_PATH}{FILE_KEY_ST}_<種別依存>）
// [備考]	MULTI_YEAR(=1) … KEY_YYYY-YYYY_MM（同月複数年）
//			その他(CONTINUOUS等) … KEY_YYYYMMDD_HH（開始日時。stat系と統一、Phase7-C3d）
//			統計TXT/NC・TMD・LOG が同一ステムを共有することで CONTINUOUS の命名差異を解消する。
// [作成]	2026/05/23	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
CHsString GetRunStemName(const ConfigCore& CFG, const ConfigRun& RCFG)
{
	CHsString	strRes;
	if (RCFG.nRunMode == RUN_MODE_MULTI_YEAR)
	{
		CHsString	strMnth	= GetRunMonthString(RCFG);
		strRes.Format("%s%s_%04d-%04d_%s",
					CFG.path.szResultPath, CFG.path.szStatFileKey,
					RCFG.nYearStart, RCFG.nYearEnd, strMnth.GetBuffer());
	}
	else
	{
		strRes.Format("%s%s_%04d%02d%02d_%02d",
				CFG.path.szResultPath, CFG.path.szStatFileKey,
				RCFG.nStartYear, RCFG.nStartMonth, RCFG.nStartDay, RCFG.nStartHour);
	}
	return strRes;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	GetCommonOutputFileName
// [機能]  	共通的な出力ファイル名生成
// [引数]  	RCFG	: 設定
// [戻値]	生成した文字列
// [備考]	ステム生成は GetRunStemName に集約（Phase7-C3d）
// [作成]	2026/04/05	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
CHsString GetCommonOutputFileName(const ConfigCore& CFG, const ConfigRun& RCFG, const char* pszName)
{
	CHsString	strFilename	= GetRunStemName(CFG, RCFG);
	strFilename	+= "_";
	strFilename	+= pszName;
	return strFilename;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	GetOutputBaseName
// [機能]	フルパスからファイル名部分を抽出
// [引数]	pszPath	: フルパス
// [戻値]	ファイル名部分
// [備考]	RESULT_PATH配下のファイル一覧出力用
// [作成]	2026/05/09	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static CHsString GetOutputBaseName(const char* pszPath)
{
	CHsString	strPath	= pszPath ? pszPath : "";
	int			p1		= strPath.ReverseFind('\\');
	int			p2		= strPath.ReverseFind('/');
	int			pos		= (p1 > p2) ? p1 : p2;
	if (pos >= 0)
	{
		return strPath.Mid(pos + 1);
	}
	return strPath;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	WriteSummaryFileLine
// [機能]	解析概要ファイルに出力ファイル1行を追記
// [引数]	fp		: 出力先
//			pszKind	: ファイル種別
//			pszPath	: フルパス
// [戻値]	なし
// [備考]	ファイル名未設定の場合は何もしない
// [作成]	2026/05/09	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void WriteSummaryFileLine(FILE* fp, const char* pszKind, const char* pszPath)
{
	if (!fp || !pszPath || pszPath[0] == '\0')	{	return;		}
	CHsString	strBase	= GetOutputBaseName(pszPath);
	fprintf(fp, "%s\t%s\t%s\n", pszKind ? pszKind : "", strBase.GetBuffer(), pszPath);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

// [関数]	OutputAnalysisSummary
// [機能]	解析概要ファイルを出力
// [引数]	DEM		: DEM情報
//			AMD		: 初回ロードAMeDAS情報
//			AN		: 解析情報
//			CFG		: 共通設定
//			RCFG	: 実行設定
// [戻値]	なし
// [備考]	GetCommonOutputFileName(CFG, RCFG, "analysis_summary.txt") に出力する
// [作成]	2026/05/09	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void OutputAnalysisSummary(const DataDEM& DEM, const DataAMeDAS& AMD, const DataAnal& AN, const ConfigCore& CFG, const ConfigRun& RCFG)
{
	OutputContext& CTX 		= g_OUT;
	CHsString	strFilename	= GetCommonOutputFileName(CFG, RCFG, "analysis_summary.txt");
	FILE*		fp			= fopen(strFilename.GetBuffer(), "w");
	if (!fp)
	{
		PRINTF("OutputAnalysisSummary() open failed: %s\n", strFilename.GetBuffer());
		return;
	}

	std::time_t	t	= std::time(nullptr);
	std::tm		tm	= HsLocalTime(t);
	char		szNow[32] = {};
	std::strftime(szNow, sizeof(szNow), "%Y-%m-%d %H:%M:%S", &tm);

	CHsString	strMonths	= GetRunMonthString(RCFG);

	fprintf(fp, "AMT_ANALYSIS_SUMMARY\n");
	fprintf(fp, "generated_at\t%s\n", szNow);
	fprintf(fp, "\n[RUN]\n");
	fprintf(fp, "MODE\t%d\t%s\n", RCFG.nRunMode, GetRunModeName(RCFG.nRunMode));	// 番号+名前併記（7-11。回帰ハーネスは番号部のみ比較）
	fprintf(fp, "FILE_KEY\t%s\n", CFG.path.szFileKey);
	fprintf(fp, "FILE_KEY_ST\t%s\n", CFG.path.szStatFileKey);
	if (RCFG.nRunMode == RUN_MODE_MULTI_YEAR)
	{
		fprintf(fp, "YEAR_START\t%d\n", RCFG.nYearStart);
		fprintf(fp, "YEAR_END\t%d\n", RCFG.nYearEnd);
		fprintf(fp, "MONTHS\t%s\n", strMonths.GetBuffer());
	}
	else
	{
		fprintf(fp, "START\t%04d-%02d-%02d %02d:00\n",
				RCFG.nStartYear, RCFG.nStartMonth, RCFG.nStartDay, RCFG.nStartHour);
		fprintf(fp, "RUN_DAYS\t%d\n", RCFG.nRunDays);
		fprintf(fp, "RUN_COUNT\t%d\n", RCFG.nRunCount);
	}
	fprintf(fp, "PARALLEL_SLICES\t%d\n", CFG.exec.nParallelSlices);
	fprintf(fp, "USE_NBR_FLOAT\t%d\n", CFG.exec.nNbrFloatMode);
	fprintf(fp, "ALTW_CACHE\t%d\n", CFG.exec.nAltWCache);

	fprintf(fp, "\n[PATH]\n");
	fprintf(fp, "RESULT_PATH\t%s\n", CFG.path.szResultPath);
	fprintf(fp, "AMEDAS_PATH\t%s\n", CFG.path.szAMeDASPath);
	fprintf(fp, "DEM_PATH\t%s\n", CFG.path.szDemPath);
	fprintf(fp, "TERRAIN_DEM_PATH\t%s\n", CFG.path.szTerrainDemPath);

	fprintf(fp, "\n[DEM]\n");
	fprintf(fp, "file\t%s\n", DEM.szFileName);
	fprintf(fp, "lon_origin\t%.9f\n", DEM.dLonOrigin);
	fprintf(fp, "lat_origin\t%.9f\n", DEM.dLatOrigin);
	fprintf(fp, "res_x\t%.9f\n", DEM.dResX);
	fprintf(fp, "res_y\t%.9f\n", DEM.dResY);
	fprintf(fp, "width\t%d\n", DEM.nWidth);
	fprintf(fp, "height\t%d\n", DEM.nHeight);
	fprintf(fp, "land_pixels\t%d\n", AN.nLandCount);

	fprintf(fp, "\n[INTERP]\n");
	fprintf(fp, "METHOD\t%d\t%s\n", CFG.interp.nInterpMethod, GetInterpMethodName(CFG.interp.nInterpMethod));
	fprintf(fp, "METHOD_ACTUAL\t%d\t%s\n", InterpMethodToInt(AN.interp.method), GetInterpMethodName(AN.interp.method));
	fprintf(fp, "COAST_L\t%.3f\n", AN.interp.coast_L);
	fprintf(fp, "BARNES_KAPPA_FAC\t%.6f\n", AN.interp.barnes_kappa_fac);

	fprintf(fp, "\n[EXT_ANAL]\n");
	fprintf(fp, "PROB_MODE\t%d\n", CFG.anal.nAnalProb);
	fprintf(fp, "CENTROID\t%d\n", CFG.anal.nAnalCentroid);
	fprintf(fp, "AREA_STAT\t%d\n", CFG.anal.nAnalAreaStat);
	fprintf(fp, "AREA_HIST\t%d\n", CFG.anal.nAnalAreaHist);
	fprintf(fp, "OPT_FLOW\t%d\n", CFG.anal.nAnalOptFlow);

	fprintf(fp, "\n[STATION]\n");
	fprintf(fp, "first_loaded_year_month\t%04d%02d\n", AMD.year, AMD.month);
	fprintf(fp, "first_loaded_station_count\t%d\n", AMD.count);
	fprintf(fp, "stdat_output\t%d\n", CFG.log.nOutLog_StDat);
	fprintf(fp, "stdat_file\t%s\n", CTX.logStDat.GetFileName());
	fprintf(fp, "detail_source\tST_NBR_EVAL\n");
	fprintf(fp, "note\tDetailed station metadata, neighbor stations, terrain features, and correction terms should be obtained by ST_NBR_EVAL when needed.\n");

	fprintf(fp, "\n[TEMP_STAT]\n");
	fprintf(fp, "HOUR_OUT\t%d\n", CFG.tempStat.nTempStatOutHour);
	fprintf(fp, "DAY_OUT\t%d\n", CFG.tempStat.nTempStatOutDay);
	fprintf(fp, "MONTH_OUT\t%d\n", CFG.tempStat.nTempStatOutMth);
	fprintf(fp, "TOTAL_OUT\t%d\n", CFG.tempStat.nTempStatOutAll);
	fprintf(fp, "NUM_DEC\t%d\n", CFG.tempStat.nTempStatNumDec);

	fprintf(fp, "\n[TEMP_HIST]\n");
	fprintf(fp, "HOUR_OUT\t%d\n", CFG.tempHist.nTempHistOutHour);
	fprintf(fp, "DAY_OUT\t%d\n", CFG.tempHist.nTempHistOutDay);
	fprintf(fp, "MONTH_OUT\t%d\n", CFG.tempHist.nTempHistOutMth);
	fprintf(fp, "TOTAL_OUT\t%d\n", CFG.tempHist.nTempHistOutAll);
	fprintf(fp, "MIN\t%d\n", CFG.tempHist.nTempHistMin);
	fprintf(fp, "MAX\t%d\n", CFG.tempHist.nTempHistMax);
	fprintf(fp, "BIN\t%d\n", CFG.tempHist.nTempHistBin);

	fprintf(fp, "\n[THRESHOLD]\n");
	fprintf(fp, "COUNT\t%d\n", CFG.threshold.nCntThresholds);
	fprintf(fp, "VALUES");
	for (int i = 0; i < CFG.threshold.nCntThresholds; i++)
	{
		fprintf(fp, "\t%d", CFG.threshold.nvThresholds[i]);
	}
	fprintf(fp, "\n");
	fprintf(fp, "HOUR_OUT\t%d\n", CFG.thrOut.nThrHourOut);
	fprintf(fp, "LO_OUT\t%d\n", CFG.thrOut.nThrLoOut);
	fprintf(fp, "HI_OUT\t%d\n", CFG.thrOut.nThrHiOut);

	fprintf(fp, "\n[AREA]\n");
	fprintf(fp, "COUNT\t%d\n", CFG.area.nAreas);
	fprintf(fp, "ALL_LAND_PIXELS\t%u\n", AN.area.nAreaLandPx[AREA_DEF_MAX]);
	fprintf(fp, "id\tname\tland_pixels\n");
	fprintf(fp, "%d\t全域\t%u\n", AREA_DEF_MAX, AN.area.nAreaLandPx[AREA_DEF_MAX]);
	for (int ai = 0; ai < CFG.area.nAreas; ai++)
	{
		fprintf(fp, "%d\t%s\t%u\n", ai, CFG.area.areaDefs[ai].szName, AN.area.nAreaLandPx[ai]);
	}

	fprintf(fp, "\n[OUTPUT_FILES]\n");
	fprintf(fp, "kind\tfile\tpath\n");
	WriteSummaryFileLine(fp, "analysis_summary", strFilename.GetBuffer());
	WriteSummaryFileLine(fp, "log", g_LF.GetFileName());
	WriteSummaryFileLine(fp, "stdat_nc", CTX.logStDat.GetFileName());
	WriteSummaryFileLine(fp, "threshold_stat_hourly_nc", CTX.ncThrStatHr.GetFileName());
	WriteSummaryFileLine(fp, "temp_stat_hourly_nc", CTX.ncTempStatHr.GetFileName());
	WriteSummaryFileLine(fp, "temp_hist_hourly_nc", CTX.ncTempHistHr.GetFileName());
	WriteSummaryFileLine(fp, "bound_centroid_nc", CTX.ncBoundCentroid.GetFileName());

	static const char* s_toutName[TOUT_MAX_CNT] =
	{
		"prob_exectime_day_txt",
		"prob_exectime_month_txt",
		"prob_monthly_txt",
		"prob_histgram_txt",
		"prob_hi_monthly_txt",
		"prob_hi_histgram_txt",
		"bound_centroid_legacy_txt",
		"threshold_hi_stat_monthly_txt",
		"threshold_stat_hourly_txt",
		"threshold_lo_stat_monthly_txt",
		"temp_stat_hourly_txt",
		"temp_stat_daily_txt",
		"temp_stat_monthly_txt",
		"temp_stat_total_txt",
		"area_land_pixels_txt",
		"temp_hist_hourly_txt",
		"temp_hist_daily_txt",
		"temp_hist_monthly_txt",
		"temp_hist_total_txt",
		"bound_centroid_txt"
	};
	for (int i = 0; i < TOUT_MAX_CNT; i++)
	{
		WriteSummaryFileLine(fp, s_toutName[i], CTX.aTOUT[i].GetFileName());
	}

	fclose(fp);
	PRINTF("OutputAnalysisSummary: %s\n", strFilename.GetBuffer());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitOutputTempStat
// [機能]	気温統計ファイルを初期化（ヘッダ書き込み、Hour/Day/Mth/All共通）
// [引数]	CFG  : ConfigCore
//			RCFG : ConfigRun
//			nToutIdx	: 書込先 OutputContext.aTOUT インデックス
//			nOutMode	: 出力モード、0:時別、1:日別、2:月別、3:全体
// [戻値]	なし
// [備考]	出力先: KEY_YYYY-YYYY_MM_temp_stat_hourly.txt 等
//			カラム: DateTime, Year, Month, Day, Hour,
//			        All_avg, All_min, All_max, All_med,
//			        [エリア名]_avg, _min, _max, _med ...
// [作成]	2026/04/07
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void InitOutputTempStatCore(OutputContext& CTX, const ConfigCore& CFG, const ConfigRun& RCFG, int nToutIdx, int nOutMode)
{
	// 条件チェック=================================================================================
	if (CFG.anal.nAnalAreaStat < 1)		{	return;		}

	// 実装本体=====================================================================================
	// ヘッダ行1: 識別子----------------------------------------------------------------------------
	switch (nOutMode)
	{
	case 0:		CTX.aTOUT[nToutIdx].Print("Temperature Stat hourly\n");		break;
	case 1:		CTX.aTOUT[nToutIdx].Print("Temperature Stat daily\n");		break;
	case 2:		CTX.aTOUT[nToutIdx].Print("Temperature Stat monthly\n");	break;
	case 3:		CTX.aTOUT[nToutIdx].Print("Temperature Stat total\n");		break;
	}
	// ヘッダ行2: エリア名（4項目分）---------------------------------------------------------------
	CTX.aTOUT[nToutIdx].Print("エリア");
	switch (nOutMode)
	{
	case 0:		CTX.aTOUT[nToutIdx].Print("\t\t\t\t\t");					break;
	case 1:		CTX.aTOUT[nToutIdx].Print("\t\t\t\t");						break;
	case 2:		CTX.aTOUT[nToutIdx].Print("\t\t\t");						break;
	case 3:		CTX.aTOUT[nToutIdx].Print("\t");							break;
	}
	CTX.aTOUT[nToutIdx].Print("全域\t\t\t");
	for (int ai = 0; ai < CFG.area.nAreas; ai++)
	{
		const char* nm = CFG.area.areaDefs[ai].szName;
		CTX.aTOUT[nToutIdx].Print("\t%s\t\t\t", nm);
	}
	CTX.aTOUT[nToutIdx].Print("\n");
	// ヘッダ行3: 項目種類--------------------------------------------------------------------------
	switch (nOutMode)
	{
	case 0:		CTX.aTOUT[nToutIdx].Print("日時\t年\t月\t日\t時");			break;
	case 1:		CTX.aTOUT[nToutIdx].Print("日時\t年\t月\t日");				break;
	case 2:		CTX.aTOUT[nToutIdx].Print("日時\t年\t月");					break;
	case 3:		CTX.aTOUT[nToutIdx].Print("期間");							break;
	}
	for (int ai = -1; ai < CFG.area.nAreas; ai++)
	{
		CTX.aTOUT[nToutIdx].Print("\t平均\t最低\t最高\t中央値");
	}
	CTX.aTOUT[nToutIdx].Print("\n");
	CTX.aTOUT[nToutIdx].Flush();
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	HsRoundNoNegZero
// [機能]	浮動小数点数を指定桁数で丸め、負のゼロを正のゼロに変換する
// [引数]	number	: 丸める数値
//			n		: 丸める桁数
// [戻値]	丸めた数値
// [備考]	負のゼロは正のゼロに変換される
// [作成]	2026/05/17	VER.0.4.6.162
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline float HsRoundNoNegZero(float number, int n)
{
	float	ret	= HsRound(number, n);
	if (ret == 0.0f)
	{
		ret = 0.0f;		// -0.0f を +0.0f に正規化（-0.0f==0.0f が真であることを利用。no-opではない）
	}
	return ret;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CalcMedianFromHist（static、P3-2、8-7）
// [機能]	ヒストグラムから中央値を導出する（総数の過半数に達する最初のビンの中心値）。
//			uint32_t時別ヒストグラム用。期間統計はCalcMedianFromHist64を使用する。
// [引数]	hist		: ヒストグラム配列（1エリア分）
//			nBins		: ビン数（時別TEMP_HIST_BINS）
//			fBinRes		: ビン幅 [℃]（時別TEMP_HIST_RES）。下限はTEMP_HIST_MIN
//			fFallback	: ループ完走時（理論上到達しない）の返却値（従来実装の fAvg 初期値と同義）
// [戻値]	中央値 [℃]
// [備考]	従来の中央値定義を維持。丸めは呼出側
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static float CalcMedianFromHist(const uint32_t* hist, int nBins, float fBinRes, float fFallback)
{
	uint64_t	total	= 0;
	for (int b = 0; b < nBins; b++)
	{
		total += hist[b];
	}
	const uint64_t	half	= (total + 1) / 2;
	uint64_t		accum	= 0;
	for (int b = 0; b < nBins; b++)
	{
		accum += hist[b];
		if (accum >= half)
		{
			return TEMP_HIST_MIN + (b + 0.5f) * fBinRes;
		}
	}
	return fFallback;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数] CalcMedianFromHist64
// [機能] 64bit期間ヒストグラムから既存定義の中央値を導出する
// [引数] hist      : 1エリア分のuint64_t件数配列
//        nBins     : 要素数。期間ヒストグラムではTHIST_BINS
//        fBinRes   : ビン幅[℃]。期間ではTHIST_RES。下限はTEMP_HIST_MIN
//        fFallback : 無効引数またはループ完走時の返却値
// [戻値] 累積件数が(total+1)/2以上となる最初のビンの中心値[℃]
// [備考] 偶数件数は下側順位。総件数0では既存同様に先頭ビン中心値を返す
static float CalcMedianFromHist64(const uint64_t* hist, int nBins, float fBinRes, float fFallback)
{
	if (!hist || nBins <= 0)
	{
		return fFallback;
	}
	uint64_t	total	= 0;
	for (int b = 0; b < nBins; b++)
	{
		total += hist[b];
	}
	const uint64_t	half	= total / 2 + total % 2;
	uint64_t		accum	= 0;
	for (int b = 0; b < nBins; b++)
	{
		accum += hist[b];
		if (accum >= half)
		{
			return TEMP_HIST_MIN + (b + 0.5f) * fBinRes;
		}
	}
	return fFallback;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	BuildAreaOutputOrder（static、P3-2、8-8）
// [機能]	出力列順（先頭=全域、以降=エリア0..nAreas-1）→ 格納添字（全域=AREA_DEF_MAX）の変換表を構築する。
//			OutputTempStat系/OutputTempHistCore の5重複初期化を一本化。
// [引数]	areaIdx	: [out] 変換表 [OBTAIN_AREA]（[0]=AREA_DEF_MAX、[1..nAreas]=0..nAreas-1）
//			nAreas	: エリア数
// [戻値]	出力列数（1 + nAreas）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int BuildAreaOutputOrder(int* areaIdx, int nAreas)
{
	areaIdx[0] = AREA_DEF_MAX;
	for (int ai = 0; ai < nAreas; ai++)
	{
		areaIdx[ai + 1] = ai;
	}
	return 1 + nAreas;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	OutputTempStatHour
// [機能]	時間別気温統計（平均/最低/最高/中央値）を計算しTSVに1行出力
// [引数]	AN		: DataAnal
//			CFG		: ConfigCore
//			dt		: 現在日時
//			step	: 時間ループのステップ番号
// [戻値]	なし
// [備考]	出力専用。通常経路の累積と時別ヒストグラムのクリアは、共通出力後のFinalizeTempStatStepが担当する
// [作成]	2026/05/17	VER.0.4.6.162
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void OutputTempStatHour(DataAnal& AN, const ConfigCore& CFG, const DateTime& dt, int step)
{
	OutputContext& CTX 		= g_OUT;
	// 実行チェック=================================================================================
	if (CFG.anal.nAnalAreaStat < 1)						{	return;		}
	if (!HasAnyOutput(CFG.tempStat.nTempStatOutHour))	{	return;		}
	if (!AN.stats.pTempHistBuf)							{	return;		}

	// 実装本体=====================================================================================
	CHsCrono crST;
	crST.Reset();
	// 初期化=======================================================================================
	int			areaIdx[OBTAIN_AREA];
	const int	nOut	= BuildAreaOutputOrder(areaIdx, CFG.area.nAreas);	// 全域 + 各エリア（P3-2）
	// 出力フォーマット（小数点以下1桁 or 2桁）-----------------------------------------------------
	CHsString	strFmt;
	if (CFG.tempStat.nTempStatNumDec == 1)		{	strFmt	= "\t%.1f\t%.1f\t%.1f\t%.1f";		}
	else										{	strFmt	= "\t%.2f\t%.2f\t%.2f\t%.2f";		}
	// Multi並列モード時はサブステップ対応プールを参照----------------------------------------------
	const int       multiSub = AN.multi.SubStep();		// アクティブ時のサブステップ、非アクティブ時は -1
	const bool      multiAct = AN.multi.IsActive();
	const uint32_t* histBase = (multiAct && AN.multi.pMultiTempHistPool)
		? AN.multi.pMultiTempHistPool + (size_t)multiSub * OBTAIN_AREA * TEMP_HIST_BINS
		: AN.stats.pTempHistBuf;
	// 直接統計プール（avg/min/max用）--------------------------------------------------------------
	const float*  statMin = (multiAct && AN.multi.pMultiTempMinPool)
		? AN.multi.pMultiTempMinPool + (size_t)multiSub * OBTAIN_AREA : AN.stats.fTempMin;
	const float*  statMax = (multiAct && AN.multi.pMultiTempMaxPool)
		? AN.multi.pMultiTempMaxPool + (size_t)multiSub * OBTAIN_AREA : AN.stats.fTempMax;
	const double* statSum = (multiAct && AN.multi.pMultiTempSumPool)
		? AN.multi.pMultiTempSumPool + (size_t)multiSub * OBTAIN_AREA : AN.stats.dTempSum;
	const int*    statCnt = (multiAct && AN.multi.pMultiTempCntPool)
		? AN.multi.pMultiTempCntPool + (size_t)multiSub * OBTAIN_AREA : AN.stats.nTempCnt;

	// ファイル出力時処理（NC:毎時、TXT:THINNING制御）===============================================
	const bool	doNC	= HasNcOutput(CFG.tempStat.nTempStatOutHour);
	// TXT間引き判定を関数内で実施（Phase7-B、呼出側のTHINNING判定を集約）。nThinningTPS>=1前提
	const bool	doTXT	= (step % CFG.tempStat.nThinningTPS == 0) && HasTextOutput(CFG.tempStat.nTempStatOutHour);

	if (doNC || doTXT)
	{
		bool doNCWrite = false;
		// NC: BeginTime（bit1=NC有効時、THINNINGによらず毎時）------------------------------------
		if (doNC)
		{
			doNCWrite = (CTX.ncTempStatHr.BeginTime(dt.year, dt.month, dt.day, dt.hour) >= 0);
		}
		// TXT: 列ヘッダ出力（bit0=TXT有効、かつ間引きなしステップのみ）---------------------------
		if (doTXT)
		{
			CTX.aTOUT[TOUT_TEMP_STAT_HR].Print("%04d/%02d/%02d %02d:00\t%d\t%d\t%d\t%d",
				dt.year, dt.month, dt.day, dt.hour,
				dt.year, dt.month, dt.day, dt.hour);
		}

		// データ部（TXT/NC共用ループ）-------------------------------------------------------------
		for (int oi = 0; oi < nOut; oi++)
		{
			const int		ai		= areaIdx[oi];
			const int		cnt		= statCnt[ai];

			if (cnt == 0)
			{
				if (doTXT)
				{
					CTX.aTOUT[TOUT_TEMP_STAT_HR].Print("\t\t\t\t");
				}
				continue;
			}

			// avg/min/max: 直接統計値から導出----------------------------------------------------
			const float	fAvg	= (float)(statSum[ai] / cnt);
			const float	fMin	= statMin[ai];
			const float	fMax	= statMax[ai];

			// 中央値: 0.1℃BINヒストグラムから導出（共通ヘルパ、P3-2）-----------------------------
			const float	fMed	= CalcMedianFromHist(histBase + (size_t)ai * TEMP_HIST_BINS,
													 TEMP_HIST_BINS, TEMP_HIST_RES, fAvg);

			// TXT 出力（bit0=TXT有効時）----------------------------------------------------------
			if (doTXT)
			{
				CTX.aTOUT[TOUT_TEMP_STAT_HR].Print(strFmt.GetBuffer(),
					HsRoundNoNegZero(fAvg, CFG.tempStat.nTempStatNumDec + 1),
					HsRoundNoNegZero(fMin, CFG.tempStat.nTempStatNumDec + 1),
					HsRoundNoNegZero(fMax, CFG.tempStat.nTempStatNumDec + 1),
					// 7-4: 中央値も avg/min/max と同じ四捨五入(HsRoundNoNegZero, num_dec+1)で統一（CLAUDE.md 一致規約）。
					//      変換スクリプト tools/cnv_tstat_nc2tsv.py 側も hs_round で一致させる（NCには素のfMedを格納し読取側で丸め）。
					HsRoundNoNegZero(fMed, CFG.tempStat.nTempStatNumDec + 1));
			}

			// NC 出力（bit1=NC有効時）: entity_id = ai (AREA_DEF_MAX for 全域)------------------
			if (doNCWrite)
			{
				CTX.ncTempStatHr.SetValueById(0, (int32_t)ai, fAvg);
				CTX.ncTempStatHr.SetValueById(1, (int32_t)ai, fMin);
				CTX.ncTempStatHr.SetValueById(2, (int32_t)ai, fMax);
				CTX.ncTempStatHr.SetValueById(3, (int32_t)ai, fMed);
			}
		}
		if (doTXT)	{	CTX.aTOUT[TOUT_TEMP_STAT_HR].Print("\n");	}
	}

	g_TML.SetData(PROC_TM_OutputTempStatHour, crST.msec());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	OutputTempStatDay
// [機能]	日別気温統計（平均/最低/最高/中央値）を計算しTSVに1行出力
// [引数]	AN		: DataAnal
//			CFG		: ConfigCore
//			dt		: 現在日時
// [戻値]	なし
// [備考]	出力専用。日別領域はFlushTempStatDay内のResetTempStatDayが出力後にリセットする
// [作成]	2026/05/17	VER.0.4.6.162
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void OutputTempStatDay(DataAnal& AN, const ConfigCore& CFG, const DateTime& dt)
{
	OutputContext& CTX 		= g_OUT;
	// 実行チェック=================================================================================
	if (CFG.anal.nAnalAreaStat < 1)					{	return;		}
	if (CFG.tempStat.nTempStatOutDay < 1)			{	return;		}
	if (!AN.stats.pTHistDayBuf)						{	return;		}
	// 当日の有効データなし（CONTINUOUS途中開始の前日など）は日付行ごと出力しない（P3-7、レビュー6-8）
	// 全域は全陸地を含むため、全域カウント0 ⇔ 当日データなし
	if (AN.stats.nTempCntDay[AREA_DEF_MAX] == 0)	{	return;		}

	// 実装本体=====================================================================================
	CHsCrono crST;
	crST.Reset();

	int			areaIdx[OBTAIN_AREA];
	const int	nOut	= BuildAreaOutputOrder(areaIdx, CFG.area.nAreas);	// P3-2
	// 出力フォーマット（小数点以下1桁 or 2桁）-----------------------------------------------------
	CHsString	strFmt;
	if (CFG.tempStat.nTempStatNumDec == 1)		{	strFmt	= "\t%.1f\t%.1f\t%.1f\t%.1f";		}
	else							{	strFmt	= "\t%.2f\t%.2f\t%.2f\t%.2f";		}

	// 列ヘッダ出力=================================================================================
	CTX.aTOUT[TOUT_TEMP_STAT_DAY].Print("%04d/%02d/%02d\t%d\t%d\t%d",
			dt.year, dt.month, dt.day, dt.year, dt.month, dt.day);

	// データ部出力=================================================================================
	for (int oi = 0; oi < nOut; oi++)
	{
		const int ai = areaIdx[oi];
		if (AN.stats.nTempCntDay[ai] == 0)
		{
			CTX.aTOUT[TOUT_TEMP_STAT_DAY].Print("\t\t\t\t");
			continue;
		}
		// avg/min/max: 直接統計値から導出
		const float fAvg = (float)(AN.stats.dTempSumDay[ai] / AN.stats.nTempCntDay[ai]);
		const float fMin = AN.stats.fTempMinDay[ai];
		const float fMax = AN.stats.fTempMaxDay[ai];
		// 中央値: 0.5℃BINヒストグラムから導出（共通ヘルパ、P3-2）
		const float fMed = CalcMedianFromHist64(AN.stats.pTHistDayBuf + (size_t)ai * THIST_BINS,
											  THIST_BINS, THIST_RES, fAvg);
		CTX.aTOUT[TOUT_TEMP_STAT_DAY].Print(strFmt.GetBuffer(),
			HsRoundNoNegZero(fAvg, CFG.tempStat.nTempStatNumDec + 1),
			HsRoundNoNegZero(fMin, CFG.tempStat.nTempStatNumDec + 1),
			HsRoundNoNegZero(fMax, CFG.tempStat.nTempStatNumDec + 1),
			HsRoundNoNegZero(fMed, CFG.tempStat.nTempStatNumDec + 1));	// 7-4: 中央値も四捨五入で統一（cnv_tstat_nc2tsv.py hs_round と一致）
	}
	CTX.aTOUT[TOUT_TEMP_STAT_DAY].Print("\n");
	g_TML.SetData(PROC_TM_OutputTempStatDay, crST.msec());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	OutputTempStatMth
// [機能]	月別気温統計（平均/最低/最高/中央値）を計算しTSVに1行出力
// [引数]	AN		: DataAnal
//			CFG		: ConfigCore
//			dt		: 現在日時
// [戻値]	なし
// [備考]	出力専用。月別領域はFlushMonthTemperature内のResetTempStatMonthが出力後にリセットする
// [作成]	2026/05/17	VER.0.4.6.162
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void OutputTempStatMth(DataAnal& AN, const ConfigCore& CFG, const DateTime& dt)
{
	OutputContext& CTX 		= g_OUT;
	// 実行チェック=================================================================================
	if (CFG.anal.nAnalAreaStat < 1)				{	return;		}
	if (CFG.tempStat.nTempStatOutMth < 1)		{	return;		}
	if (!AN.stats.pTHistMthBuf)					{	return;		}

	// 実装本体=====================================================================================
	CHsCrono crST;
	crST.Reset();

	int			areaIdx[OBTAIN_AREA];
	const int	nOut	= BuildAreaOutputOrder(areaIdx, CFG.area.nAreas);	// P3-2
	// 出力フォーマット（小数点以下1桁 or 2桁）-----------------------------------------------------
	CHsString	strFmt;
	if (CFG.tempStat.nTempStatNumDec == 1)		{	strFmt	= "\t%.1f\t%.1f\t%.1f\t%.1f";		}
	else								{	strFmt	= "\t%.2f\t%.2f\t%.2f\t%.2f";		}

	// 列ヘッダ出力=================================================================================
	CTX.aTOUT[TOUT_TEMP_STAT_MTH].Print("%04d/%02d\t%d\t%d",
			dt.year, dt.month, dt.year, dt.month);

	// データ部出力=================================================================================
	for (int oi = 0; oi < nOut; oi++)
	{
		const int	ai = areaIdx[oi];
		if (AN.stats.nTempCntMth[ai] == 0)
		{
			CTX.aTOUT[TOUT_TEMP_STAT_MTH].Print("\t\t\t\t");
			continue;
		}
		// avg/min/max: 直接統計値から導出
		const float		fAvg	= (float)(AN.stats.dTempSumMth[ai] / AN.stats.nTempCntMth[ai]);
		const float		fMin	= AN.stats.fTempMinMth[ai];
		const float		fMax	= AN.stats.fTempMaxMth[ai];
		// 中央値: 0.5℃BINヒストグラムから導出（共通ヘルパ、P3-2）
		const float		fMed	= CalcMedianFromHist64(AN.stats.pTHistMthBuf + (size_t)ai * THIST_BINS,
													 THIST_BINS, THIST_RES, fAvg);
		CTX.aTOUT[TOUT_TEMP_STAT_MTH].Print(strFmt.GetBuffer(),
			HsRoundNoNegZero(fAvg, CFG.tempStat.nTempStatNumDec + 1),
			HsRoundNoNegZero(fMin, CFG.tempStat.nTempStatNumDec + 1),
			HsRoundNoNegZero(fMax, CFG.tempStat.nTempStatNumDec + 1),
			HsRoundNoNegZero(fMed, CFG.tempStat.nTempStatNumDec + 1));	// 7-4: 中央値も四捨五入で統一（cnv_tstat_nc2tsv.py hs_round と一致）
	}
	CTX.aTOUT[TOUT_TEMP_STAT_MTH].Print("\n");
	g_TML.SetData(PROC_TM_OutputTempStatMth, crST.msec());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	OutputTempStatAll
// [機能]	全期間気温統計（平均/最低/最高/中央値）を計算しTSVに1行出力
// [引数]	AN		: DataAnal
//			CFG		: ConfigCore
//			dt		: 現在日時
// [戻値]	なし
// [備考]	なし
// [作成]	2026/05/17	VER.0.4.6.162
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void OutputTempStatAll(DataAnal& AN, const ConfigCore& CFG, const ConfigRun& RCFG)
{
	OutputContext& CTX 		= g_OUT;
	// 実行チェック=================================================================================
	if (CFG.anal.nAnalAreaStat < 1)				{	return;		}
	if (CFG.tempStat.nTempStatOutAll < 1)		{	return;		}
	if (!AN.stats.pTHistAllBuf)					{	return;		}

	// 実装本体=====================================================================================
	int			areaIdx[OBTAIN_AREA];
	const int	nOut	= BuildAreaOutputOrder(areaIdx, CFG.area.nAreas);	// P3-2
	// 出力フォーマット（小数点以下1桁 or 2桁）-----------------------------------------------------
	CHsString	strFmt;
	if (CFG.tempStat.nTempStatNumDec == 1)		{	strFmt	= "\t%.1f\t%.1f\t%.1f\t%.1f";		}
	else										{	strFmt	= "\t%.2f\t%.2f\t%.2f\t%.2f";		}

	// 列ヘッダ出力=================================================================================
	CHsString strText	= GetTotalPeriodLabel(RCFG);
	CTX.aTOUT[TOUT_TEMP_STAT_ALL].Print("%s", strText.GetBuffer());

	// データ部出力=================================================================================
	for (int oi = 0; oi < nOut; oi++)
	{
		const int	ai = areaIdx[oi];
		if (AN.stats.nTempCntAll[ai] == 0)
		{
			CTX.aTOUT[TOUT_TEMP_STAT_ALL].Print("\t\t\t\t");
			continue;
		}
		// avg/min/max: 直接統計値から導出
		const float			fAvg	= (float)(AN.stats.dTempSumAll[ai] / AN.stats.nTempCntAll[ai]);
		const float			fMin	= AN.stats.fTempMinAll[ai];
		const float			fMax	= AN.stats.fTempMaxAll[ai];
		// 中央値: 0.5℃BINヒストグラムから導出（共通ヘルパ、P3-2）
		const float			fMed	= CalcMedianFromHist64(AN.stats.pTHistAllBuf + (size_t)ai * THIST_BINS,
														 THIST_BINS, THIST_RES, fAvg);
		CTX.aTOUT[TOUT_TEMP_STAT_ALL].Print(strFmt.GetBuffer(),
			HsRoundNoNegZero(fAvg, CFG.tempStat.nTempStatNumDec + 1),
			HsRoundNoNegZero(fMin, CFG.tempStat.nTempStatNumDec + 1),
			HsRoundNoNegZero(fMax, CFG.tempStat.nTempStatNumDec + 1),
			HsRoundNoNegZero(fMed, CFG.tempStat.nTempStatNumDec + 1));	// 7-4: 中央値も四捨五入で統一（cnv_tstat_nc2tsv.py hs_round と一致）
	}
	CTX.aTOUT[TOUT_TEMP_STAT_ALL].Print("\n");
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitOutputAreaLandPx
// [機能]  	エリア別陸地ピクセル数ファイルを出力（初期化時1回、ヘッダ＋データ1行）
// [引数]	CFG  : 解析基本設定（ConfigCore）
//			RCFG : 運転制御用設定（ConfigRun）
//			AN	 : DataAnal（area.nAreaLandPx 参照）
// [戻値]	なし
// [備考]	なし
// [作成]	2026/03/23	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void InitOutputAreaLandPx(const ConfigCore& CFG, const ConfigRun& RCFG, const DataAnal& AN)
{
	OutputContext& CTX 		= g_OUT;
	// 実行チェック=================================================================================
	if (CFG.anal.nAnalAreaStat < 1)		{	return;		}

	// ファイル名生成===============================================================================
	CHsString	strFilename	= GetCommonOutputFileName(CFG, RCFG, "area_land_pixels.txt");
	CTX.aTOUT[TOUT_AREA_LAND_PX].Open(strFilename);

	// ヘッダ行1: 識別子============================================================================
	CTX.aTOUT[TOUT_AREA_LAND_PX].Print("HSSAMEDAS_AREA_LAND_PX\tAREAS=%d\n", CFG.area.nAreas);
	// ヘッダ行2: エリア名--------------------------------------------------------------------------
	CTX.aTOUT[TOUT_AREA_LAND_PX].Print("全域");
	for (int ai = 0; ai < CFG.area.nAreas; ai++)
	{
		CTX.aTOUT[TOUT_AREA_LAND_PX].Print("\t%s", CFG.area.areaDefs[ai].szName);
	}
	CTX.aTOUT[TOUT_AREA_LAND_PX].Print("\n");

	// データ行（初期化時1回のみ）==================================================================
	CTX.aTOUT[TOUT_AREA_LAND_PX].Print("%u", AN.area.nAreaLandPx[AREA_DEF_MAX]);
	for (int ai = 0; ai < CFG.area.nAreas; ai++)
	{
		CTX.aTOUT[TOUT_AREA_LAND_PX].Print("\t%u", AN.area.nAreaLandPx[ai]);
	}
	CTX.aTOUT[TOUT_AREA_LAND_PX].Print("\n");
	CTX.aTOUT[TOUT_AREA_LAND_PX].Flush();
	CTX.aTOUT[TOUT_AREA_LAND_PX].Close();
	PRINTF("InitOutputAreaLandPx: All=%u\n", AN.area.nAreaLandPx[AREA_DEF_MAX]);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitOutputThrStatHour
// [機能]  	時別統計を出力するファイルのヘッダ設定
// [引数]	CFG  : 解析基本設定（ConfigCore）
//			RCFG : 運転制御用設定（ConfigRun）
// [戻値]	なし
// [備考]	なし
// [作成]	2026/04/08	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void InitOutputThrStatHour(const ConfigCore& CFG, const ConfigRun& RCFG)
{
	OutputContext& CTX 		= g_OUT;
	// 実行チェック=================================================================================
	if (!HasTextOutput(CFG.thrOut.nThrHourOut))								{ return; }
	if (strcmp(CFG.meta.szType, "main") == 0 && CFG.anal.nAnalAreaStat < 1)	{ return; }

	// ファイル名生成===============================================================================
	CHsString	strFilename	= GetCommonOutputFileName(CFG, RCFG, "threshold_stat_hourly.txt");
	CTX.aTOUT[TOUT_AREA_STAT_HR].Open(strFilename);

	// ヘッダ作成===================================================================================
	const int	nBits		= CFG.threshold.nCntThresholds;
	const int	nAreas		= CFG.area.nAreas;
	const int	nObtain		= nAreas + 1;			// 全域 + エリア数
	// ヘッダ行1: 識別子============================================================================
	CTX.aTOUT[TOUT_AREA_STAT_HR].Print("HSSAMEDAS_HOURLY_STAT\tAREAS=%d\tBITS=%d\n", nAreas, nBits);
	// ヘッダ行2: ブロック種類（比率ブロック先頭、pxブロック後）====================================
	// 先頭5列(年月日時刻タイムスタンプ)分のタブ
	CTX.aTOUT[TOUT_AREA_STAT_HR].Print("\t\t\t\t\t比率(%%)");
	for (int c = 1; c < nBits; c++)
	{
		for (int k = 0; k < nObtain; k++)	{ CTX.aTOUT[TOUT_AREA_STAT_HR].Print("\t"); }
	}
	for (int k = 1; k < nObtain; k++)		{ CTX.aTOUT[TOUT_AREA_STAT_HR].Print("\t"); }
	if (CFG.thrOut.nThrCntFg)
	{
		CTX.aTOUT[TOUT_AREA_STAT_HR].Print("\tピクセル数");
	}
	CTX.aTOUT[TOUT_AREA_STAT_HR].Print("\n");
	// ヘッダ行3: 閾値=============================================================================
	CTX.aTOUT[TOUT_AREA_STAT_HR].Print("閾値\t\t\t\t");
	// ratioブロック
	for (int c = 0; c < nBits; c++)
	{
		CTX.aTOUT[TOUT_AREA_STAT_HR].Print("\t%d℃", CFG.threshold.nvThresholds[c]);
		for (int ai = 0; ai < nAreas; ai++)	{ CTX.aTOUT[TOUT_AREA_STAT_HR].Print("\t"); }
	}
	// pxブロック（オプション）
	if (CFG.thrOut.nThrCntFg)
	{
		for (int c = 0; c < nBits; c++)
		{
			CTX.aTOUT[TOUT_AREA_STAT_HR].Print("\t%d℃", CFG.threshold.nvThresholds[c]);
			for (int ai = 0; ai < nAreas; ai++)	{ CTX.aTOUT[TOUT_AREA_STAT_HR].Print("\t"); }
		}
	}
	CTX.aTOUT[TOUT_AREA_STAT_HR].Print("\n");
	// ヘッダ行4: エリア名=========================================================================
	CTX.aTOUT[TOUT_AREA_STAT_HR].Print("年月日時刻\t年\t月\t日\t時");
	// ratioブロック
	for (int c = 0; c < nBits; c++)
	{
		CTX.aTOUT[TOUT_AREA_STAT_HR].Print("\t全域");
		for (int ai = 0; ai < nAreas; ai++)	{ CTX.aTOUT[TOUT_AREA_STAT_HR].Print("\t%s", CFG.area.areaDefs[ai].szName); }
	}
	// pxブロック（オプション）
	if (CFG.thrOut.nThrCntFg)
	{
		for (int c = 0; c < nBits; c++)
		{
			CTX.aTOUT[TOUT_AREA_STAT_HR].Print("\t全域");
			for (int ai = 0; ai < nAreas; ai++)	{ CTX.aTOUT[TOUT_AREA_STAT_HR].Print("\t%s", CFG.area.areaDefs[ai].szName); }
		}
	}
	CTX.aTOUT[TOUT_AREA_STAT_HR].Print("\n");
	CTX.aTOUT[TOUT_AREA_STAT_HR].Flush();
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	OutputThrStatHour
// [機能]	時間別統計をTSVファイルに出力
//		   	ファイルが存在しない場合はヘッダ行を生成
// [引数]	AN	: DataAnal（pHourlyBuf・nHourlyStepsを参照し、出力後にクリア）
//			CFG	: 閾値数、エリア定義、TXT／NetCDF出力条件
// [戻値]	なし
// [備考]	pHourlyBufが未確保またはnHourlySteps=0の場合は何もせず戻る。
//			TXTとNetCDFは同じ蓄積行を使用し、出力後にnHourlyStepsとpHourlyBufをクリアする
//			[出力レイヤ設計思想 5-B-5/8-10対応、VER.0.4.6.171]
//			hourly レベル同期点（3者）:
//				① 本関数の TXT 出力（閾値×エリアの動的カラム）
//				② CThrStatHourNC のスキーマ
//				③ tools/cnv_thrstat_nc2tsv.py --mode hourly
//			閾値順序・エリア順序・列書式（ratio/cnt）すべて Python 側と完全一致必須。
//			NC への新規派生統計（比率系）追加は不要（cnt から事後計算可能）。
// [作成]	2026/03/23	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void OutputThrStatHour(DataAnal& AN, const ConfigCore& CFG)
{
	OutputContext& CTX 		= g_OUT;
	// 実行チェック=================================================================================
	if (!AN.area.pHourlyBuf)			{	return;		}
	if (AN.area.nHourlySteps == 0)		{	return;		}

	// 実装本体=====================================================================================
	CHsCrono crST;
	crST.Reset();

	// データ書込===================================================================================
	const int	nBits		= CFG.threshold.nCntThresholds;
	const int	nAreas		= CFG.area.nAreas;
	const int	nObtain		= nAreas + 1;
	const int	blkSz		= nBits * nObtain;
	const char*	szRatioFmt	= (CFG.thrOut.nThrNumDec >= 2) ? "\t%.2f" : "\t%.1f";

	// NC 出力（bit1=NC有効時、THINNINGによらず毎時保存）-----------------------------------------
	if (HasNcOutput(CFG.thrOut.nThrHourOut))
	{
		for (int si = 0; si < AN.area.nHourlySteps; si++)
		{
			const uint32_t* row = AN.area.pHourlyBuf + (size_t)si * HOURLY_COLS_MAX;
			CTX.ncThrStatHr.WriteStep(row, nAreas, AN.area.nAreaLandPx);
		}
	}

	// TXT 出力（bit0=TXT有効時、THINNINGに従い間引き）-------------------------------------------
	if (HasTextOutput(CFG.thrOut.nThrHourOut))
	{
		for (int si = 0; si < AN.area.nHourlySteps; si += CFG.thrOut.nThinningTHR)
		{
			const uint32_t* row = AN.area.pHourlyBuf + (size_t)si * HOURLY_COLS_MAX;
			// DateTime列
			CTX.aTOUT[TOUT_AREA_STAT_HR].Print("%04u/%02u/%02u %02u:00\t%u\t%u\t%u\t%u",
					row[0], row[1], row[2], row[3],
					row[0], row[1], row[2], row[3]);
			// 比率ブロック（先頭、rowのpxから出力時にfloat計算）-----------------------------------
			{
				int col = 4;
				for (int c = 0; c < nBits; c++)
				{
					const uint32_t pxAll   = row[col++];
					const uint32_t landAll = AN.area.nAreaLandPx[AREA_DEF_MAX];
					CTX.aTOUT[TOUT_AREA_STAT_HR].Print(szRatioFmt,
							landAll > 0 ? (float)pxAll / (float)landAll * 100.0f : 0.0f);
					for (int ai = 0; ai < nAreas; ai++)
					{
						const uint32_t pxAi   = row[col++];
						const uint32_t landAi = AN.area.nAreaLandPx[ai];
						CTX.aTOUT[TOUT_AREA_STAT_HR].Print(szRatioFmt,
								landAi > 0 ? (float)pxAi / (float)landAi * 100.0f : 0.0f);
					}
				}
			}
			// ピクセル数ブロック（オプション）-----------------------------------------------------
			if (CFG.thrOut.nThrCntFg)
			{
				for (int col = 4; col < 4 + blkSz; col++)
				{
					CTX.aTOUT[TOUT_AREA_STAT_HR].Print("\t%u", row[col]);
				}
			}
			CTX.aTOUT[TOUT_AREA_STAT_HR].Print("\n");
		}
	}
	PRINTF("OutputThrStatHour: %d steps, %.3f msec.\n", AN.area.nHourlySteps, crST.msec());

	// リセット=====================================================================================
	AN.area.nHourlySteps = 0;
	memset(AN.area.pHourlyBuf, 0, (size_t)HOURLY_BUF_MAX * HOURLY_COLS_MAX * sizeof(uint32_t));

	// 事後処理=====================================================================================
	g_TML.SetData(PROC_TM_OutputThrStatHour, crST.msec());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitOutputThrStatMonth
// [機能]  	ヘッダ共通書き込み（lo/hi共用）
// [引数]	nToutIdx	: 書込先 OutputContext.aTOUT インデックス
//			CFG  : 解析基本設定（ConfigCore）
// [戻値]	なし
// [備考]	なし
// [作成]	2026/04/23	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void InitOutputThrStatMonthCore(OutputContext& CTX, int nToutIdx, const ConfigCore& CFG)
{
	const int	nBits	= CFG.threshold.nCntThresholds;
	// ヘッダ行1: 識別子----------------------------------------------------------------------------
	switch (nToutIdx)
	{
	case TOUT_AREA_STAT_MTH:		CTX.aTOUT[nToutIdx].Print("Threshold Stat Lower\n");		break;
	case TOUT_AREA_STAT_MTH_HI:		CTX.aTOUT[nToutIdx].Print("Threshold Stat Higher\n");		break;
	}
	CTX.aTOUT[nToutIdx].Print("HSSAMEDAS_AREA_STAT\tAREAS=%d\tBITS=%d\n", CFG.area.nAreas, nBits);
	// ヘッダ行2: 閾値（閾値→エリア順、1閾値=(1+nAreas)×5列）-------------------------------------
	CTX.aTOUT[nToutIdx].Print("閾値\t\t");
	for (int c = 0; c < nBits; c++)
	{
		CTX.aTOUT[nToutIdx].Print("\t%d℃", CFG.threshold.nvThresholds[c]);
		const int nPad = (1 + CFG.area.nAreas) * 5 - 1;
		for (int k = 0; k < nPad; k++)
		{
			CTX.aTOUT[nToutIdx].Print("\t");
		}
	}
	CTX.aTOUT[nToutIdx].Print("\n");
	// ヘッダ行3: エリア名--------------------------------------------------------------------------
	CTX.aTOUT[nToutIdx].Print("エリア\t\t");
	for (int c = 0; c < nBits; c++)
	{
		CTX.aTOUT[nToutIdx].Print("\t全域\t\t\t\t");
		for (int ai = 0; ai < CFG.area.nAreas; ai++)
		{
			CTX.aTOUT[nToutIdx].Print("\t%s\t\t\t\t", CFG.area.areaDefs[ai].szName);
		}
	}
	CTX.aTOUT[nToutIdx].Print("\n");
	// ヘッダ行4: 項目種類
	CTX.aTOUT[nToutIdx].Print("年\t月\tSteps");
	for (int c = 0; c < nBits; c++)
	{
		for (int ai = -1; ai < CFG.area.nAreas; ai++)
		{
			CTX.aTOUT[nToutIdx].Print("\t発生時間数\t平均メッシュ数\t最大メッシュ数\t消滅回数\t出現回数");
		}
	}
	CTX.aTOUT[nToutIdx].Print("\n");
	CTX.aTOUT[nToutIdx].Flush();
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitOutputThrStatMonthLo
// [機能]  	月次統計を出力するファイルのヘッダ設定
// [引数]	CFG  : 解析基本設定（ConfigCore）
//			RCFG : 運転制御用設定（ConfigRun）
// [戻値]	なし
// [備考]	なし
// [作成]	2026/04/23	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void InitOutputThrStatMonthLo(const ConfigCore& CFG, const ConfigRun& RCFG)
{
	OutputContext& CTX = g_OUT;
	// 実行チェック=================================================================================
	if (!CFG.thrOut.nThrLoOut)												{ return; }
	if (strcmp(CFG.meta.szType, "main") == 0 && CFG.anal.nAnalAreaStat < 1)	{ return; }

	// ファイル名生成===============================================================================
	CHsString	strFilename	= GetCommonOutputFileName(CFG, RCFG, "threshold_lo_stat_monthly.txt");
	CTX.aTOUT[TOUT_AREA_STAT_MTH].Open(strFilename);
	InitOutputThrStatMonthCore(CTX, TOUT_AREA_STAT_MTH, CFG);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitOutputThrStatMonthHi
// [機能]  	月次統計を出力するファイルのヘッダ設定
// [引数]	CFG  : 解析基本設定（ConfigCore）
//			RCFG : 運転制御用設定（ConfigRun）
// [戻値]	なし
// [備考]	なし
// [作成]	2026/04/23	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void InitOutputThrStatMonthHi(const ConfigCore& CFG, const ConfigRun& RCFG)
{
	OutputContext& CTX		= g_OUT;
	// 実行チェック=================================================================================
	if (!CFG.thrOut.nThrHiOut)												{ return; }
	if (strcmp(CFG.meta.szType, "main") == 0 && CFG.anal.nAnalAreaStat < 1)	{ return; }

	// ファイル名生成===============================================================================
	CHsString	strFilename	= GetCommonOutputFileName(CFG, RCFG, "threshold_hi_stat_monthly.txt");
	CTX.aTOUT[TOUT_AREA_STAT_MTH_HI].Open(strFilename);
	InitOutputThrStatMonthCore(CTX, TOUT_AREA_STAT_MTH_HI, CFG);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	OutputThrStatMonth
// [機能]  	月次統計をTSVファイルに1行追記してバッファをリセット
// [引数]  	AN		: DataAnal（vAreaStat参照）
//			dt		: 対象年月（前月のDT）
// [備考]	[出力レイヤ設計思想 5-B-5/8-10対応、VER.0.4.6.171]
//			monthly レベルは TXT のみ。同期点②: tools/cnv_thrstat_nc2tsv.py --mode monthly。
//			閾値×エリアの集計式（vAreaStat の月次合算ロジック）を Python 側と一致させること。
//			カラム名・順序・書式変更不可。
// [作成]	2026/03/23	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void OutputThrStatMonth(DataAnal& AN, const ConfigCore& CFG, const DateTime& dt)
{
	OutputContext& CTX		= g_OUT;
	// 実行チェック=================================================================================
	// nAreas==0 でも全域（AREA_DEF_MAX）は集計されるため、ステップ有無は全域スロットで判定する（P2-4）
	if (AN.area.vAreaStat[AREA_DEF_MAX].nSteps < 1)		{	return;		}

	const int		nBits	= CFG.threshold.nCntThresholds;
	const uint32_t	nSteps	= AN.area.vAreaStat[AREA_DEF_MAX].nSteps;

	// lo側出力（T<閾値）===========================================================================
	if (CFG.thrOut.nThrLoOut)
	{
		CTX.aTOUT[TOUT_AREA_STAT_MTH].Print("%d\t%d\t%u", dt.year, dt.month, nSteps);
		for (int c = 0; c < nBits; c++)
		{
			for (int ai = -1; ai < CFG.area.nAreas; ai++)
			{
				const int				idx			= (ai < 0) ? AREA_DEF_MAX : ai;
				const AreaMonthStat&	st			= AN.area.vAreaStat[idx];
				const uint32_t			area_avg_px	= (nSteps > 0) ? (uint32_t)(st.area_sum[c] / nSteps) : 0;
				CTX.aTOUT[TOUT_AREA_STAT_MTH].Print("\t%u\t%u\t%u\t%u\t%u",
						st.exist_h[c], area_avg_px, st.area_max[c],
						st.vanish[c], st.appear[c]);
			}
		}
		CTX.aTOUT[TOUT_AREA_STAT_MTH].Print("\n");
	}

	// hi側出力（T≥閾値）===========================================================================
	if (CFG.thrOut.nThrHiOut)
	{
		CTX.aTOUT[TOUT_AREA_STAT_MTH_HI].Print("%d\t%d\t%u", dt.year, dt.month, nSteps);
		for (int c = 0; c < nBits; c++)
		{
			for (int ai = -1; ai < CFG.area.nAreas; ai++)
			{
				const int				idx				= (ai < 0) ? AREA_DEF_MAX : ai;
				const AreaMonthStat&	st				= AN.area.vAreaStat[idx];
				const uint32_t			area_avg_px_hi	= (nSteps > 0) ? (uint32_t)(st.area_sum_hi[c] / nSteps) : 0;
				CTX.aTOUT[TOUT_AREA_STAT_MTH_HI].Print("\t%u\t%u\t%u\t%u\t%u",
						st.exist_h_hi[c], area_avg_px_hi, st.area_max_hi[c],
						st.vanish_hi[c], st.appear_hi[c]);
			}
		}
		CTX.aTOUT[TOUT_AREA_STAT_MTH_HI].Print("\n");
	}

	// バッファリセット=============================================================================
	memset(AN.area.vAreaStat, 0, sizeof(AreaMonthStat) * OBTAIN_AREA);
	PRINTF("OutputThrStatMonth: %04d/%02d\n", dt.year, dt.month);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

// [関数]	InitOutputProbText
// [機能]	確率マップ出力ファイル（TSV×4）をオープンしてヘッダを書き込む
//			DataAnal版（ProbMapBuf版のProbInitResultFilesHeaderに相当）
// [引数]	CFG  : 解析基本設定（ConfigCore）
//			RCFG : 運転制御用設定（ConfigRun）
// [戻値]	なし
// [作成]	2026/04/01
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void InitOutputProbText(const ConfigCore& CFG, const ConfigRun& RCFG)
{
	OutputContext& CTX		= g_OUT;
	// 実行チェック=================================================================================
	if (CFG.anal.nAnalProb<1)		{	return;		}

	// ファイル名生成===============================================================================
	CHsString	str1, str2, str3, str4, str5, str6;
	str1	= GetCommonOutputFileName(CFG, RCFG, "prob_exectime_day.txt");
	str2	= GetCommonOutputFileName(CFG, RCFG, "prob_exectime_month.txt");
	// 以下／以上個別設定時-------------------------------------------------------------------------
	if (CFG.anal.nAnalProb < 3)
	{
		str3	= GetCommonOutputFileName(CFG, RCFG, "prob_monthly.txt");
		str4	= GetCommonOutputFileName(CFG, RCFG, "prob_histgram.txt");
	}
	// 以下／以上同時設定時-------------------------------------------------------------------------
	else
	{
		str3	= GetCommonOutputFileName(CFG, RCFG, "prob_lo_monthly.txt");
		str4	= GetCommonOutputFileName(CFG, RCFG, "prob_lo_histgram.txt");
		str5	= GetCommonOutputFileName(CFG, RCFG, "prob_hi_monthly.txt");
		str6	= GetCommonOutputFileName(CFG, RCFG, "prob_hi_histgram.txt");
	}

	// 接続処理=====================================================================================
	// 総合解析では使用しない（未使用時にPrint()しても何もしない）
	if (strcmp(CFG.meta.szType, "main") != 0)
	{
		CTX.aTOUT[TOUT_PROV_DAY].Open(str1);
		CTX.aTOUT[TOUT_PROV_MTH].Open(str2);
	}
	// 常に作成
	CTX.aTOUT[TOUT_PROV_ANL].Open(str3);
	CTX.aTOUT[TOUT_PROV_HST].Open(str4);
	// 閾値以上／以下同時解析時に作成
	if (CFG.anal.nAnalProb == 3)
	{
		CTX.aTOUT[TOUT_PROV_ANL_H].Open(str5);
		CTX.aTOUT[TOUT_PROV_HST_H].Open(str6);
	}

	// 日別実行時間ヘッダ===========================================================================
	CTX.aTOUT[TOUT_PROV_DAY].Print("Dayly Execution Time sec/day\n");
	CTX.aTOUT[TOUT_PROV_DAY].Print("Date\tLoad\tCalc\tTotal\n");

	// 月別実行時間ヘッダ===========================================================================
	CTX.aTOUT[TOUT_PROV_MTH].Print("Monthly Execution Time sec/month\n");
	CTX.aTOUT[TOUT_PROV_MTH].Print("Date\tCalc\n");
	CTX.aTOUT[TOUT_PROV_MTH].Flush();

	// Lo/Hi用ループ================================================================================
	int dirCount = (CFG.anal.nAnalProb == 3) ? 2 : 1;
	for (int di = 0; di < dirCount; di++)
	{
		int		nWrIdx1		= TOUT_PROV_ANL;
		int		nWrIdx2		= TOUT_PROV_HST;
		if (di > 0)
		{
			nWrIdx1		= TOUT_PROV_ANL_H;
			nWrIdx2		= TOUT_PROV_HST_H;
		}
		// 月別統計解析ヘッダ（3行）================================================================
		// 通常分-----------------------------------------------------------------------------------
		CTX.aTOUT[nWrIdx1].Print("Monthly Analized Result\n");
		// 行2:  閾値（閾値→エリア順、1閾値=(1+nAreas)×4列）-------------------------
		CTX.aTOUT[nWrIdx1].Print("閾値");
		for (int i = 0; i < CFG.threshold.nCntThresholds; i++)
		{
			CTX.aTOUT[nWrIdx1].Print("\t%d℃", CFG.threshold.nvThresholds[i]);
			const int nPad = (1 + CFG.area.nAreas) * 4 - 1;
			for (int k = 0; k < nPad; k++)
			{
				CTX.aTOUT[nWrIdx1].Print("\t");
			}
		}
		CTX.aTOUT[nWrIdx1].Print("\n");
		// 行3: エリア名（先頭1列空、各エリア×4項目の先頭1列のみ）---------------------------
		CTX.aTOUT[nWrIdx1].Print("エリア");
		for (int i = 0; i < CFG.threshold.nCntThresholds; i++)
		{
			CTX.aTOUT[nWrIdx1].Print("\t全域\t\t\t");
			for (int a = 0; a < CFG.area.nAreas; a++)
			{
				CTX.aTOUT[nWrIdx1].Print("\t%s\t\t\t", CFG.area.areaDefs[a].szName);
			}
		}
		CTX.aTOUT[nWrIdx1].Print("\n");
		// 行4: 項目（発生/比率/最大/平均）------------------------------------------------------
		CTX.aTOUT[nWrIdx1].Print("年月");
		for (int i = 0; i < CFG.threshold.nCntThresholds; i++)
		{
			for (int a = -1; a < CFG.area.nAreas; a++)
			{
				CTX.aTOUT[nWrIdx1].Print("\t発生\t比率%%\t最大\t平均");
			}
		}
		CTX.aTOUT[nWrIdx1].Print("\n");
		CTX.aTOUT[nWrIdx1].Flush();

		// ヒストグラムヘッダ=======================================================================
		CTX.aTOUT[nWrIdx2].Print("Monthly Histogram (bin=0.05)\n");
		CTX.aTOUT[nWrIdx2].Print("エリア\t");
		for (int a = -1; a < CFG.area.nAreas; a++)
		{
			CTX.aTOUT[nWrIdx2].Print(a < 0 ? "\t全領域" : "\t%s", a < 0 ? "" : CFG.area.areaDefs[a].szName);
			for (int ci = 0; ci < CFG.threshold.nCntThresholds - 1; ci++)
			{
				CTX.aTOUT[nWrIdx2].Print("\t");
			}
		}
		CTX.aTOUT[nWrIdx2].Print("\n年月\tBIN(%%)");
		for (int a = -1; a < CFG.area.nAreas; a++)
		{
			for (int ci = 0; ci < CFG.threshold.nCntThresholds; ci++)
			{
				CTX.aTOUT[nWrIdx2].Print("\t%d℃", CFG.threshold.nvThresholds[ci]);
			}
		}
		CTX.aTOUT[nWrIdx2].Print("\n");
		CTX.aTOUT[nWrIdx2].Flush();
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	GetProbCount
// [機能]	1画素・1閾値の回数を返す
// [引数]	PROB		: 確率マップ
//			idx			: 画素インデックス
//			nThr		: 有効閾値数
//			c			: 閾値番号
//			bAll		: true=全期間（pCountsA） / false=月次（pCountsM）
//			bFromValid	: true=画素別の有効回数から引いた値（閾値以上の回数） / false=カウントそのもの
// [戻値]	回数
// [備考]	bFromValid=true は pValidM（全期間は pValidA）の確保時だけ指定できる
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static inline uint32_t GetProbCount(const ProbMap& PROB, size_t idx, int nThr, int c, bool bAll, bool bFromValid)
{
	const size_t	k		= idx * nThr + c;
	const uint32_t	nCnt	= bAll ? PROB.pCountsA[k] : PROB.pCountsM[k];
	if (!bFromValid)
	{
		return nCnt;
	}
	return (bAll ? PROB.pValidA[idx] : (uint32_t)PROB.pValidM[idx]) - nCnt;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CalcProbMonthStat
// [機能]	月次確率マップ計算
// [引数]	DEM		: DEMデータ
//			AN		: DataAnal（fmAvg/fmMax/nmOvrCnt/ntHist等参照）
//			mode	: 集計スコープ（ProbStatScope: PROB_SCOPE_MONTHLY=月次 / PROB_SCOPE_ANNUAL=全期間）
//			dir		: 閾値方向（ProbDir: PROB_DIR_LO=閾値以下 / PROB_DIR_HI=閾値以上）
// [戻値]	なし
// [作成]	2026/04/01
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void CalcProbMonthStat(const DataDEM& DEM, DataAnal& AN, const ConfigCore& CFG, int mode, int dir)
{
	// dir引数による値の求め方の選択と実行チェック==================================================
	// pCountsM/A 系は設定により未確保nullptrが正常。未確保なら対象出力なしとして戻る。
	const bool	bFromValid	= (dir == PROB_DIR_HI && AN.prob.pValidM);
	if (!AN.prob.pCountsM)					{	return;		}
	if (mode > 0 && !AN.prob.pCountsA)		{	return;		}

	// 処理実体=====================================================================================
	CHsCrono crST;
	crST.Reset();
	PRINTF("CalcProbMonthStat(%d,%d)", mode, dir);

	const int		nW		= DEM.nWidth;
	const int		nH		= DEM.nHeight;
	const int		nAW		= DEM.nAlignedWidth;
	const size_t	nPix	= DEM.total_allocated_pix;
	const int		nThr	= CFG.threshold.nCntThresholds;
	const int		nA		= CFG.area.nAreas;

	// 統計バッファリセット=========================================================================
	memset(AN.prob.fmAvg, 0, sizeof(AN.prob.fmAvg));
	memset(AN.prob.fmMax, 0, sizeof(AN.prob.fmMax));
	memset(AN.prob.fmSum, 0, sizeof(AN.prob.fmSum));
	memset(AN.prob.nmSumCnt, 0, sizeof(AN.prob.nmSumCnt));
	memset(AN.prob.nmOvrCnt, 0, sizeof(AN.prob.nmOvrCnt));
	memset(AN.prob.nmHistCnt, 0, sizeof(AN.prob.nmHistCnt));
	memset(AN.prob.ntHist, 0, sizeof(AN.prob.ntHist));

	// 全ピクセルを1パスで処理（閾値毎）============================================================
	for (int c = 0; c < nThr; c++)
	{
		for (int y = 0; y < nH; y++)
		{
			for (int x = 0; x < nW; x++)
			{
				size_t idx = (size_t)y * nAW + x;
				if (!DEM.pSeaMask[idx])
				{
					continue;
				}

				// mode切り替え：月次 or 全期間-----------------------------------------------------
				float val;
				if (mode == 0)
				{
					if (AN.prob.nValidM == 0)
					{
						continue;
					}
					val = (float)GetProbCount(AN.prob, idx, nThr, c, false, bFromValid) / (float)AN.prob.nValidM;
				}
				else
				{
					if (AN.prob.nValidA == 0)
					{
						continue;
					}
					val = (float)GetProbCount(AN.prob, idx, nThr, c, true, bFromValid) / (float)AN.prob.nValidA;
				}

				uint32_t areaBits = AN.area.pAreaMask ? AN.area.pAreaMask[idx] : 0;

				// 全域統計（index=0）--------------------------------------------------------------
				if (val > AN.prob.fmMax[0][c])
				{
					AN.prob.fmMax[0][c] = val;
				}
				AN.prob.fmSum[0][c] += val;
				AN.prob.nmSumCnt[0][c]++;
				if (val > 0.0f)
				{
					AN.prob.nmOvrCnt[0][c]++;
				}
				int b = (val == 0.0f) ? 0 : (int)ceilf(val / HIST_STEP);
				if (b < 0)
				{
					b = 0;
				}
				if (b > HIST_BINS - 1)
				{
					b = HIST_BINS - 1;
				}
				AN.prob.ntHist[0][c][b]++;
				AN.prob.nmHistCnt[0][c]++;

				// エリア別統計（index=a+1）--------------------------------------------------------
				uint32_t ab = areaBits;
				while (ab)
				{
					int ai = __builtin_ctz(ab);
					int idx2 = ai + 1;
					if (val > AN.prob.fmMax[idx2][c])
					{
						AN.prob.fmMax[idx2][c] = val;
					}
					AN.prob.fmSum[idx2][c] += val;
					AN.prob.nmSumCnt[idx2][c]++;
					if (val > 0.0f)
					{
						AN.prob.nmOvrCnt[idx2][c]++;
					}
					AN.prob.ntHist[idx2][c][b]++;
					AN.prob.nmHistCnt[idx2][c]++;
					ab &= ab - 1;
				}
			}
		}
	}
	// 平均値計算===================================================================================
	for (int a = 0; a < nA + 1; a++)
	{
		for (int c = 0; c < nThr; c++)
		{
			AN.prob.fmAvg[a][c] = AN.prob.nmSumCnt[a][c] > 0
								 ? (float)(AN.prob.fmSum[a][c] / AN.prob.nmSumCnt[a][c])
								 : 0.0f;
		}
	}

	// 事後処理===================================================================================
	PRINTF(" : %.3f msec.\n", crST.msec());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	OutputProbText
// [機能]	月次統計値をTSVファイルに出力する（CalcProbMonthStat実行後に呼ぶ）
//			DataAnal版（ProbMapBuf版のProbOutputResultのTSV部分に相当）
//			GeoTIFF/PNG出力はOutputProbImage()で別途実施
// [引数]	AN	: DataAnal（fmAvg/fmMax/nmOvrCnt/ntHist等参照）
//			CFG : ConfigCore
//			dt	: 年月（出力キー）
//			dir  : 0=閾値以下(lo)、1=閾値以上(hi)
// [戻値]	なし
// [備考]	月次出力;dt.month > 0、全期間出力:dt.month = 0
// [作成]	2026/04/01
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void OutputProbText(const DataDEM& DEM, DataAnal& AN, const ConfigCore& CFG,
							const DateTime& dt, int dir
)
{
	OutputContext& CTX		= g_OUT;
	// 実行チェック=================================================================================
	if (!AN.prob.pCountsM)		{	return;		}

	// 処理実体=====================================================================================
	CHsCrono crST;
	crST.Reset();
	PRINTF("OutputProbText(%04d/%02d)", dt.year, dt.month);

	const int nThr = CFG.threshold.nCntThresholds;
	const int nA = CFG.area.nAreas;

	// 出力方向: DIR=3の場合はlo/hi両方、それ以外は1回のみ==========================================
	// 年月 + 陸地px数 + 閾値別統計=================================================================
	int		nWrIDX1		= TOUT_PROV_ANL;
	if (CFG.anal.nAnalProb == 3 && dir > 0)
	{
		nWrIDX1		= TOUT_PROV_ANL_H;
	}
	// dt.month==0は全期間出力
	if (dt.month > 0)
	{
		CTX.aTOUT[nWrIDX1].Print("%04d/%02d", dt.year, dt.month);
	}
	else
	{
		CTX.aTOUT[nWrIDX1].Print("全期間");
	}
	for (int c = 0; c < nThr; c++)
	{
		for (int a = -1; a < nA; a++)
		{
			int idx = (a < 0) ? 0 : a + 1;
			uint32_t lc = (a < 0) ? AN.prob.nvLandCount[0] : AN.prob.nvLandCount[a + 1];
			double rt = (lc > 0) ? (double)AN.prob.nmOvrCnt[idx][c] / (double)lc * 100.0 : 0.0;
			CTX.aTOUT[nWrIDX1].Print("\t%u\t%.2f\t%.2f\t%.2f",
										AN.prob.nmOvrCnt[idx][c], rt,
										AN.prob.fmMax[idx][c] * 100.0f,
										AN.prob.fmAvg[idx][c] * 100.0f);
		}
	}
	CTX.aTOUT[nWrIDX1].Print("\n");
	CTX.aTOUT[nWrIDX1].Flush();

	// ヒストグラム=================================================================================
	int		nWrIDX2		= TOUT_PROV_HST;
	if (CFG.anal.nAnalProb == 3 && dir > 0)
	{
		nWrIDX2		= TOUT_PROV_HST_H;
	}
	for (int i = 0; i < HIST_BINS; i++)
	{
		if (dt.month > 0)
		{
			CTX.aTOUT[nWrIDX2].Print("%04d/%02d\t%.0f", dt.year, dt.month, (i * HIST_STEP) * 100);
		}
		else
		{
			CTX.aTOUT[nWrIDX2].Print("全期間\t%.0f", (i * HIST_STEP) * 100);
		}
		for (int a = -1; a < nA; a++)
		{
			int idx = (a < 0) ? 0 : a + 1;
			for (int c = 0; c < nThr; c++)
			{
				double val = AN.prob.nmHistCnt[idx][c] > 0
								? (double)AN.prob.ntHist[idx][c][i] / (double)AN.prob.nmHistCnt[idx][c] * 100.0
								: 0.0;
				CTX.aTOUT[nWrIDX2].Print("\t%.3f", val);
			}
		}
		CTX.aTOUT[nWrIDX2].Print("\n");
	}
	CTX.aTOUT[nWrIDX2].Flush();
	// 事後処理=====================================================================================
	PRINTF(" : %.3f msec.\n", crST.msec());
	g_TML.SetData(PROC_TM_OutputProbText, crST.msec());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	OutputProbImage
// [機能]	確率マップをGeoTIFF/PNG出力する
//			CalcProbMonthStat()実行後にpProbを確率値で埋めてから出力
// [引数]	DEM  : DEMデータ
//			AN	 : DataAnal
//			CFG  : ConfigCore
//			dt	 : 年月（dt.month==0 は全期間=pCountsA/nValidA、それ以外は月次=pCountsM/nValidM）
// [戻値]	なし
// [備考]	GeoTIFF: 閾値毎に1ファイル
//			PNG   : 月次（dt.month>0）のみ出力
// 			月次出力;dt.month > 0、全期間出力:dt.month = 0
// [作成]	2026/04/01
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void OutputProbImage(const DataDEM& DEM, DataAnal& AN, const ConfigCore& CFG,
					 const DateTime& dt
)
{
	OutputContext& CTX		= g_OUT;
	// 実行チェック=================================================================================
	if (dt.month == 0 && !AN.prob.pCountsA)		{	return;		}
	if (!AN.prob.pCountsM)						{	return;		}

	CHsCrono crALL;
	CHsCrono crST;
	CHsCrono crST1;
	crALL.Reset();
	double			dTmCalc	= 0;
	double			dTmTiff	= 0;
	double			dTmPng	= 0;
	const int		nW		= DEM.nWidth;
	const int		nH		= DEM.nHeight;
	const int		nWA		= DEM.nAlignedWidth;
	const size_t	nPix	= DEM.total_allocated_pix;
	const int		nThr	= CFG.threshold.nCntThresholds;

	// 確率計算用ローカルバッファ（GeoTIFF/PNG出力用）===============================================
	float*			pProb	= (float *)_mm_malloc(nPix * sizeof(float), 64);
	if (!pProb)
	{
		PRINTF("OutputProbImage: pProb alloc failed\n");
		return;
	}
	// PNG用パラメータ===============================================================================
	ConvMatrixParam CM;
	memset(&CM, 0, sizeof(CM));
	CM.nWidth			= nW;
	CM.nHeight			= nH;
	CM.nAlignedWidth	= nWA;
	CM.nSrcType			= CM_SRC_FLOAT;					// float ソース（VER.0.4.6.170、1-5対応）
	CM.fSrcData			= pProb;
	CM.fScale			= 250.0f;
	CM.fMin				= 0.0f;
	CM.fMax				= 1.0f;
	CM.fInv				= -9999.0f;
	CM.nInvVal			= 255;
	CM.nUseSIMD			= CFG.png.nCfgPNG_UseSIMD;				// PNG SIMD切替（VER.0.4.6.174、2-5対応）

	// 出力方向: DIR=3の場合はlo/hi両方、それ以外は1回のみ==========================================
	int dirCount = (CFG.anal.nAnalProb == 3) ? 2 : 1;

	for (int di = 0; di < dirCount; di++)
	{
		// lo(di=0)はカウントそのもの、hi(di=1)は画素別の有効回数から引いて求める
		const bool	bFromValid	= (di == 1 && AN.prob.pValidM);
		// DIR=1のみの場合はloバッファが閾値以上カウントを保持
		const char *szDir = (CFG.anal.nAnalProb == 1) ? "lo" : (CFG.anal.nAnalProb == 2) ? "hi"
																			   : (di == 0 ? "lo" : "hi");

		for (int c = 0; c < nThr; c++)
		{
			int thr = (int)CFG.threshold.nvThresholds[c];
			// pProbに確率値を展開==================================================================
			crST.Reset();
			const float vldM_inv = (AN.prob.nValidM > 0) ? 1.0f / (float)AN.prob.nValidM : 0.0f;
			const float vldA_inv = (AN.prob.nValidA > 0) ? 1.0f / (float)AN.prob.nValidA : 0.0f;
			#pragma omp parallel for schedule(static)
			for (int y = 0; y < nH; y++)
			{
				for (int x = 0; x < nW; x++)
				{
					size_t idx = (size_t)y * nWA + x;
					if (!DEM.pSeaMask[idx])
					{
						pProb[idx] = -9999.0f;
						continue;
					}
					// 全期間
					if (dt.month == 0)
					{
						pProb[idx] = (vldA_inv > 0.0f)
											? (float)GetProbCount(AN.prob, idx, nThr, c, true, bFromValid) * vldA_inv
											: -9999.0f;
					}
					// 月別
					else
					{
						pProb[idx] = (vldM_inv > 0.0f)
											? (float)GetProbCount(AN.prob, idx, nThr, c, false, bFromValid) * vldM_inv
											: -9999.0f;
					}
				}
			}
			dTmCalc	+= crST.msec();

			// GeoTIFF出力==========================================================================
			if (CFG.geotiff.nOutGeoTIFF_Prob > 0)
			{
				crST.Reset();
				CHsString strPath, strTif;
				// 全期間
				// サブディレクトリを ProbGeoTIFF[/Lo|/Hi][/+XXC] で組み立てる
				CHsString strSub;
				const char* szLoHi = (CFG.anal.nAnalProb == 3) ? ((di < 1) ? HS_SEP "Lo" : HS_SEP "Hi") : "";
				if (dt.month == 0)
				{
					strSub.Format("ProbGeoTIFF%s", szLoHi);
				}
				else
				{
					strSub.Format("ProbGeoTIFF%s" HS_SEP "%+03dC", szLoHi, thr);
				}
				strPath = MakeSubDir(CFG, strSub.GetBuffer());
				if (dt.month == 0)
				{
					strTif.Format("%s" HS_SEP "%s_prob_ALL_%+03dC_%s.tif",
								strPath.GetBuffer(), CFG.path.szFileKey, thr, szDir);
				}
				else
				{
					strTif.Format("%s" HS_SEP "%s_prob_%04d%02d_%+03dC_%s.tif",
								  strPath.GetBuffer(), CFG.path.szFileKey, dt.year, dt.month, thr, szDir);
				}
				if (WriteTIFF_Float(strTif, DEM, pProb) < 0)
				{
					PRINTF("OutputProbImage: GeoTIFF failed %s\n", strTif.GetBuffer());
				}
				else if (CFG.log.nOutLog_Time > 0)
				{
					PRINTF("OutputProbGeoTIF(%s) : %.3f msec.\n", strTif.GetBuffer(), crST.msec());
				}
				dTmTiff	+= crST.msec();
			}

			// PNG出力（月次のみ）==================================================================
			if (CFG.png.nOutPNG_Prob > 0)
			{
				crST.Reset();
				// ファイル名-----------------------------------------------------------------------
				CHsString	strPath, strPng, strSubP;
				const char* szLoHiP = (CFG.anal.nAnalProb == 3) ? ((di < 1) ? HS_SEP "Lo" : HS_SEP "Hi") : "";
				strSubP.Format("ProbPNG%s" HS_SEP "%+03dC", szLoHiP, thr);
				strPath = MakeSubDir(CFG, strSubP.GetBuffer());
				if (dt.month == 0)
				{
					strPng.Format("%s" HS_SEP "%s_prob_ALL_%+03dC_%s.png",
								strPath.GetBuffer(), CFG.path.szFileKey, thr, szDir);
				}
				else
				{
					strPng.Format("%s" HS_SEP "%s_prob_%04d%02d_%+03dC_%s.png",
								strPath.GetBuffer(), CFG.path.szFileKey, dt.year, dt.month, thr, szDir);
				}
				// インポーズ文字列生成-------------------------------------------------------------
				CHsString	strImpText;
				// 閾値以下
				if (CFG.anal.nAnalProb == 1 || (CFG.anal.nAnalProb == 3 && di < 1))
				{
					if (dt.month > 0)
					{
						strImpText.Format("%04d/%02d(under %+d C)", dt.year, dt.month, thr);
					}
					else
					{
						strImpText.Format("All Period(under %+d C)", thr);
					}
				}
				// 閾値以上
				else
				{
					if (dt.month > 0)
					{
						strImpText.Format("%04d/%02d(over %+d C)", dt.year, dt.month, thr);
					}
					else
					{
						strImpText.Format("All Period(over %+d C)", thr);
					}
				}
				CTX.TR.strText	= strImpText.ToStdString();
				// 保存処理-------------------------------------------------------------------------
				COutputPNG	pngProb(PNG_MODE, CFG.png.nCfgPNG_Engine, &CTX.TR, &CTX.IL2);
				if (pngProb.Save8(strPng, CM, g_PseudoPAL) < 0)
				{
					PRINTF("OutputProbImage: PNG failed %s\n", strPng.GetBuffer());
				}
				else if (CFG.log.nOutLog_Time > 0)
				{
					PRINTF("OutputProbPNG(%s) : %.3f msec.\n", strPng.GetBuffer(), crST.msec());
				}
				dTmPng	+= crST.msec();
			}
		}
	}
	// 事後処理=====================================================================================
	_mm_free(pProb);
	PRINTF("OutputProbImage : %.3f msec.\n", crALL.msec());
	g_TML.SetData(PROC_TM_CalcProb, dTmCalc);
	g_TML.SetData(PROC_TM_OutputProbImageGeoTIFF, dTmTiff);
	g_TML.SetData(PROC_TM_OutputProbImagePNG, dTmPng);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitOutputBoundCentroid
// [機能]	旧bound_centroid.txt出力の初期化（現在はNetCDF出力へ移行済み）
// [引数]	CFG  : ConfigCore（nAnalCentroid/nPOIs/poiDefs/nCntThresholds/nvThresholds参照）
//			RCFG : ConfigRun
// [戻値]	なし
// [作成]	2026/04/12	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void InitOutputBoundCentroid(const ConfigCore& CFG, const ConfigRun& RCFG)
{
	(void)CFG;
	(void)RCFG;

	// bound_centroid.txtは廃止。境界面重心はInitHourlyStatNC()でbound_centroid.ncに出力する。
	return;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	OutputBoundCentroid
// [機能]	各POIを含む気温境界面連結成分の重心を時別NetCDF出力する
//			BFS（8近傍）でPOIピクセルから到達可能な全境界ピクセルを探索し重心を計算
//			POIの近く（nPoiSearchR以内）に境界がない場合は無効値を出力
//			②は閾値ごとに並列化し、同じ連結成分に着いたPOIは計算済みの結果を使う
// [引数]	DEM  : DEMデータ
//			CFG  : ConfigCore（nAnalCentroid/nPoiSearchR/nCntThresholds参照）
//			AN   : DataAnal（mBoundPacked/idx_order/pPoiVisit参照）
//			dt   : 現在日時
// [戻値]	なし
// [備考]	bound_centroid.txtは廃止。出力先はbound_centroid.nc。
// [作成]	2026/04/12	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void OutputBoundCentroid(const DataDEM& DEM, DataAnal& AN, const ConfigCore& CFG, const DateTime& dt)
{
	OutputContext& CTX			= g_OUT;
	// 実行チェック=================================================================================
	if (CFG.anal.nAnalCentroid <= 0)		{	return;		}
	if (!AN.ring.mBoundPacked[0])			{	return;		}

	// 実装本体=====================================================================================
	CHsCrono		crST;
	crST.Reset();

	const int		nW			= DEM.nWidth;
	const int		nH			= DEM.nHeight;
	const int		nWA			= DEM.nAlignedWidth;
	const int		nThr		= CFG.threshold.nCntThresholds;
	const int		nSearchR	= CFG.poi.nPoiSearchR;
	const int		nTargets	= 1 + AN.area.nPOIs;
	uint16_t*		pPacked		= AN.ring.mBoundPacked[GetCurrentTempSlot(AN)];
	uint16_t*		pVisit		= AN.area.pPoiVisit;

	// 8近傍オフセット（dx, dy）
	static const int dx8[8] = { -1, 0, 1, -1, 1, -1, 0, 1 };
	static const int dy8[8] = { -1, -1, -1, 0, 0, 1, 1, 1 };

	// ① 全域重心をOpenMP並列で一括計算（全閾値同時）=============================================
	int64_t  gSumX[16] = {};
	int64_t  gSumY[16] = {};
	uint32_t gCnt [16] = {};
	int      gMinX[16];
	int      gMaxX[16];
	int      gMinY[16];
	int      gMaxY[16];
	for (int c = 0; c < 16; c++)
	{
		gMinX[c] = INT_MAX;	gMaxX[c] = -1;
		gMinY[c] = INT_MAX;	gMaxY[c] = -1;
	}
	#pragma omp parallel
	{
		int64_t  tlSumX[16] = {};
		int64_t  tlSumY[16] = {};
		uint32_t tlCnt [16] = {};
		int      tlMinX[16];
		int      tlMaxX[16];
		int      tlMinY[16];
		int      tlMaxY[16];
		for (int c = 0; c < 16; c++)
		{
			tlMinX[c] = INT_MAX;	tlMaxX[c] = -1;
			tlMinY[c] = INT_MAX;	tlMaxY[c] = -1;
		}
		#pragma omp for schedule(static)
		for (int y = 0; y < nH; y++)
		{
			const size_t rowBase = (size_t)y * nWA;
			for (int x = 0; x < nW; x++)
			{
				uint16_t b = pPacked[rowBase + x];
				if (!b) { continue; }
				while (b)
				{
					const int c = __builtin_ctz(b);
					tlSumX[c] += x;
					tlSumY[c] += y;
					tlCnt [c]++;
					if (x < tlMinX[c])	{	tlMinX[c] = x;	}
					if (x > tlMaxX[c])	{	tlMaxX[c] = x;	}
					if (y < tlMinY[c])	{	tlMinY[c] = y;	}
					if (y > tlMaxY[c])	{	tlMaxY[c] = y;	}
					b &= b - 1;
				}
			}
		}
		#pragma omp critical
		{
			for (int c = 0; c < 16; c++)
			{
				gSumX[c] += tlSumX[c];
				gSumY[c] += tlSumY[c];
				gCnt [c] += tlCnt [c];
				if (tlMinX[c] < gMinX[c])	{	gMinX[c] = tlMinX[c];	}
				if (tlMaxX[c] > gMaxX[c])	{	gMaxX[c] = tlMaxX[c];	}
				if (tlMinY[c] < gMinY[c])	{	gMinY[c] = tlMinY[c];	}
				if (tlMaxY[c] > gMaxY[c])	{	gMaxY[c] = tlMaxY[c];	}
			}
		}
	}

	float		ncLat[16 * (1 + POI_MAX)];
	float		ncLon[16 * (1 + POI_MAX)];
	float		ncX  [16 * (1 + POI_MAX)];
	float		ncY  [16 * (1 + POI_MAX)];
	uint32_t	ncCnt[16 * (1 + POI_MAX)] = {};
	uint16_t	ncMinX[16 * (1 + POI_MAX)];
	uint16_t	ncMaxX[16 * (1 + POI_MAX)];
	uint16_t	ncMinY[16 * (1 + POI_MAX)];
	uint16_t	ncMaxY[16 * (1 + POI_MAX)];
	uint16_t	ncW[16 * (1 + POI_MAX)];
	uint16_t	ncH[16 * (1 + POI_MAX)];
	uint8_t		ncValid[16 * (1 + POI_MAX)] = {};
	for (int i = 0; i < 16 * (1 + POI_MAX); i++)
	{
		ncLat[i] = ncLon[i] = ncX[i] = ncY[i] = -9999.0f;
		ncMinX[i] = ncMaxX[i] = ncMinY[i] = ncMaxY[i] = 65535;
		ncW[i] = ncH[i] = 65535;
	}

	auto SetCentroidNC = [&](int c, int t, int64_t sumX, int64_t sumY, uint32_t cnt, int minX, int maxX, int minY, int maxY)
	{
		if (c < 0 || c >= nThr || t < 0 || t >= nTargets || cnt == 0)	{	return;		}
		const int		idx	= c * nTargets + t;
		const double	xC	= sumX / (double)cnt;
		const double	yC	= sumY / (double)cnt;
		ncX[idx]		= (float)xC;
		ncY[idx]		= (float)yC;
		ncLat[idx]		= (float)(DEM.dLatOrigin + (yC + 0.5) * DEM.dResY);
		ncLon[idx]		= (float)(DEM.dLonOrigin + (xC + 0.5) * DEM.dResX);
		ncCnt[idx]		= cnt;
		ncMinX[idx]		= (uint16_t)HsClip(minX, 0, 65534);
		ncMaxX[idx]		= (uint16_t)HsClip(maxX, 0, 65534);
		ncMinY[idx]		= (uint16_t)HsClip(minY, 0, 65534);
		ncMaxY[idx]		= (uint16_t)HsClip(maxY, 0, 65534);
		ncW[idx]		= (uint16_t)HsClip(maxX - minX + 1, 0, 65534);
		ncH[idx]		= (uint16_t)HsClip(maxY - minY + 1, 0, 65534);
		ncValid[idx]	= 1;
	};

	for (int c = 0; c < nThr; c++)
	{
		if (gCnt[c] > 0)
		{
			SetCentroidNC(c, 0, gSumX[c], gSumY[c], gCnt[c], gMinX[c], gMaxX[c], gMinY[c], gMaxY[c]);
		}
	}

	// ② POI別BFS重心計算（閾値×POI）===========================================================
	// 始点（最も近い境界ピクセル）は、POIの周囲を1回走査して全閾値分を同時に探す-------------------
	const int			nPOIs	= AN.area.nPOIs;
	std::vector<int>	vSeed((size_t)nPOIs * THR_DEF_MAX, -1);
	#pragma omp parallel for schedule(dynamic, 1)
	for (int p = 0; p < nPOIs; p++)
	{
		const LocPoint&	poi	= AN.area.poiDefs[p];
		if (poi.nPx < 0 || poi.nPy < 0)
		{
			continue;
		}
		int			nBest[THR_DEF_MAX];
		for (int c = 0; c < THR_DEF_MAX; c++)
		{
			nBest[c] = INT_MAX;
		}
		const int	xs	= std::max(0, poi.nPx - nSearchR);
		const int	xe	= std::min(nW - 1, poi.nPx + nSearchR);
		const int	ys	= std::max(0, poi.nPy - nSearchR);
		const int	ye	= std::min(nH - 1, poi.nPy + nSearchR);
		for (int y = ys; y <= ye; y++)
		{
			const uint16_t*	pRow	= pPacked + (size_t)y * nWA;
			for (int x = xs; x <= xe; x++)
			{
				uint32_t	b		= pRow[x];
				while (b)
				{
					const int	c		= __builtin_ctz(b);
					const int	nDistSq	= (x - poi.nPx) * (x - poi.nPx) + (y - poi.nPy) * (y - poi.nPy);
					if (nDistSq < nBest[c])
					{
						nBest[c]								= nDistSq;
						vSeed[(size_t)p * THR_DEF_MAX + c]	= y * nWA + x;
					}
					b &= b - 1;
				}
			}
		}
	}

	// 閾値ごとに連結成分をたどる（訪問印は閾値ごとのビットなので、並列に処理できる）---------------
	struct BoundComp
	{
		size_t	nBegin, nEnd;				// vQueue内の範囲
		int64_t	nSumX, nSumY;
		int		nMinX, nMaxX, nMinY, nMaxY;
	};
	#pragma omp parallel
	{
		std::vector<int>		vQueue;		// この閾値でたどった全ピクセル
		std::vector<BoundComp>	vComp;		// この閾値の連結成分
		#pragma omp for schedule(dynamic, 1)
		for (int c = 0; c < nThr; c++)
		{
			const uint16_t	mask	= (uint16_t)(1u << c);
			vQueue.clear();
			vComp.clear();
			for (int p = 0; p < nPOIs; p++)
			{
				const int	nSeed	= vSeed[(size_t)p * THR_DEF_MAX + c];
				if (nSeed < 0)
				{
					continue;
				}
				int	k	= -1;
				if (__atomic_load_n(&pVisit[nSeed], __ATOMIC_RELAXED) & mask)
				{
					// 計算済みの連結成分に着いた場合は、その結果を使う-----------------------------
					for (k = (int)vComp.size() - 1; k > 0; k--)
					{
						const auto	itEnd	= vQueue.begin() + vComp[k].nEnd;
						if (std::find(vQueue.begin() + vComp[k].nBegin, itEnd, nSeed) != itEnd)
						{
							break;
						}
					}
				}
				else
				{
					// BFS（8近傍）で連結成分を全列挙-----------------------------------------------
					BoundComp	C	= { vQueue.size(), 0, 0, 0, INT_MAX, -1, INT_MAX, -1 };
					vQueue.push_back(nSeed);
					__atomic_fetch_or(&pVisit[nSeed], mask, __ATOMIC_RELAXED);
					for (size_t qi = C.nBegin; qi < vQueue.size(); qi++)
					{
						const int	idx	= vQueue[qi];
						const int	cy	= idx / nWA;
						const int	cx	= idx - cy * nWA;
						C.nSumX	+= cx;
						C.nSumY	+= cy;
						C.nMinX	= std::min(C.nMinX, cx);
						C.nMaxX	= std::max(C.nMaxX, cx);
						C.nMinY	= std::min(C.nMinY, cy);
						C.nMaxY	= std::max(C.nMaxY, cy);
						for (int d = 0; d < 8; d++)
						{
							const int	nx		= cx + dx8[d];
							const int	ny		= cy + dy8[d];
							if (nx < 0 || nx >= nW || ny < 0 || ny >= nH)	{ continue; }
							const int	nIdx	= ny * nWA + nx;
							if (!(pPacked[nIdx] & mask) || (__atomic_load_n(&pVisit[nIdx], __ATOMIC_RELAXED) & mask))
							{
								continue;
							}
							__atomic_fetch_or(&pVisit[nIdx], mask, __ATOMIC_RELAXED);
							vQueue.push_back(nIdx);
						}
					}
					C.nEnd	= vQueue.size();
					k		= (int)vComp.size();
					vComp.push_back(C);
				}
				const BoundComp&	C	= vComp[k];
				SetCentroidNC(c, p + 1, C.nSumX, C.nSumY, (uint32_t)(C.nEnd - C.nBegin), C.nMinX, C.nMaxX, C.nMinY, C.nMaxY);
			}
			// 訪問済みリセット（フルmemset不要）---------------------------------------------------
			for (int idx : vQueue)
			{
				__atomic_fetch_and(&pVisit[idx], (uint16_t)~mask, __ATOMIC_RELAXED);
			}
		}
	}

	// ③ NetCDF出力================================================================================
	CTX.ncBoundCentroid.AddStep(dt.year, dt.month, dt.day, dt.hour,
			ncLat, ncLon, ncX, ncY, ncCnt,
			ncMinX, ncMaxX, ncMinY, ncMaxY, ncW, ncH, ncValid);
	// 事後処理=====================================================================================
	g_TML.SetData(PROC_TM_OutputBoundCentroid, crST.msec());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	GetStepImageCount
// [機能]	このステップで作る時別PNGの枚数を返す
// [引数]	AN			: 解析バッファ（multi参照）
//			CFG			: 共通設定（PNG出力エンジン参照）
//			bUseMask	: true=境界マスクも使う画像
// [戻値]	0:作成済み（バッチの先頭でまとめて作った）、1:この時刻だけ、2以上:バッチの全時刻分
// [備考]	複数時刻並列処理では、バッチの先頭で全時刻の気温（集計が有効なら境界マスクも）がそろっている。
//			まとめて作ると、画像の間でスレッドを分け合えるので速い。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int GetStepImageCount(const DataAnal& AN, const ConfigCore& CFG, bool bUseMask)
{
	const MultiPool&	MP	= AN.multi;
	if (CFG.png.nCfgPNG_Engine != PNG_ENGINE_PARALLEL || MP.nBatchPos < 0 || (bUseMask && !MP.IsActive()))
	{
		return 1;
	}
	return (MP.nBatchPos == 0) ? MP.nBatchN : 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [構造体]	StepImages
// [機能]	時別PNGの1ステップ分（1枚またはバッチの全時刻分）。保存が終わるまで画像ごとの設定を保持する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
struct StepImages
{
	int				nCount;							// 枚数
	ConvMatrixParam	vConv[SHTEMP_SLOTS_MAX];		// 変換条件（気温PNGだけで使用）
	CHsString		vFile[SHTEMP_SLOTS_MAX];		// 出力ファイル名
	PngSaveJob		vJob[SHTEMP_SLOTS_MAX];			// 保存内容
	std::unique_ptr<COutputPNG>	vPNG[SHTEMP_SLOTS_MAX];	// 文字・凡例の描画と行生成
};

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	PrepareStepImages
// [機能]	時別PNGのファイル名・日時の文字列・描画オブジェクトを、作る枚数だけ準備する
// [引数]	IMG			: [out] 準備する画像
//			nCount		: 枚数（GetStepImageCountの戻値）
//			CFG			: 共通設定
//			dt			: 現在日時（1枚目の日時。2枚目以降は1時間ずつ進む）
//			szDir		: 出力フォルダー名（年のフォルダーの上）
//			szPrefix	: ファイル名の識別子
//			pILa/pILb	: 凡例（NULL可）
// [戻値]	なし
// [備考]	行生成元（vJob[].SRC）は呼出側で設定する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void PrepareStepImages(StepImages& IMG, int nCount, const ConfigCore& CFG, const DateTime& dt,
							  const char* szDir, const char* szPrefix, const CHsImageLegend* pILa, const CHsImageLegend* pILb)
{
	OutputContext&	CTX		= g_OUT;
	DateTime		dtImg	= dt;
	IMG.nCount	= nCount;
	for (int n = 0; n < nCount; n++)
	{
		CHsString	strPath, strText;
		strPath = MakeYearDir(CFG, szDir, dtImg.year);
		IMG.vFile[n].Format("%s" HS_SEP "%s_%s_%04d%02d%02d_%02d.png",
			strPath.GetBuffer(), CFG.path.szFileKey, szPrefix,
			dtImg.year, dtImg.month, dtImg.day, dtImg.hour);
		// インポーズ文字列（日時）
		strText.Format("%04d/%02d/%02d %02d:00", dtImg.year, dtImg.month, dtImg.day, dtImg.hour);
		CTX.TR.strText	= strText.ToStdString();
		IMG.vPNG[n].reset(new COutputPNG(PNG_MODE, CFG.png.nCfgPNG_Engine, &CTX.TR, pILa, pILb));
		IMG.vJob[n].pPNG	= IMG.vPNG[n].get();
		IMG.vJob[n].pszPath	= IMG.vFile[n].GetBuffer();
		IMG.vJob[n].nResult	= -1;
		DateTimeAdvance(&dtImg);
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	GetStepImageSlot
// [機能]	n枚目の画像が使う、mShtTemp/mBoundPackedのスロット番号を返す
// [引数]	AN	: 解析バッファ
//			n	: 画像の番号（0=現在の時刻）
// [戻値]	スロット番号
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int GetStepImageSlot(const DataAnal& AN, int n)
{
	return (n == 0) ? GetCurrentTempSlot(AN) : AN.multi.batchSlots[n];
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	SaveStepImages
// [機能]	準備済みの時別PNGをまとめて保存し、結果をログに出す
// [引数]	IMG		: 準備済みの画像
//			CFG		: 共通設定
//			szFunc	: ログに出す関数名
//			crST	: 呼出側の計測開始時刻
// [戻値]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void SaveStepImages(StepImages& IMG, const ConfigCore& CFG, const char* szFunc, CHsCrono& crST)
{
	CHsOutputPNG::SaveMulti8(IMG.vJob, IMG.nCount);
	for (int n = 0; n < IMG.nCount; n++)
	{
		if (IMG.vJob[n].nResult < 0)
		{
			PRINTF("%s: PNG failed %s\n", szFunc, IMG.vFile[n].GetBuffer());
		}
		else if (CFG.log.nOutLog_Time > 0)
		{
			PRINTF("%s(%s) : %.3f msec./%d files\n", szFunc, IMG.vFile[n].GetBuffer(), crST.msec(), IMG.nCount);
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	OutputBoundContourPNG
// [機能]	気温境界面等高線PNGを出力する（全閾値重ね合わせ、疑似カラー）
//			mBoundPacked の全ビットを1枚のPNGに重ね合わせる
//			色割り当て: 閾値0〜nThr-1を寒暖グラデーション（青→緑→赤）
//			            非境界陸地=インデックス240（グレー）、海=インデックス255（黒）
//			複数閾値の境界が同一ピクセルに重なった場合は最低温閾値(最小c)を優先
// [引数]	DEM  : DEMデータ
//			AN   : DataAnal（mBoundPacked/idx_order/nCntThresholds/pSeaMask参照）
//			CFG  : ConfigCore（nOutPNG_Cont/szResultPath/szFileKey参照）
//			dt   : 現在日時
// [戻値]	なし
// [備考]	出力先: BoundMask\ContourPNG\%04d\KEY_bound_ctr_YYYYMMDD_HH.png
// [作成]	2026/04/05
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void OutputBoundContourPNG(const DataDEM& DEM, const DataAnal& AN,
						   const ConfigCore& CFG, const DateTime& dt)
{
	OutputContext& CTX		= g_OUT;
	// 実行チェック=================================================================================
	if (CFG.png.nOutPNG_Cont < 1)		{	return;		}
	if (CFG.png.nOutPNG_Temp != 1)		{	return;		}
	if (!AN.ring.mBoundPacked[0])		{	return;		}
	const int		nCount	= GetStepImageCount(AN, CFG, true);
	if (nCount < 1)						{	return;		}

	// 実装本体=====================================================================================
	CHsCrono crST;
	crST.Reset();

	// パレットPNG出力（g_IsothermPAL使用、文字＋等温線凡例IL3をインポーズ）-------------------------
	StepImages	IMG;
	PrepareStepImages(IMG, nCount, CFG, dt, "ContourPNG", "bound_ctr", &CTX.IL3, nullptr);
	for (int n = 0; n < nCount; n++)
	{
		IMG.vPNG[n]->SetContourParams(&DEM, AN.ring.mBoundPacked[GetStepImageSlot(AN, n)], DEM.nWidth, DEM.nAlignedWidth);
		IMG.vJob[n].SRC	= { DEM.nWidth, DEM.nHeight, DEM.nAlignedWidth, g_IsothermPAL, nullptr, nullptr };
	}
	SaveStepImages(IMG, CFG, "OutputBoundContourPNG", crST);

	// 事後処理=====================================================================================
	g_TML.SetData(PROC_TM_OutputBoundContourPNG, crST.msec());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	OutputMergedTempContourPNG
// [機能]	気温分布＋等温線を1枚のPNGにマージして出力（8bitパレット）
//			パレット: 0-236=気温分布, 237-252=等温線(閾値色), 253=背景陸地, 254=文字, 255=海
//			nOutPNG_Temp==2 時に呼ばれる（気温+等温線をマージして1枚出力）
// [引数]	DEM  : DEMデータ
//			AN   : DataAnal（mShtTemp/mBoundPacked/idx_order参照）
//			CFG  : ConfigCore（nOutPNG_Cont/nCfgPNG_TempMin/nCfgPNG_TempMax/szResultPath等）
//			dt   : 現在日時
// [戻値]	なし
// [備考]	出力先:
//			A: TempContourPNG\%04d\KEY_tempctr_YYYYMMDD_HH.png
// [作成]	2026/04/08
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void OutputMergedTempContourPNG(const DataDEM& DEM, const DataAnal& AN,
								const ConfigCore& CFG, const DateTime& dt)
{
	OutputContext& CTX		= g_OUT;
	// 実行チェック=================================================================================
	// nOutPNG_Temp==2: 気温+等温線マージ出力
	if (CFG.png.nOutPNG_Temp != 2)	{	return;		}
	if (!AN.ring.mBoundPacked[0])	{	return;		}
	if (!AN.ring.mShtTemp[0])		{	return;		}
	const int	nCount		= GetStepImageCount(AN, CFG, true);
	if (nCount < 1)					{	return;		}

	// 実装本体=====================================================================================
	CHsCrono crST;
	crST.Reset();

	const int	nW			= DEM.nWidth;
	const int	nH			= DEM.nHeight;
	const int	nWA			= DEM.nAlignedWidth;
	const int	nWide		= nWA * 2;			// 横2倍（左:気温 / 右:等温線）

	// 気温→インデックス変換係数（0～236にマップ）=================================================
	const float fTempMin	= (float)CFG.png.nCfgPNG_TempMin;
	const float fTempMax	= (float)CFG.png.nCfgPNG_TempMax;
	const float fTempScale	= (fTempMax > fTempMin)
								? 236.0f / (fTempMax - fTempMin) * (1.0f / HSS_GRD_FAC_TEMP)
								: 0.0f;
	const float fTempOffsetSht = fTempMin * HSS_GRD_FAC_TEMP;

	// 横2倍（左=気温/右=等温線）PNG出力。行生成は COutputPNG::buildRow8、文字＋凡例IL1/IL3 は overlayRow で適用
	StepImages	IMG;
	PrepareStepImages(IMG, nCount, CFG, dt, "TempContourPNG", "tempctr", &CTX.IL1, &CTX.IL3);
	for (int n = 0; n < nCount; n++)
	{
		const int	nSlot	= GetStepImageSlot(AN, n);
		IMG.vPNG[n]->SetMergedParams(&DEM, AN.ring.mShtTemp[nSlot], AN.ring.mBoundPacked[nSlot], nW, nWA, fTempScale, fTempOffsetSht);
		IMG.vJob[n].SRC	= { nW * 2, nH, nWide, g_MergedPAL, nullptr, nullptr };
	}
	SaveStepImages(IMG, CFG, "OutputMergedTempContourPNG", crST);

	// 事後処理=====================================================================================
	g_TML.SetData(PROC_TM_OutputMergedContourPNG, crST.msec());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	OutputTempDistPNG
// [機能]	気温分布PNGを出力する（疑似カラー8bit）
// [引数]	DEM  : DEMデータ
//			AN   : DataAnal（mShtTemp[idx_order[0]]/pSeaMask参照）
//			CFG  : ConfigCore（nOutPNG_Temp/szResultPath/szFileKey参照）
//			dt   : 現在日時
// [戻値]	なし
// [備考]	出力先:
//			A: TempPNG\%04d\KEY_temp_YYYYMMDD_HH.png
//			気温スケール A/B: fMin=-40℃, fMax=40℃ → 0-255
//			気温スケール R  : fMin=-10℃, fMax=10℃ → 0-255
//			pShtSrcData(int16)を使用。float変換不要のためpAnalTemp不要
// [作成]	2026/04/05
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void OutputTempDistPNG(const DataDEM& DEM, const DataAnal& AN,
					   const ConfigCore& CFG, const DateTime& dt)
{
	OutputContext& CTX		= g_OUT;
	// 実行チェック=================================================================================
	// nOutPNG_Temp==1: 気温分布のみ or 等温線と別出力
	if (CFG.png.nOutPNG_Temp != 1)	{	return;		}
	if (!AN.ring.mShtTemp[0])		{	return;		}
	const int		nCount	= GetStepImageCount(AN, CFG, false);
	if (nCount < 1)					{	return;		}

	// 実装本体=====================================================================================
	CHsCrono crST;
	crST.Reset();

	const int		nW		= DEM.nWidth;
	const int		nH		= DEM.nHeight;
	const int		nAW		= DEM.nAlignedWidth;

	// A面（高度補正あり）気温分布PNG出力
	const float		fMin	= (float)CFG.png.nCfgPNG_TempMin;
	const float		fMax	= (float)CFG.png.nCfgPNG_TempMax;

	// ConvMatrixParam設定（int16パス、VER.0.4.6.170で nSrcType 明示化）-------------------------------
	ConvMatrixParam CM;
	memset(&CM, 0, sizeof(CM));
	CM.nWidth				= nW;
	CM.nHeight				= nH;
	CM.nAlignedWidth		= nAW;
	CM.nSrcType				= CM_SRC_INT16_SCALED;			// int16(×HSS_GRD_FAC_TEMP)スケール済ソース
	CM.fShtFacTemp			= 1.0f / HSS_GRD_FAC_TEMP;		// int16→気温[℃]変換係数
	CM.fScale				= 250.0f / (fMax - fMin);		// 線形スケール（251～254:未使用、255:無効値）
	CM.fOffset				= fMin;							// 減算オフセット：(v-fMin)*fScale で 0-255に線形マップ
	CM.fMin					= fMin;
	CM.fMax					= fMax;
	CM.fInv					= -9999.0f;						// int16パスでは不使用（INT16_MIN判定）
	CM.nInvVal				= 255;							// 無効→インデックス255
	CM.nUseSIMD				= CFG.png.nCfgPNG_UseSIMD;				// PNG SIMD切替（VER.0.4.6.174、2-5対応）

	// 出力-----------------------------------------------------------------------------------------
	StepImages	IMG;
	PrepareStepImages(IMG, nCount, CFG, dt, "TempPNG", "temp", &CTX.IL1, nullptr);
	for (int n = 0; n < nCount; n++)
	{
		IMG.vConv[n]				= CM;
		IMG.vConv[n].pShtSrcData	= AN.ring.mShtTemp[GetStepImageSlot(AN, n)];
		IMG.vJob[n].SRC				= { nW, nH, nW, g_PseudoPAL, &IMG.vConv[n], nullptr };
	}
	SaveStepImages(IMG, CFG, "OutputTempDistPNG", crST);

	// 事後処理=====================================================================================
	g_TML.SetData(PROC_TM_OutputTempDistPNG, crST.msec());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitProcTimeMeas
// [機能]	処理時間計測の準備
// [引数]	CFG  : ConfigCore
// [戻値]	なし
// [備考]	なし
// [作成]	2026/03/24	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void InitProcTimeMeas(const ConfigCore& CFG, const ConfigRun& RCFG)
{
	g_TML.SetChannelNum(PROC_TM_CHS);
	HSS_TMD_HEADER &HDR = g_TML.HDR;
	HDR.nType = 0; // 無圧縮

	// 出力ファイル名設定（stat系/LOGとステム統一、Phase7-C3d）-------------------------------------
	CHsString	strFilename	= GetRunStemName(CFG, RCFG);
	strFilename	+= ".tmd";
	g_TML.SetFilename(strFilename);

	// 日時情報チャンネル設定-----------------------------------------------------------------------
	HSS_TMD_DATAINFO &CH1 = g_TML.CH.ElementAt(PROC_TM_AnalyzeDateTime);
	snprintf(CH1.szTagName, sizeof(CH1.szTagName), "%s", "AnalyzeDateTime");
	snprintf(CH1.szDataName, sizeof(CH1.szDataName), "%s", "AnalyzeDateTime");
	CH1.cDataType			= TMD_TYPE_U32;
	CH1.fSlope				= 1.0f;
	CH1.fOffset				= 0.0;
	CH1.fMin = CH1.fZero	= 2026030100.0f;
	CH1.fMax = CH1.fFull	= 2027010100.0f;
	CH1.cDigit = 0;
	// 時間計測情報チャンネル設定-------------------------------------------------------------------
	for (int i = 1; i < PROC_TM_CHS; i++)
	{
		CHsString strName;
		HSS_TMD_DATAINFO &CH = g_TML.CH.ElementAt(i);
		CH.cDataType = TMD_TYPE_U32;
		snprintf(CH.szUnit, sizeof(CH.szUnit), "%s", "msec.");
		CH.fSlope = 0.01f;
		CH.cDigit = 2;
		CH.fOffset = 0.0;
		CH.fMin = CH.fZero = 0.0f;
		CH.fMax = 100.0f;
		CH.fFull = 100.0f;
		switch (i)
		{
		case PROC_TM_Analyze1Step:					strName = "Analyze1Step";				break;
		case PROC_TM_TemperatureInterpolation:		strName = "TemperatureInterpolation";	break;
		// ch3 は欠番（旧 TemperatureSetInt16、VER.0.4.6.499 で削除）
		case PROC_TM_CalcBoundaryMaskAndCollect:	strName = "CalcBoundaryMaskAndCollect";	break;
		case PROC_TM_AreaStatics:					strName = "AreaStatics";				break;
		case PROC_TM_OutputThrStatHour:				strName = "OutputThrStatHour";			break;
		case PROC_TM_CalcProb:						strName = "CalcProb";					break;
		case PROC_TM_Centroid:						strName = "CalcCentroid";				break;
		case PROC_TM_AnayzeFlow:					strName = "AnayzeFlow";					break;
		case PROC_TM_OutputTempDistPNG:				strName = "OutputTempDistPNG";			break;
		case PROC_TM_OutputBoundContourPNG:			strName = "OutputBoundContourPNG";		break;
		case PROC_TM_OutputBoundMaskGeoTIFF:		strName = "OutputBoundMaskGeoTIFF";		break;
		case PROC_TM_OutputProbText:				strName = "OutputProbText";				break;
		case PROC_TM_OutputProbImagePNG:			strName = "OutputProbImagePNG";			break;
		case PROC_TM_OutputProbImageGeoTIFF:		strName = "OutputProbImageGeoTIFF";		break;
		case PROC_TM_OutputAnalyzeBinary:			strName = "OutputAnalyzeBinary";		break;
		case PROC_TM_OutputGeoTIFF:					strName = "OutputGeoTIFF";				break;
		case PROC_TM_OutputTempStatHour:			strName = "OutputTempStatHour";			break;
		case PROC_TM_OutputMergedContourPNG:		strName = "OutputMergedContourPNG";		break;
		case PROC_TM_OutputTempStatDay:				strName = "OutputTempStatDay";			break;
		case PROC_TM_OutputTempStatMth:				strName = "OutputTempStatMth";			break;
		case PROC_TM_OutputTempHistHour:			strName = "OutputTempHistHour";			break;
		case PROC_TM_OutputTempHistDay:				strName = "OutputTempHistDay";			break;
		case PROC_TM_OutputTempHistMth:				strName = "OutputTempHistMth";			break;
		case PROC_TM_OutputTempHistAll:				strName = "OutputTempHistAll";			break;
		case PROC_TM_OutputBoundCentroid:			strName = "OutputBoundCentroid";		break;
		case PROC_TM_TemperatureGeoTIFF:			strName = "TemperatureGeoTIFF";			break;
		case PROC_TM_FlowUGeoTIFF:					strName = "FlowUGeoTIFF";				break;
		case PROC_TM_FlowVGeoTIFF:					strName = "FlowVGeoTIFF";				break;
		case PROC_TM_DivergGeoTIFF:					strName = "DivergGeoTIFF";				break;
		case PROC_TM_VorticityGeoTIFF:				strName = "VorticityGeoTIFF";			break;
		case PROC_TM_VectorGPKG:					strName = "VectorGPKG";					break;
		case PROC_TM_ChangeAltParam:				strName = "ChangeAltParam";				break;
		}
		snprintf(CH.szTagName, sizeof(CH.szTagName), "%s", strName.GetBuffer());
		snprintf(CH.szDataName, sizeof(CH.szDataName), "%s", strName.GetBuffer());
	}

	// 出力ファイル名設定---------------------------------------------------------------------------
	g_TML.CalcChannelInfo();
	g_TML.SetDataSize(24 * 32); // 1か月分+1日、1か月に1回Flush
	g_TML.ResetCur();
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitOutputStationTemperature
// [機能]	観測点別気温ログ（OutputContext.logStDat）を初回AMeDASロード時に初期化する
// [引数]	DEM  : DEMデータ（グリッド範囲チェック用）
//			AMD   : AMeDASデータ（観測点情報取得元）
//			CFG  : ConfigCore（フラグ・パス取得元）
//			RCFG : ConfigRun（実行モード確認用）
// [戻値]	なし
// [備考]	同一ファイルで CountEntities() > 0 の場合は初期化済みとしてスキップ
//			CFG.log.nOutLog_StDat == 0 の場合は何もしない
//			DEM範囲外の観測点は登録しない（データは -9999 fill_value のまま）
// [作成]	2026/05/01	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void InitOutputStationTemperature(const DataDEM& DEM, const DataAMeDAS& AMD, const ConfigCore& CFG, const ConfigRun& RCFG)
{
	OutputContext& CTX		= g_OUT;
	if (!CFG.log.nOutLog_StDat || RCFG.nRunMode > RUN_MODE_MULTI_YEAR)
	{
		CTX.logStDat.Reset();
		return;
	}

	// 実装本体=====================================================================================
	// ファイル名設定-------------------------------------------------------------------------------
	CHsString	strFilename	= GetCommonOutputFileName(CFG, RCFG, "stdat.nc");
	// 同一cfg内の月替わりでは登録済み観測点を維持し、新設された観測点だけを追加する----------------
	const bool	bAppend	= (CTX.logStDat.CountEntities() > 0 && CTX.logStDat.IsSameFilename(strFilename.GetBuffer()));
	const int	nBefore	= bAppend ? CTX.logStDat.CountEntities() : 0;
	if (!bAppend)
	{
		CTX.logStDat.Reset();
		CTX.logStDat.SetFilename(strFilename.GetBuffer());

		// 変数登録 --------------------------------------------------------------------------------
		CTX.logStDat.AddVariable("obs_temp");
		CTX.logStDat.AddVariable("interp_temp");
		CTX.logStDat.AddVariable("loocv_temp");
	}

	// DEM範囲内の観測点を登録 =====================================================================
	for (int i = 0; i < AMD.count; i++)
	{
		int mx = AMD.pixX[i];
		int my = AMD.pixY[i];
		if (mx < 0 || mx >= DEM.nWidth || my < 0 || my >= DEM.nHeight)	{	continue;	}

		if (bAppend && CTX.logStDat.HasEntity(AMD.numbers[i]))				{	continue;	}

		float alt_mesh = DEM.pElevation[(size_t)my * DEM.nAlignedWidth + mx];
		CTX.logStDat.AddStation(
			AMD.numbers[i],
			CHsConv::SjisToUtf8(AMD.szKNames[i]).c_str(),		// 他のNetCDFと同じUTF-8で格納
			AMD.lats[i],
			AMD.lons[i],
			AMD.alts[i],
			mx,
			my,
			alt_mesh
		);
	}

	if (CTX.logStDat.CountEntities() > nBefore)
	{
		PRINTF("InitOutputStationTemperature: %d stations -> %s\n",
			CTX.logStDat.CountEntities(), strFilename.GetBuffer());
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	IsStNbrDumpTime
// [機能]	指定日時が ST_NBR_DUMP 出力対象（設定済み日時リストに一致）かを判定
// [引数]	CFG	: 共通設定（nStNbrDumpCount/nStNbrDumpDT参照）
//			dt	: 判定対象日時
// [戻値]	true:出力対象 / false:非対象
// [作成]	2026/05/03	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static bool IsStNbrDumpTime(const ConfigCore& CFG, const DateTime& dt)
{
	// 実行チェック=================================================================================
	if (CFG.log.nStNbrDumpCount <= 0)		{	return false;	}

	const int64_t nDT = (int64_t)dt.year * 1000000LL + (int64_t)dt.month * 10000LL + (int64_t)dt.day * 100LL + dt.hour;
	for (int i = 0; i < CFG.log.nStNbrDumpCount; i++)
	{
		if (CFG.log.nStNbrDumpDT[i] == nDT)	{	return true;	}
	}
	return false;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	GetNbrWeight
// [機能]	近傍点kの重み（float/int16の差を吸収）を返す
// [引数]	AN		: 解析バッファ（pNbrW/pNbrWF参照）
//			base	: 近傍テーブル基点（landIdx*NBR_MAX）
//			k		: 近傍インデックス
// [戻値]	重み値
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static float GetNbrWeight(const DataAnal& AN, int base, int k)
{
	if (AN.nbr.nNbrFloatMode & NBR_MODE_W_FLOAT)
	{
		return AN.nbr.pNbrWF[base + k];
	}
	return (float)AN.nbr.pNbrW[base + k] * (1.0f / W_U16_SCALE);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	GetNbrAltW
// [機能]	近傍点kの高度補正項（現在キャッシュ面、float/int16の差を吸収）を返す
// [引数]	AN		: 解析バッファ（pNbrAltW/pNbrAltWF・現在面参照）
//			base	: 近傍テーブル基点（landIdx*NBR_MAX）
//			k		: 近傍インデックス
// [戻値]	高度補正項 [℃]
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static float GetNbrAltW(const DataAnal& AN, int base, int k)
{
	if (AN.nbr.nNbrFloatMode & NBR_MODE_W_FLOAT)
	{
		// pCurNbrAltWF は時刻帯キャッシュ使用時のみ差し替わる。nullptr時は本体面を参照する。
		const float* pAltWF = (AN.nbr.pCurNbrAltWF) ? AN.nbr.pCurNbrAltWF : AN.nbr.pNbrAltWF;
		return pAltWF[base + k];
	}
	// pCurNbrAltW は時刻帯キャッシュ使用時のみ差し替わる。nullptr時は本体面を参照する。
	const int16_t* pAltW = (AN.nbr.pCurNbrAltW) ? AN.nbr.pCurNbrAltW : AN.nbr.pNbrAltW;
	return (float)pAltW[base + k] * (1.0f / ALTW_I16_SCALE);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	PrintFloatTSV
// [機能]	float値をTSV1セル出力（NaNは空セル、それ以外は%.6f）
// [引数]	fp	: 出力先
//			v	: 出力値
// [戻値]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void PrintFloatTSV(FILE* fp, float v)
{
	if (std::isnan(v))	{	fprintf(fp, "\t");			}
	else				{	fprintf(fp, "\t%.6f", v);	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	PrintNameTSV
// [機能]	Shift-JIS文字列をUTF-8へ変換してTSV1セル出力
// [引数]	fp		: 出力先
//			pszSjis	: Shift-JIS文字列
// [戻値]	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void PrintNameTSV(FILE* fp, const char* pszSjis)
{
	std::string strUtf8 = CHsConv::SjisToUtf8(pszSjis);
	fprintf(fp, "\t%s", strUtf8.c_str());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	OutputStNbrDumpHour
// [機能]	観測点別の近傍点情報を出力
// [引数]	DEM		: DEMデータ（グリッドサイズ参照用）
//			AMD		: AMeDASデータ（観測点位置・実測値）
//			AN		: 解析データ（mShtTemp補間結果）
//			CFG		: 解析設定ConfigCore
//			y/m/d/h : 対象日時
// [戻値]	なし
// [備考]	なし
// [作成]	2026/05/03	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void OutputStNbrDumpHour(const DataDEM& DEM, const DataAMeDAS& AMD, const DataAnal& AN, const ConfigCore& CFG, const DateTime& dt)
{
	// 実行チェック=================================================================================
	if (!IsStNbrDumpTime(CFG, dt))												{	return;	}
	if (!AN.pLandIdxMap || !AN.nbr.pNbrN || !AN.nbr.pNbrIdx || !AN.nbr.pNbrD2)	{	return;	}
	if (!AN.ring.mShtTemp[GetCurrentTempSlot(AN)])								{	return;	}

	const bool bFloat = (AN.nbr.nNbrFloatMode & NBR_MODE_W_FLOAT) != 0;
	if (bFloat)
	{
		if (!AN.nbr.pNbrWF || !AN.nbr.pNbrAltWF)							{	return;	}
	}
	else
	{
		if (!AN.nbr.pNbrW || !AN.nbr.pNbrAltW)								{	return;	}
	}

	CHsString strPath;
	CHsString strFile;
	strPath = MakeYearDir(CFG, "StNbrDump", dt.year);
	strFile.Format("%s" HS_SEP "%s_stnbr_%04d%02d%02d_%02d.tsv", strPath.GetBuffer(), CFG.path.szStatFileKey, dt.year, dt.month, dt.day, dt.hour);

	FILE* fp = fopen(strFile.GetBuffer(), "wb");
	if (!fp)								{	return;	}

	fprintf(fp,
		"datetime\ttarget_idx\ttarget_id\ttarget_name\ttarget_lat\ttarget_lon\ttarget_alt\ttarget_mesh_alt\ttarget_coast_m\ttarget_x\ttarget_y\tland_idx\tlapse_rate\tobs_temp\tinterp_temp\tinterp_recalc\tloocv_temp\tloocv_diff\tnbr_count\tself_rank\trank\tnbr_idx\tnbr_id\tnbr_name\tnbr_lat\tnbr_lon\tnbr_alt\tnbr_mesh_alt\tnbr_coast_m\tdist_m\talt_diff_m\taltW\tweight\tweight_norm_all\tweight_norm_loocv\tnbr_obs_temp\tnbr_adj_temp\tcontrib_all\tcontrib_loocv\tis_self\tused_all\tused_loocv\n");

	const int16_t* pSht = AN.ring.mShtTemp[GetCurrentTempSlot(AN)];
	char szDT[16];
	sprintf(szDT, "%04d%02d%02d%02d", dt.year, dt.month, dt.day, dt.hour);

	for (int i = 0; i < AMD.count; i++)
	{
		const int mx = AMD.pixX[i];
		const int my = AMD.pixY[i];
		if (mx < 0 || mx >= DEM.nWidth || my < 0 || my >= DEM.nHeight)	{	continue;	}

		const size_t	fullIdx		= (size_t)my * DEM.nAlignedWidth + mx;
		const int		landIdx		= AN.pLandIdxMap[fullIdx];
		if (landIdx < 0)												{	continue;	}

		const int		base		= landIdx * NBR_MAX;
		const int		nNbr		= (int)AN.nbr.pNbrN[landIdx];
		float			sumNumAll	= 0.0f;
		float			sumDenAll	= 0.0f;
		float			sumNumLOO	= 0.0f;
		float			sumDenLOO	= 0.0f;
		int				selfK		= -1;

		for (int k = 0; k < nNbr; k++)
		{
			const int j = (int)AN.nbr.pNbrIdx[base + k];
			if (j < 0 || j >= AMD.count)			{	continue;	}
			if (j == i)
			{
				selfK = k;
			}

			const float Tj = AMD.fTemps[j];
			if (std::isnan(Tj))						{	continue;	}

			const float w		= GetNbrWeight(AN, base, k);
			const float altW	= GetNbrAltW(AN, base, k);
			if (w <= 0.0f)							{	continue;	}

			sumNumAll += w * (Tj + altW);
			sumDenAll += w;
			if (j != i)
			{
				sumNumLOO += w * (Tj + altW);
				sumDenLOO += w;
			}
		}

		const int16_t	svInterp	= pSht[fullIdx];
		const float		TInterp		= (svInterp != INT16_MIN) ? (float)svInterp * (1.0f / HSS_GRD_FAC_TEMP) : NAN;
		const float		TRecalc		= (sumDenAll > 0.0f) ? sumNumAll / sumDenAll : NAN;
		const float		TLoocv		= (sumDenLOO > 0.0f) ? sumNumLOO / sumDenLOO : NAN;
		const float		obs_i		= AMD.fTemps[i];
		const float		looDiff		= (!std::isnan(TLoocv) && !std::isnan(obs_i)) ? TLoocv - obs_i : NAN;
		const float		targetAlt	= DEM.pElevation ? DEM.pElevation[fullIdx] : NAN;
		const float		targetCoast	= DEM.pCoastDist ? DEM.pCoastDist[fullIdx] : NAN;

		for (int k = 0; k < nNbr; k++)
		{
			const int	j			= (int)AN.nbr.pNbrIdx[base + k];
			const bool	bValidJ		= (j >= 0 && j < AMD.count);
			const bool	bSelf		= (j == i);
			const float	w			= GetNbrWeight(AN, base, k);
			const float	altW		= GetNbrAltW(AN, base, k);
			const float	altDiff		= NbrGetAltDiff(AN, base, k);
			const float	dist		= sqrtf(AN.nbr.pNbrD2[base + k]);
			const float	Tj			= bValidJ ? AMD.fTemps[j] : NAN;
			const bool	bUsedAll	= (bValidJ && !std::isnan(Tj) && w > 0.0f);
			const bool	bUsedLOO	= (bUsedAll && !bSelf);
			const float	TAdj		= bUsedAll ? Tj + altW : NAN;
			const float	wNormAll	= (bUsedAll && sumDenAll > 0.0f) ? w / sumDenAll : 0.0f;
			const float	wNormLOO	= (bUsedLOO && sumDenLOO > 0.0f) ? w / sumDenLOO : 0.0f;
			const float	contAll		= bUsedAll ? wNormAll * TAdj : NAN;
			const float	contLOO		= bUsedLOO ? wNormLOO * TAdj : NAN;

			int			nbrX		= bValidJ ? AMD.pixX[j] : -1;
			int			nbrY		= bValidJ ? AMD.pixY[j] : -1;
			float		nbrMeshAlt	= NAN;
			float		nbrCoast	= NAN;
			if (nbrX >= 0 && nbrX < DEM.nWidth && nbrY >= 0 && nbrY < DEM.nHeight)
			{
				const size_t nbrFullIdx = (size_t)nbrY * DEM.nAlignedWidth + nbrX;
				nbrMeshAlt = DEM.pElevation ? DEM.pElevation[nbrFullIdx] : NAN;
				nbrCoast   = DEM.pCoastDist ? DEM.pCoastDist[nbrFullIdx] : NAN;
			}

			fprintf(fp, "%s\t%d\t%d", szDT, i, AMD.numbers[i]);
			PrintNameTSV(fp, AMD.szKNames ? AMD.szKNames[i] : "");
			fprintf(fp, "\t%.6f\t%.6f\t%.3f", AMD.lats[i], AMD.lons[i], AMD.alts[i]);
			PrintFloatTSV(fp, targetAlt);
			PrintFloatTSV(fp, targetCoast);
			fprintf(fp, "\t%d\t%d\t%d", mx, my, landIdx);
			PrintFloatTSV(fp, AN.nbr.pLandLapse ? AN.nbr.pLandLapse[landIdx] : NAN);
			PrintFloatTSV(fp, obs_i);
			PrintFloatTSV(fp, TInterp);
			PrintFloatTSV(fp, TRecalc);
			PrintFloatTSV(fp, TLoocv);
			PrintFloatTSV(fp, looDiff);
			fprintf(fp, "\t%d\t%d\t%d\t%d\t%d", nNbr, selfK, k, j, bValidJ ? AMD.numbers[j] : -1);
			PrintNameTSV(fp, (bValidJ && AMD.szKNames) ? AMD.szKNames[j] : "");
			if (bValidJ)
			{
				fprintf(fp, "\t%.6f\t%.6f\t%.3f", AMD.lats[j], AMD.lons[j], AMD.alts[j]);
			}
			else
			{
				fprintf(fp, "\t\t\t");
			}
			PrintFloatTSV(fp, nbrMeshAlt);
			PrintFloatTSV(fp, nbrCoast);
			fprintf(fp, "\t%.3f\t%.3f\t%.6f\t%.8f\t%.8f\t%.8f",
				dist, altDiff, altW, w, wNormAll, wNormLOO);
			PrintFloatTSV(fp, Tj);
			PrintFloatTSV(fp, TAdj);
			PrintFloatTSV(fp, contAll);
			PrintFloatTSV(fp, contLOO);
			fprintf(fp, "\t%d\t%d\t%d\n", bSelf ? 1 : 0, bUsedAll ? 1 : 0, bUsedLOO ? 1 : 0);
		}
	}

	fclose(fp);
	PRINTF("OutputStNbrDumpHour: %s\n", strFile.GetBuffer());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	OutputStDatHour
// [機能]	観測点情報の時別出力
// [引数]	DEM		: DEMデータ（グリッドサイズ参照用）
//			AMD		: AMeDASデータ（観測点位置・実測値）
//			AN		: 解析データ（mShtTemp補間結果）
//			CFG		: 解析設定ConfigCore
//			y/m/d/h : 対象日時
// [戻値]	なし
// [備考]	なし
// [作成]	2026/05/03	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void OutputStDatHour(const DataDEM& DEM, const DataAMeDAS& AMD, const DataAnal& AN, const ConfigCore& CFG, const DateTime& dt)
{
	OutputContext& CTX		= g_OUT;
	OutputStNbrDumpHour(DEM, AMD, AN, CFG, dt);

	if (!CFG.log.nOutLog_StDat)												{	return;	}
	if (CTX.logStDat.CountEntities() == 0)									{	return;	}

	const int varObs	= CTX.logStDat.GetVarIndex("obs_temp");
	const int varInterp	= CTX.logStDat.GetVarIndex("interp_temp");
	if (varObs < 0 || varInterp < 0)										{	return;	}

	if (CTX.logStDat.BeginTime(dt.year, dt.month, dt.day, dt.hour) < 0)		{	return;	}

	const int16_t* pSht = AN.ring.mShtTemp[GetCurrentTempSlot(AN)];

	for (int i = 0; i < AMD.count; i++)
	{
		// 観測気温（欠測=NANはfill_valueのまま）
		const float obs = AMD.fTemps[i];
		if (!std::isnan(obs))
		{
			CTX.logStDat.SetValueById(varObs, AMD.numbers[i], obs);
		}

		// 補間気温（範囲外・INT16_MIN=無効はfill_valueのまま）
		const int mx = AMD.pixX[i];
		const int my = AMD.pixY[i];
		if (mx >= 0 && mx < DEM.nWidth && my >= 0 && my < DEM.nHeight)
		{
			const int16_t sv = pSht[(size_t)my * DEM.nAlignedWidth + mx];
			if (sv != INT16_MIN)
			{
				CTX.logStDat.SetValueById(varInterp, AMD.numbers[i], (float)sv * (1.0f / HSS_GRD_FAC_TEMP));
			}
		}
	}
	// LOOCV計算（loocv_temp変数が登録済み かつ Barnes補間時のみ）==================================
	const int varLoocv = CTX.logStDat.GetVarIndex("loocv_temp");
	if (varLoocv >= 0 && AN.nbr.nPreMethod == INTERP_BARNES)
	{
		const bool bFloat = (AN.nbr.nNbrFloatMode & NBR_MODE_W_FLOAT) != 0;
		const float* pAltWF = (AN.nbr.pCurNbrAltWF) ? AN.nbr.pCurNbrAltWF : AN.nbr.pNbrAltWF;
		const int16_t* pAltW = (AN.nbr.pCurNbrAltW) ? AN.nbr.pCurNbrAltW : AN.nbr.pNbrAltW;
		// デバッグ対象: 1999/1/1 6:00 の特定4局のみ出力
		static const int DBG_IDS[] = { 48066, 48216, 41361, 43241 };
		const bool       bDbgTime  = (dt.year == 1999 && dt.month == 1 && dt.day == 1 && dt.hour == 6);
		for (int i = 0; i < AMD.count; i++)
		{
			const float obs_i = AMD.fTemps[i];
			if (std::isnan(obs_i))				{	continue;	}	// 欠測はスキップ

			const int mx = AMD.pixX[i];
			const int my = AMD.pixY[i];
			if (mx < 0 || mx >= DEM.nWidth || my < 0 || my >= DEM.nHeight)	{	continue;	}

			const int landIdx = AN.pLandIdxMap[(size_t)my * DEM.nAlignedWidth + mx];
			if (landIdx < 0)					{	continue;	}	// 海など陸地外

			const int base = landIdx * NBR_MAX;
			const int nNbr = (int)AN.nbr.pNbrN[landIdx];

			// 近傍リストで自分(観測点i)のスロットを探す--------------------------------------------
			int selfK = -1;
			for (int k = 0; k < nNbr; k++)
			{
				if ((int)AN.nbr.pNbrIdx[base + k] == i)
				{
					selfK = k;
					break;
				}
			}

			// デバッグ対象判定---------------------------------------------------------------------
			bool bDbgSta = false;
			if (CFG.log.nOutLog_Debug > 0)
			{
				if (bDbgTime)
				{
					for (int dd = 0; dd < 4; dd++)
					{
						if (AMD.numbers[i] == DBG_IDS[dd])
						{
							bDbgSta = true;
							break;
						}
					}
				}

				if (selfK < 0)
				{
					if (bDbgSta)
					{
						printf("[DBG] STA=%d selfK=-1(自局がNBRにない) AMD-idx=%d mx=%d my=%d landIdx=%d nNbr=%d\n",
							   AMD.numbers[i], i, mx, my, landIdx, nNbr);
						for (int k = 0; k < nNbr; k++)
						{
							int jdx  = (int)AN.nbr.pNbrIdx[base + k];
							int snum = (jdx >= 0 && jdx < AMD.count) ? AMD.numbers[jdx] : -1;
							printf("  k=%02d jdx=%4d snum=%6d\n", k, jdx, snum);
						}
					}
					continue;	// 自分が近傍外（距離大）
				}
			}

			// 自分を除いた近傍でBarnes加重平均-----------------------------------------------------
			float sumNum = 0.0f;
			float sumDen = 0.0f;
			for (int k = 0; k < nNbr; k++)
			{
				if (k == selfK)				{	continue;	}
				const float T_j = AMD.fTemps[(int)AN.nbr.pNbrIdx[base + k]];
				if (std::isnan(T_j))		{	continue;	}
				float w, altW;
				if (bFloat)
				{
					w    = AN.nbr.pNbrWF   [base + k];
					altW = pAltWF[base + k];
				}
				else
				{
					w    = (float)AN.nbr.pNbrW   [base + k] * (1.0f / W_U16_SCALE);
					altW = (float)pAltW[base + k] * (1.0f / ALTW_I16_SCALE);
				}
				sumNum += w * (T_j + altW);
				sumDen += w;
			}
			if (sumDen > 0.0f)
			{
				CTX.logStDat.SetValueById(varLoocv, AMD.numbers[i], sumNum / sumDen);
			}

			// ↓ デバッグダンプ--------------------------------------------------------------------
			if (CFG.log.nOutLog_Debug > 0 && bDbgSta)
			{
				const int16_t sv_dbg   = pSht[(size_t)my * DEM.nAlignedWidth + mx];
				const float   T_interp = (sv_dbg != INT16_MIN) ? (float)sv_dbg * (1.0f / HSS_GRD_FAC_TEMP) : -9999.0f;
				const float   T_loocv  = (sumDen > 0.0f) ? sumNum / sumDen : -9999.0f;

				// Barnes再計算（自己含む全近傍）→ pSht値と一致するか確認
				float chkNum = 0.0f, chkDen = 0.0f;
				for (int k = 0; k < nNbr; k++)
				{
					int   jdx  = (int)AN.nbr.pNbrIdx[base + k];
					float Tj   = (jdx >= 0 && jdx < AMD.count) ? AMD.fTemps[jdx] : NAN;
					if (std::isnan(Tj))		{	continue;	}
					float w    = bFloat ? AN.nbr.pNbrWF[base+k]    : (float)AN.nbr.pNbrW[base+k]    * (1.0f / W_U16_SCALE);
					float altW = bFloat ? pAltWF[base+k]       : (float)pAltW[base+k] * (1.0f / ALTW_I16_SCALE);
					chkNum += w * (Tj + altW);
					chkDen += w;
				}
				const float T_recalc = (chkDen > 0.0f) ? chkNum / chkDen : -9999.0f;
				const float w_self   = bFloat ? AN.nbr.pNbrWF[base+selfK] : (float)AN.nbr.pNbrW[base+selfK] * (1.0f / W_U16_SCALE);

				printf("\n=== DBG STA=%d AMD-idx=%d mx=%d my=%d landIdx=%d selfK=%d ===\n",
				       AMD.numbers[i], i, mx, my, landIdx, selfK);
				printf("  obs=%.4f  interp(pSht)=%.4f  loocv=%.4f  Barnes再計算=%.4f\n",
				       obs_i, T_interp, T_loocv, T_recalc);
				printf("  diff=%.4f  loocv_err=%.4f  再計算err=%.4f  ★pSht-再計算=%.4f\n",
				       T_interp - obs_i, T_loocv - obs_i, T_recalc - obs_i, T_interp - T_recalc);
				printf("  w_self=%.5f  W_total=%.4f  f=%.4f\n",
				       w_self, chkDen, (chkDen > 0.0f) ? w_self / chkDen : 0.0f);
				printf("  [k]  [jdx] [snum]   [T_j]    [w]       [altW]    [T+altW]\n");
				for (int k = 0; k < nNbr; k++)
				{
					int   jdx  = (int)AN.nbr.pNbrIdx[base + k];
					int   snum = (jdx >= 0 && jdx < AMD.count) ? AMD.numbers[jdx] : -1;
					float Tj   = (jdx >= 0 && jdx < AMD.count) ? AMD.fTemps[jdx]  : NAN;
					float w    = bFloat ? AN.nbr.pNbrWF[base+k]    : (float)AN.nbr.pNbrW[base+k]    * (1.0f / W_U16_SCALE);
					float altW = bFloat ? pAltWF[base+k]       : (float)pAltW[base+k] * (1.0f / ALTW_I16_SCALE);
					printf("  %02d  %4d  %6d  %7.3f  %8.5f  %8.4f  %7.3f%s\n",
					       k, jdx, snum, Tj, w, altW,
					       std::isnan(Tj) ? NAN : Tj + altW,
					       (k == selfK) ? "  <SELF" : "");
				}
			}
			// ↑ デバッグダンプ--------------------------------------------------------------------
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	ReportNetCDFWriteError
// [機能]	NetCDF出力クラスが保持する最初の書込みエラーを1回だけ診断出力する
// [引数]	pszType	: 出力種別の固定文字列
//			Status	: 確認するNetCDF書込み状態
//			pszFile	: 出力ファイル名
// [戻値]	0:エラーなし、-1:エラーあり
// [備考]	同一エラーの診断済み状態はStatus内に保持する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static int ReportNetCDFWriteError(const char* pszType, CNetCDFWriteStatus& Status, const char* pszFile)
{
	if (!Status.HasWriteError())
	{
		return 0;
	}
	if (Status.TakeWriteErrorReport())
	{
		PRINTF("Error: NetCDF output failed: type=%s file=%s operation=%s code=%d message=%s\n",
			pszType ? pszType : "", pszFile ? pszFile : "", Status.GetWriteErrorOperation(),
			Status.GetWriteErrorCode(), nc_strerror(Status.GetWriteErrorCode()));
	}
	return -1;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	FlushAllTextOut
// [機能]	全テキスト出力用グローバル定義クラスのフラッシュ
// [引数]	nHistMode	: 時別ヒストグラムNetCDFの書き方（NcHistFlushMode）
// [戻値]	0:段階4対象NetCDFのflush成功、-1:一つ以上失敗
// [備考]	TXTとログは従来どおりflushする。戻値へ反映するのは5つのNetCDFだけ。
//			時別ヒストグラムは1か月分で約100MBあり圧縮に時間がかかるので、NC_HIST_FLUSH_ASYNC では別スレッドに任せて
//			すぐ戻る。その失敗は、次に本関数を呼んだ時に報告する（走行の最後は必ず NC_HIST_FLUSH_SYNC で呼ぶ）
// [作成]	2026/04/04	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int FlushAllTextOut(NcHistFlushMode nHistMode)
{
	OutputContext&	CTX		= g_OUT;
	int				nResult	= 0;
	// 前回任せた時別ヒストグラムの書出しが終わるまで待つ
	CTX.ncTempHistHr.WaitAsync();
	for (int i=0; i<TOUT_MAX_CNT; i++)
	{
		CTX.aTOUT[i].Flush();
	}
	g_LF.Flush();
	if (!CTX.logStDat.Flush())
	{
		nResult = -1;
	}
	// NC バッファ書き出し
	if (!CTX.ncThrStatHr.Flush())
	{
		nResult = -1;
	}
	if (!CTX.ncTempStatHr.Flush())
	{
		nResult = -1;
	}
	if (nHistMode == NC_HIST_FLUSH_SYNC && !CTX.ncTempHistHr.Flush())
	{
		nResult = -1;
	}
	if (!CTX.ncBoundCentroid.Flush())
	{
		nResult = -1;
	}

	if (ReportNetCDFWriteError("stdat", CTX.logStDat, CTX.logStDat.GetFileName()) < 0)
	{
		nResult = -1;
	}
	if (ReportNetCDFWriteError("threshold_stat_hourly", CTX.ncThrStatHr, CTX.ncThrStatHr.GetFileName()) < 0)
	{
		nResult = -1;
	}
	if (ReportNetCDFWriteError("temp_stat_hourly", CTX.ncTempStatHr, CTX.ncTempStatHr.GetFileName()) < 0)
	{
		nResult = -1;
	}
	if (ReportNetCDFWriteError("temp_hist_hourly", CTX.ncTempHistHr, CTX.ncTempHistHr.GetFileName()) < 0)
	{
		nResult = -1;
	}
	if (ReportNetCDFWriteError("bound_centroid", CTX.ncBoundCentroid, CTX.ncBoundCentroid.GetFileName()) < 0)
	{
		nResult = -1;
	}
	// ほかのNetCDFを書き終えてから、時別ヒストグラムの書出しを別スレッドで始める
	if (nHistMode == NC_HIST_FLUSH_ASYNC)
	{
		CTX.ncTempHistHr.FlushAsync();
	}
	return nResult;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitHourlyStatNC
// [機能]	時別統計NetCDF（threshold/temp_stat/temp_hist/bound_centroid）の初期化
// [引数]	CFG  : ConfigCore
//			RCFG : ConfigRun
//			AN	 : DataAnal（エリア定義・閾値等のスキーマ確定に使用）
// [戻値]	なし
// [備考]	BuildAreaMask 後に呼ぶ（DataAnal依存）。各NCは設定により作成有無を判断
// [作成]	2026/04/04	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void InitHourlyStatNC(const ConfigCore& CFG, const ConfigRun& RCFG, const DataAnal& AN)
{
	OutputContext& CTX		= g_OUT;
	CTX.ncThrStatHr.Reset();
	CTX.ncTempStatHr.Reset();
	CTX.ncTempHistHr.Reset();
	CTX.ncBoundCentroid.Reset();

	// 実行チェック=================================================================================
	// mode3（COMPARE）は廃止（VER.0.4.6.413）
	if (RCFG.nRunMode == RUN_MODE_VALUE_SURVEY)		{	return;		}
	if (RCFG.nRunMode == RUN_MODE_EVAL_INTERP)		{	return;		}
	if (RCFG.nRunMode == RUN_MODE_OPTIM_PARAMS)		{	return;		}
	if (RCFG.nRunMode == RUN_MODE_AREA_CHAR)		{	return;		}

	// CThrStatHourNC 初期化（threshold_stat_hourly.nc）-------------------------------------------
	if (HasNcOutput(CFG.thrOut.nThrHourOut) && (strcmp(CFG.meta.szType, "main") != 0 || CFG.anal.nAnalAreaStat >= 1))
	{
		CHsString strFile = GetCommonOutputFileName(CFG, RCFG, "threshold_stat_hourly.nc");
		CTX.ncThrStatHr.Init(CFG, RCFG, AN, strFile.GetBuffer());
	}

	// CTempStatHourNC 初期化（temp_stat_hourly.nc）-----------------------------------------------
	if (CFG.anal.nAnalAreaStat >= 1 && HasNcOutput(CFG.tempStat.nTempStatOutHour))
	{
		CHsString strFile = GetCommonOutputFileName(CFG, RCFG, "temp_stat_hourly.nc");
		CTX.ncTempStatHr.Init(CFG, RCFG, AN, strFile.GetBuffer());
	}

	// CTempHistHourNC 初期化（temp_hist_hourly.nc）-----------------------------------------------
	if (CFG.anal.nAnalAreaHist >= 1 && HasNcOutput(CFG.tempHist.nTempHistOutHour))
	{
		CHsString strFile = GetCommonOutputFileName(CFG, RCFG, "temp_hist_hourly.nc");
		CTX.ncTempHistHr.Init(CFG, RCFG, AN, strFile.GetBuffer());
	}

	// CBoundCentroidNC 初期化（bound_centroid.nc）------------------------------------------------
	if (CFG.anal.nAnalCentroid > 0 && CFG.threshold.nCntThresholds > 0)
	{
		CHsString strFile = GetCommonOutputFileName(CFG, RCFG, "bound_centroid.nc");
		CTX.ncBoundCentroid.Init(CFG, RCFG, AN, strFile.GetBuffer());
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [構造体/テーブル] TempTextDef + g_TempTextDefs
// [機能] TempStat / TempHist の Hour/Day/Mth/All 計8出力をテーブル駆動化（VER.0.4.6.165）
//        旧 InitOutputTempStat[Hour|Day|Mth|All] / InitOutputTempHist[Hour|Day|Mth|All] の代替
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
struct TempTextDef {
	int          nToutIdx;          // TOUT_TEMP_STAT_HR 等
	const char*  szSuffix;          // "temp_stat_hourly.txt" 等
	int          nOutMode;          // 0=Hour, 1=Day, 2=Mth, 3=All（共通ヘルパー InitOutputTempStat/Hist の mode 引数）
	bool         bIsHist;           // false=Stat（nAnalAreaStat/nTempStatOut*）, true=Hist（nAnalAreaHist/nTempHistOut*）
};
// 前方宣言: InitOutputTempHist は本ファイル後方で定義
static void InitOutputTempHistCore(OutputContext& CTX, const ConfigCore& CFG, const ConfigRun& RCFG, int nToutIdx, int nOutMode);

static const TempTextDef g_TempTextDefs[] = {
	{ TOUT_TEMP_STAT_HR,  "temp_stat_hourly.txt",  0, false },
	{ TOUT_TEMP_STAT_DAY, "temp_stat_daily.txt",   1, false },
	{ TOUT_TEMP_STAT_MTH, "temp_stat_monthly.txt", 2, false },
	{ TOUT_TEMP_STAT_ALL, "temp_stat_total.txt",   3, false },
	{ TOUT_TEMP_HIST_HR,  "temp_hist_hourly.txt",  0, true  },
	{ TOUT_TEMP_HIST_DAY, "temp_hist_daily.txt",   1, true  },
	{ TOUT_TEMP_HIST_MTH, "temp_hist_monthly.txt", 2, true  },
	{ TOUT_TEMP_HIST_ALL, "temp_hist_total.txt",   3, true  },
};

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	IsTempTextEnabled
// [機能]	CFG の設定から対象の気温テキスト出力が有効か判定
//			CFG から対象 nOutMode の出力フラグを取得（Hour は bit 1 検査、他は >=1 検査）
// [引数]	CFG			: ConfigCore
//			bIsHist		: true=TempHist 出力か、false=TempStat 出力か
//			nOutMode	: 0=Hour、1=Day、2=Mth、3=All（g_TempTextDefs の nOutMode と同じ）
// [戻値]	true=有効、false=無効
// [備考]	なし
// [作成]	2026/05/17	VER.0.4.6.162
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static bool IsTempTextEnabled(const ConfigCore& CFG, bool bIsHist, int nOutMode)
{
	if (bIsHist)
	{
		if (CFG.anal.nAnalAreaHist < 1)		{	return false;	}
		switch (nOutMode)
		{
		case 0:		return HasTextOutput(CFG.tempHist.nTempHistOutHour);
		case 1:		return CFG.tempHist.nTempHistOutDay >= 1;
		case 2:		return CFG.tempHist.nTempHistOutMth >= 1;
		case 3:		return CFG.tempHist.nTempHistOutAll >= 1;
		}
	}
	else
	{
		if (CFG.anal.nAnalAreaStat < 1)		{	return false;	}
		switch (nOutMode)
		{
		case 0:		return HasTextOutput(CFG.tempStat.nTempStatOutHour);
		case 1:		return CFG.tempStat.nTempStatOutDay >= 1;
		case 2:		return CFG.tempStat.nTempStatOutMth >= 1;
		case 3:		return CFG.tempStat.nTempStatOutAll >= 1;
		}
	}
	return false;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitOneTempTextOutput
// [機能]	CFG の設定から対象の気温テキスト出力が有効か判定して、必要なテキスト出力の初期化を行う（1出力分）
// [引数]	CFG			: ConfigCore
//			RCFG		: ConfigRun
//			def			: 初期化対象の気温テキスト出力定義（g_TempTextDefs の要素）
// [戻値]	なし
// [備考]	なし
// [作成]	2026/05/17	VER.0.4.6.162
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void InitOneTempTextOutput(OutputContext& CTX, const ConfigCore& CFG, const ConfigRun& RCFG, const TempTextDef& def)
{
	if (!IsTempTextEnabled(CFG, def.bIsHist, def.nOutMode))		{	return;	}
	CHsString strFilename = GetCommonOutputFileName(CFG, RCFG, def.szSuffix);
	CTX.aTOUT[def.nToutIdx].Open(strFilename);
	if (def.bIsHist)	{	InitOutputTempHistCore(CTX, CFG, RCFG, def.nToutIdx, def.nOutMode);	}
	else				{	InitOutputTempStatCore(CTX, CFG, RCFG, def.nToutIdx, def.nOutMode);	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitAllTextOut
// [機能]	CFG の設定から対象の気温テキスト出力が有効か判定して、必要なテキスト出力の初期化を行う
// [引数]	CFG  : ConfigCore
//			RCFG : ConfigRun
// [戻値]	なし
// [備考]	なし
// [作成]	2026/05/17	VER.0.4.6.162
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void InitAllTextOut(const ConfigCore& CFG, const ConfigRun& RCFG)
{
	OutputContext& CTX		= g_OUT;
	for (int i = 0; i < TOUT_MAX_CNT; i++)
	{
		CTX.aTOUT[i].Close();
	}

	// 実行チェック=================================================================================
	// mode3（COMPARE）は廃止（VER.0.4.6.413）
	if (RCFG.nRunMode == RUN_MODE_VALUE_SURVEY)	{	return;	}	// VALUE_SURVEY はテキスト出力なし
	if (RCFG.nRunMode == RUN_MODE_EVAL_INTERP)	{	return;	}	// EVAL_INTERP はテキスト出力なし
	if (RCFG.nRunMode == RUN_MODE_OPTIM_PARAMS)	{	return;	}	// OPTIM_PARAMS はテキスト出力なし
	if (RCFG.nRunMode == RUN_MODE_AREA_CHAR)	{	return;	}	// AREA_CHAR はテキスト出力なし

	// 実装本体=====================================================================================
	InitOutputProbText(CFG, RCFG);			// 閾値気温確率解析出力ファイル初期化
	InitOutputBoundCentroid(CFG, RCFG);			// 境界面重心TXT出力は廃止（NetCDFはInitHourlyStatNCで初期化）
	InitOutputThrStatMonthLo(CFG, RCFG);	// 月次エリア統計（T<閾値）
	InitOutputThrStatMonthHi(CFG, RCFG);	// 月次エリア統計（T≥閾値）
	InitOutputThrStatHour(CFG, RCFG);		// 時別エリア統計
	// TempStat × 4 + TempHist × 4 = 8 出力をテーブル駆動で初期化（旧 Init* ラッパー削除）
	for (const auto& def : g_TempTextDefs)
	{
		InitOneTempTextOutput(CTX, CFG, RCFG, def);
	}
	FlushAllTextOut();
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	OutputTempHistCore（内部ヘルパー）
// [機能]	気温ヒストグラムバッファをBIN℃刻みに集約してTOUTに出力
// [引数]	CTX			: 出力コンテキスト
//			AN			: DataAnal
//			CFG			: ConfigCore（nTempHistMin/Max/Bin 参照）
//			mode		: 動作モード、0:通常（テキスト出力あり）、1:テキスト出力なし
//			pHistHourBuf	: 時別uint32_t [OBTAIN_AREA × THIST_BINS]、期間出力時NULL
//			pHistPeriodBuf : 期間uint64_t [OBTAIN_AREA × THIST_BINS]、時別出力時NULL
//			nToutIdx	: 書込先 OutputContext.aTOUT インデックス
//			szTimeKey	: 行識別子文字列（"2005/01/01 00:00" 等）
//			nOutMode	: 出力モード、0:時別、1:日別、2:月別、3:全体
//			pDT			: 書込対象日時（nOutMode=3:全体の時はNULL）
// [戻値]	なし
// [作成]	2026/04/11	渡辺　裕朗
// [備考]	入力は一方だけ非null。両方null／非nullでは何もしない
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void OutputTempHistCore(OutputContext& CTX, const DataAnal& AN, const ConfigCore& CFG, const int mode,
	const uint32_t* pHistHourBuf, const uint64_t* pHistPeriodBuf,
	int nToutIdx, const char* szTimeKey, const int nOutMode, const DateTime* pDT)
{
	if ((pHistHourBuf == NULL) == (pHistPeriodBuf == NULL))
	{
		return;
	}
	const int	nOut		= 1 + CFG.area.nAreas;
	// ビン数: MIN〜MAXをBIN刻み（MAXも含む）
	// 例: MIN=-20, MAX=20, BIN=2 → 21ビン（-20,-18,...,+18,+20）
	const int	nOutBins	= (CFG.tempHist.nTempHistMax - CFG.tempHist.nTempHistMin) / CFG.tempHist.nTempHistBin + 1;
	// BIN/2 を内部0.5℃ビン数で表現（四捨五入境界）: (BIN/2) / THIST_RES = BIN
	// 例: BIN=2 → half_agg=2（1.0℃分）、BIN=1 → half_agg=1（0.5℃分）
	const int	half_agg	= CFG.tempHist.nTempHistBin;

	int			areaIdx[OBTAIN_AREA];
	BuildAreaOutputOrder(areaIdx, CFG.area.nAreas);		// P3-2（nOutは冒頭で算出済み）
	// 出力フォーマット（小数点以下1桁 or 2桁）-----------------------------------------------------
	CHsString	strFmt;
	if (CFG.tempHist.nTempHistNumDec == 1)		{	strFmt	= "\t%.1f";		}
	else								{	strFmt	= "\t%.2f";		}

	// 各ビン×エリアのカウントと各エリア別合計=====================================================
	// counts[ob][oi]: 各ビン×エリアのカウント（nOutBins最大=(50-(-50))/1+1=101）
	// areaTotals[oi]: エリア別合計（比率算出用）
	// Pass1でカウントと合計を同時計算し、別途33,000回ループを廃止
	uint64_t	counts[101][OBTAIN_AREA];
	uint64_t	areaTotals[OBTAIN_AREA]		= {};

	for (int ob = 0; ob < nOutBins; ob++)
	{
		const int	label	= CFG.tempHist.nTempHistMin + ob * CFG.tempHist.nTempHistBin;
		const int	bCenter	= (label - (int)TEMP_HIST_MIN) * 2;		// (label+50) / THIST_RES = (label+50)*2
		const int	bStart	= (ob == 0)            ? 0           : bCenter - half_agg;
		const int	bEnd	= (ob == nOutBins - 1) ? THIST_BINS  : bCenter + half_agg;
		for (int oi = 0; oi < nOut; oi++)
		{
			uint64_t	cnt	= 0;
			if (pHistPeriodBuf)
			{
				const uint64_t*	hist	= pHistPeriodBuf + (size_t)areaIdx[oi] * THIST_BINS;
				for (int b = bStart; b < bEnd; b++)
				{
					cnt += hist[b];
				}
			}
			else
			{
				const uint32_t*	hist	= pHistHourBuf + (size_t)areaIdx[oi] * THIST_BINS;
				for (int b = bStart; b < bEnd; b++)
				{
					cnt += (uint64_t)hist[b];
				}
			}
			counts[ob][oi]	= cnt;
			areaTotals[oi]	+= cnt;
		}
	}

	// Pass2: 行単位でローカルバッファに組み立て====================================================
	if (mode < 1)
	{
		for (int ob = 0; ob < nOutBins; ob++)
		{
			const int	label	= CFG.tempHist.nTempHistMin + ob * CFG.tempHist.nTempHistBin;
			CHsString	strTime;
			switch (nOutMode)
			{
			case 0:
				strTime.Format("\t%d\t%d\t%d\t%d",
						pDT->year, pDT->month, pDT->day, pDT->hour);
				break;
			case 1:
				strTime.Format("\t%d\t%d\t%d",
						pDT->year, pDT->month, pDT->day);
				break;
			case 2:
				strTime.Format("\t%d\t%d",
						pDT->year, pDT->month);
				break;
			}
			CTX.aTOUT[nToutIdx].Print("%s%s\t%+d", szTimeKey, strTime.GetBuffer(), label);
			for (int oi = 0; oi < nOut; oi++)
			{
				const double ratio	= (areaTotals[oi] > 0)
										? counts[ob][oi] * 100.0 / (double)areaTotals[oi] : 0.0;
				CTX.aTOUT[nToutIdx].Print(strFmt.GetBuffer(), HsRoundNoNegZero((float)ratio, CFG.tempHist.nTempHistNumDec + 1));
			}
			if (CFG.tempHist.nTempHistCntFg > 0)
			{
				for (int oi = 0; oi < nOut; oi++)
				{
					CTX.aTOUT[nToutIdx].Print("\t%llu", (unsigned long long)counts[ob][oi]);
				}
			}
			CTX.aTOUT[nToutIdx].Print("\n");
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	InitOutputTempHist
// [機能]	気温ヒストグラムファイルを初期化（ヘッダ書き込み）
// [引数]	CFG  : ConfigCore
//			RCFG : ConfigRun
//			nToutIdx	: 書込先 OutputContext.aTOUT インデックス
//			nOutMode	: 出力モード、0:時別、1:日別、2:月別、3:全体
// [戻値]	: なし
// [備考]	: 出力先: KEY_YYYY-YYYY_MM_temp_hist_*.txt
//			  行=bin(℃)×時刻、列=全域・エリア別カウント
// [作成]	2026/04/23	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static void InitOutputTempHistCore(OutputContext& CTX, const ConfigCore& CFG, const ConfigRun& RCFG, int nToutIdx, int nOutMode)
{
	// 実行チェック=================================================================================
	if (CFG.anal.nAnalAreaHist < 1)				{	return;		}
	switch (nOutMode)
	{
	case 0:		if (!HasTextOutput(CFG.tempHist.nTempHistOutHour))	{	return;		}	break;
	case 1:		if (CFG.tempHist.nTempHistOutDay < 1)				{	return;		}	break;
	case 2:		if (CFG.tempHist.nTempHistOutMth < 1)				{	return;		}	break;
	case 3:		if (CFG.tempHist.nTempHistOutAll < 1)				{	return;		}	break;
	default:														{	return;		}	break;
	}

	// 実装本体=====================================================================================
	// ヘッダ1行目設定------------------------------------------------------------------------------
	switch (nOutMode)
	{
	case 0:		CTX.aTOUT[nToutIdx].Print("Temperature Histogram hourly (bin=%d)\n", CFG.tempHist.nTempHistBin);	break;
	case 1:		CTX.aTOUT[nToutIdx].Print("Temperature Histogram daily (bin=%d)\n", CFG.tempHist.nTempHistBin);		break;
	case 2:		CTX.aTOUT[nToutIdx].Print("Temperature Histogram monthly (bin=%d)\n", CFG.tempHist.nTempHistBin);	break;
	case 3:		CTX.aTOUT[nToutIdx].Print("Temperature Histogram total (bin=%d)\n", CFG.tempHist.nTempHistBin);		break;
	}
	// ヘッダ2行目設定（カウント/比率ブロックラベル行）---------------------------------------------
	switch (nOutMode)
	{
	case 0:		CTX.aTOUT[nToutIdx].Print("\t\t\t\t");		break;
	case 1:		CTX.aTOUT[nToutIdx].Print("\t\t\t");		break;
	case 2:		CTX.aTOUT[nToutIdx].Print("\t\t");			break;
	case 3:		CTX.aTOUT[nToutIdx].Print("");				break;
	}
	CTX.aTOUT[nToutIdx].Print("\t\t比率 %%");	// bin列の次から比率ブロック
	for (int ai = 0; ai < CFG.area.nAreas; ai++)
	{
		CTX.aTOUT[nToutIdx].Print("\t");
	}
	if (CFG.tempHist.nTempHistCntFg > 0)
	{
		CTX.aTOUT[nToutIdx].Print("\tカウント");
	}
	CTX.aTOUT[nToutIdx].Print("\n");
	// ヘッダ3行目設定（時刻・bin・エリア名×2ブロック）--------------------------------------------
	switch (nOutMode)
	{
	case 0:		CTX.aTOUT[nToutIdx].Print("日時\t年\t月\t日\t時\tbin(°C)\t全域");		break;
	case 1:		CTX.aTOUT[nToutIdx].Print("日時\t年\t月\t日\tbin(°C)\t全域");			break;
	case 2:		CTX.aTOUT[nToutIdx].Print("日時\t年\t月\tbin(°C)\t全域");				break;
	case 3:		CTX.aTOUT[nToutIdx].Print("期間\tbin(°C)\t全域");						break;
	}
	for (int ai = 0; ai < CFG.area.nAreas; ai++)
	{
		CTX.aTOUT[nToutIdx].Print("\t%s", CFG.area.areaDefs[ai].szName);
	}
	if (CFG.tempHist.nTempHistCntFg > 0)
	{
		CTX.aTOUT[nToutIdx].Print("\t全域");
		for (int ai = 0; ai < CFG.area.nAreas; ai++)
		{
			CTX.aTOUT[nToutIdx].Print("\t%s", CFG.area.areaDefs[ai].szName);
		}
	}
	CTX.aTOUT[nToutIdx].Print("\n");
	// 事後処理-------------------------------------------------------------------------------------
	CTX.aTOUT[nToutIdx].Flush();
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	OutputTempHistHour
// [機能]	時別気温ヒストグラム生データを100行出力（1℃刻み）
//			FinalizeTempStatStepより前に呼ぶこと。時別領域のクリアは通常経路のFinalizeTempStatStepが担当する
// [引数]	AN		: DataAnal
//			CFG		: ConfigCore
//			dt		: 出力基準日時
//			step	: 時間ループのステップ番号（関数内でTHINNING間引き判定）
// [戻値]	: なし
// [備考]	[出力レイヤ設計思想 5-B-5/8-10対応、VER.0.4.6.171]
//			hourly レベル同期点（3者）:
//				① 本関数の TXT 出力（ビンごとのカウント、各エリア列）
//				② CTempHistHourNC のスキーマ（ビン数×エリア数）
//				③ tools/cnv_thist_nc2tsv.py --mode hourly
//			ビン定義（THIST_BINS=200/THIST_RES=0.5/TEMP_HIST_MIN=-50）は AMTCore.h と
//			Python 側の同名定数が厳密一致必須。変更時は3者連動更新。
// [作成]	2026/04/11	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void OutputTempHistHour(DataAnal& AN, const ConfigCore& CFG, const DateTime& dt, int step)
{
	OutputContext& CTX		= g_OUT;
	// 実行チェック=================================================================================
	if (CFG.anal.nAnalAreaHist < 1)													{	return;		}
	if (!HasAnyOutput(CFG.tempHist.nTempHistOutHour))								{	return;		}
	if (HasTextOutput(CFG.tempHist.nTempHistOutHour) && !AN.stats.pTHistHourBuf)	{	return;		}
	if (HasNcOutput(CFG.tempHist.nTempHistOutHour) && !AN.stats.pTempHistBuf)		{	return;		}

	// 実装本体=====================================================================================
	CHsCrono crST;
	crST.Reset();

	// ファイル出力時処理（NC:毎時、TXT:THINNING制御）===============================================
	// TXT間引き判定を関数内で実施（Phase7-B、呼出側のTHINNING判定を集約）。nThinningTPH>=1前提
	const bool	doNC	= HasNcOutput(CFG.tempHist.nTempHistOutHour);
	const bool	doTXT	= (step % CFG.tempHist.nThinningTPH == 0) && HasTextOutput(CFG.tempHist.nTempHistOutHour);

	const int       multiSub = AN.multi.SubStep();
	const bool      multiAct = AN.multi.IsActive();
	const uint32_t* pHistHourTxtSrc = (multiAct && AN.multi.pMultiTHistHourPool)
		? AN.multi.pMultiTHistHourPool + (size_t)multiSub * OBTAIN_AREA * THIST_BINS
		: AN.stats.pTHistHourBuf;

	const uint32_t* pHistHourNcSrc = (multiAct && AN.multi.pMultiTempHistPool)
		? AN.multi.pMultiTempHistPool + (size_t)multiSub * OBTAIN_AREA * TEMP_HIST_BINS
		: AN.stats.pTempHistBuf;

	// TXT 出力（bit0=TXT有効時）-------------------------------------------------------------------
	if (doTXT)
	{
		CHsString	strKey;
		strKey.Format("%04d/%02d/%02d %02d:00", dt.year, dt.month, dt.day, dt.hour);
		// doTXT==true でのみ到達するため OutputTempHistCore へは TEXT_OUT_ON 固定（Phase7-B）
		OutputTempHistCore(CTX, AN, CFG, TEXT_OUT_ON, pHistHourTxtSrc, NULL, TOUT_TEMP_HIST_HR, strKey.GetBuffer(), 0, &dt);
	}

	// NC 出力（bit1=NC有効時、0.1℃binの生ヒストグラムをTHINNINGによらず毎時保存）-----------------
	if (doNC)
	{
		CTX.ncTempHistHr.AddStep(dt.year, dt.month, dt.day, dt.hour, pHistHourNcSrc, CFG.area.nAreas);
	}

	g_TML.SetData(PROC_TM_OutputTempHistHour, crST.msec());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	OutputTempHistDay
// [機能]	日別気温ヒストグラム生データを100行出力
//			日終了時はFlushTempStatDayから呼ぶ。pTHistDayBufはHist／Stat出力後にResetTempStatDayがリセットする
// [引数]	AN	: DataAnal
//			CFG	: ConfigCore
//			dt  : 出力基準日時
// [戻値]	: なし
// [備考]	[出力レイヤ設計思想 5-B-5/8-10対応、VER.0.4.6.171]
//			daily レベルは TXT のみ。同期点②: tools/cnv_thist_nc2tsv.py --mode daily（hourly NC を日単位集約）。
//			ビン定義・集計式（日単位ヒストグラム合算）を Python 側と完全一致。
// [作成]	2026/04/11	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void OutputTempHistDay(DataAnal& AN, const ConfigCore& CFG, const DateTime& dt)
{
	OutputContext& CTX		= g_OUT;
	// 実行チェック=================================================================================
	if (CFG.anal.nAnalAreaHist < 1)			{	return;		}
	if (CFG.tempHist.nTempHistOutDay < 1)	{	return;		}
	if (!AN.stats.pTHistDayBuf)				{	return;		}
	// 当日の有効データなし（CONTINUOUS途中開始の前日など）は日付行ごと出力しない（P3-7、レビュー6-8）
	// 全域行（[AREA_DEF_MAX]）は全陸地を含むため、その合計0 ⇔ 当日データなし
	{
		const uint64_t*	pAllRow	= AN.stats.pTHistDayBuf + (size_t)AREA_DEF_MAX * THIST_BINS;
		uint64_t		nTotal	= 0;
		for (int b = 0; b < THIST_BINS; b++)
		{
			nTotal += pAllRow[b];
		}
		if (nTotal == 0)
		{
			return;
		}
	}

	// 実装本体=====================================================================================
	CHsCrono crST;
	crST.Reset();
	CHsString	strKey;

	strKey.Format("%04d/%02d/%02d",
			dt.year, dt.month, dt.day);
	OutputTempHistCore(CTX, AN, CFG, 0, NULL, AN.stats.pTHistDayBuf, TOUT_TEMP_HIST_DAY, strKey.GetBuffer(), 1, &dt);
	g_TML.SetData(PROC_TM_OutputTempHistDay, crST.msec());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	OutputTempHistMth
// [機能]	月別気温ヒストグラム生データを100行出力
//			月終了時はFlushMonthTemperatureから呼ぶ。pTHistMthBufはHist／Stat出力後にResetTempStatMonthがリセットする
// [引数]	AN	: DataAnal
//			CFG	: ConfigCore
//			dt  : 出力基準日時
// [戻値]	: なし
// [備考]	[出力レイヤ設計思想 5-B-5/8-10対応、VER.0.4.6.171]
//			monthly レベルは TXT のみ。同期点②: tools/cnv_thist_nc2tsv.py --mode monthly（月単位集約）。
//			ビン定義・集計式を Python 側と完全一致。
// [作成]	2026/04/11	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void OutputTempHistMth(DataAnal& AN, const ConfigCore& CFG, const DateTime& dt)
{
	OutputContext& CTX		= g_OUT;
	// 実行チェック=================================================================================
	if (CFG.anal.nAnalAreaHist < 1)			{	return;		}
	if (CFG.tempHist.nTempHistOutMth < 1)	{	return;		}
	if (!AN.stats.pTHistMthBuf)				{	return;		}

	// 実装本体=====================================================================================
	CHsCrono crST;
	crST.Reset();
	CHsString	strKey;

	strKey.Format("%04d/%02d", dt.year, dt.month);
	OutputTempHistCore(CTX, AN, CFG, 0, NULL, AN.stats.pTHistMthBuf, TOUT_TEMP_HIST_MTH, strKey.GetBuffer(), 2, &dt);
	g_TML.SetData(PROC_TM_OutputTempHistMth, crST.msec());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	OutputTempHistAll
// [機能]	全期間気温ヒストグラム生データを100行出力
// [引数]	AN  : DataAnal
//			CFG  : ConfigCore
//			RCFG : ConfigRun
// [備考]	OutputTempStatAll（走行完了時に1回）より前に呼ぶこと
//			[出力レイヤ設計思想 5-B-5/8-10対応、VER.0.4.6.171]
//			all レベルは TXT のみ。同期点②: tools/cnv_thist_nc2tsv.py --mode total。
//			ビン定義・集計式を Python 側と完全一致。
// [作成]	2026/04/11	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void OutputTempHistAll(DataAnal& AN, const ConfigCore& CFG, const ConfigRun& RCFG)
{
	OutputContext& CTX		= g_OUT;
	// 実行チェック=================================================================================
	if (CFG.anal.nAnalAreaHist < 1)			{	return;		}
	if (CFG.tempHist.nTempHistOutAll < 1)	{	return;		}
	if (!AN.stats.pTHistAllBuf)				{	return;		}

	// 実装本体=====================================================================================
	CHsCrono crST;
	crST.Reset();

	CHsString strKey	= GetTotalPeriodLabel(RCFG);
	OutputTempHistCore(CTX, AN, CFG, 0, NULL, AN.stats.pTHistAllBuf, TOUT_TEMP_HIST_ALL, strKey.GetBuffer(), 3, NULL);
	g_TML.SetData(PROC_TM_OutputTempHistAll, crST.msec());
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	FlushAllTempStat
// [機能]	走行完了時に全期間気温ヒストグラム・統計を出力する集約Flush（VER.0.4.6.174、8-9対応）
// [引数]	AN   : DataAnal
//			CFG  : ConfigCore
//			RCFG : ConfigRun
// [戻値]	なし
// [備考]	全期間Hist→Statの既存出力順を維持する。両出力関数は全期間累積をリセットしない
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
void FlushAllTempStat(DataAnal& AN, const ConfigCore& CFG, const ConfigRun& RCFG)
{
	OutputTempHistAll(AN, CFG, RCFG);	// Hist→Statの既存出力順を維持する
	OutputTempStatAll(AN, CFG, RCFG);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	FlushRunFinalOutputs
// [機能]	走行完了時の全期間出力と最終flushを実行する
// [引数]	AN   : DataAnal
//			CFG  : ConfigCore
//			RCFG : ConfigRun
// [戻値]	0:段階4対象NetCDFのflush成功、-1:一つ以上失敗
// [備考]	FlushAllTempStat 後に FlushAllTextOut を必ず実行し、RunContinuous/RunMultiYear の終了順序を統一する。
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int FlushRunFinalOutputs(DataAnal& AN, const ConfigCore& CFG, const ConfigRun& RCFG)
{
	FlushAllTempStat(AN, CFG, RCFG);
	return FlushAllTextOut();
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的	:	End of Output.cpp
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
