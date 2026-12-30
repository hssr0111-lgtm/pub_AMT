#pragma once
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	装置		:	汎用データロガーデータリーダー
//	ファイル名	:	TMD.h
//	目的		:	データファイル構造
//	作成		:	2026/03/24	渡辺　裕朗
//=====================================================================================================================
//	修正		:
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#include "HsCommon.h"
#include "Nifsq8.h"

//---------------------------------------------------------------------------------------------------------------------
//	目的:	定数の定義
//---------------------------------------------------------------------------------------------------------------------
#define	MAGIC_NC_TYPE0	"TMD_MK0"
#define	MAGIC_NC_TYPE1	"TMD_MK1"

//---------------------------------------------------------------------------------------------------------------------
// [機能]	定数の定義
//---------------------------------------------------------------------------------------------------------------------
//---------------------------------------------------------------------------------------------------------------------
// [機能]	データタイプの定数の定義
//			HSS_TMD_HEADER.cSmpRateTypeで使用される
//---------------------------------------------------------------------------------------------------------------------
#ifndef	TMD_TIME_NSEC
	#define		TMD_TIME_NSEC				0			//	nsec.
	#define		TMD_TIME_USEC				1			//	usec.
	#define		TMD_TIME_MSEC				2			//	msec.
	#define		TMD_TIME_SEC				3			//	sec.
	#define		TMD_TIME_MIN				4			//	min.
	#define		TMD_TIME_HOUR				5			//	hour
	#define		TMD_TIME_DAY				6			//	day
	#define		TMD_TIME_WEEK				7			//	week
#endif	//	TMD_TIME_NSEC
//---------------------------------------------------------------------------------------------------------------------

//---------------------------------------------------------------------------------------------------------------------
// [機能]	データタイプの定数の定義
//			HSS_TMD_DATAINFO.cDataTypeで使用される
//---------------------------------------------------------------------------------------------------------------------
#ifndef	TMD_TYPE_U16
	#define		TMD_TYPE_U16				0			//	unsigned short
	#define		TMD_TYPE_S16				1			//	short
	#define		TMD_TYPE_U32				2			//	unsigned long
	#define		TMD_TYPE_S32				3			//	long
	#define		TMD_TYPE_U8					4			//	unsigned char
	#define		TMD_TYPE_S8					5			//	char
	#define		TMD_TYPE_R32				6			//	float
	#define		TMD_TYPE_R64				7			//	double
	#define		TMD_TYPE_B8					10			//	8bit BIT
	#define		TMD_TYPE_B16				11			//	16bit BIT
	#define		TMD_TYPE_B32				12			//	32bit BIT
	#define		TMD_TYPE_TIME				13			//	time_t(long)
	#define		TMD_TYPE_TIME2				14			//	EXCELシリアル値(double)、1900年1月1日を「1」
#endif	//	TMD_TYPE_U16
//---------------------------------------------------------------------------------------------------------------------

//---------------------------------------------------------------------------------------------------------------------
//	目的:	構造体の定義
//---------------------------------------------------------------------------------------------------------------------
//---------------------------------------------------------------------------------------------------------------------
// [機能]	構造体の定義
// [備考]
//			TMD_HEADER.szMagicが"TMD_MK1\0"の場合
//			TMD_HEADER + HSS_TMD_DATAINFO * TMD_HEADER.dwChNum がヘッダとなり
//			データはその後、1ステップずつアラインメント調整なしで格納される
//			データは、各時系列ごとの線順次
//				[1,2...n CH]
//				[1,2...n CH]
//					：
//					：
//				[1,2...n CH]
//			注意)	以下のデータは全てIntel形式(Little Endian)である
//					文字列はSHIFT JISを前提としている(可能であればSHIFT JIS依存を避けることが望ましい)
//					構造体のアラインメントは1byteである
//					設定しない部分は0で埋めること
//					使用前に0で初期化し、必要項目を設定すること
//---------------------------------------------------------------------------------------------------------------------
#pragma pack(1)
//---------------------------------------------------------------------------------------------------------------------
// [機能]	HSS_TMD_HEADER 構造体の宣言
//				連続計測データのヘッダ基本情報
//			注意)	以下のデータは全てIntel形式(Little Endian)である
//					この構造体のアラインメントは1byteである
//					設定しない部分は0で埋めること
//					使用前に0で初期化し、必要項目を設定すること
///---------------------------------------------------------------------------------------------------------------------
typedef struct {
	char			szMagic[8];					//	1:	マジックナンバー("TMD_MK1\0")
	int32_t			nType;						//	2:	データ形式	0:非圧縮	1:NIFSQ8
												//			読み込み用プラグインはこの数値が0の形式でデータを返す
	float			fSmpRate;					//	3:	サンプリングレート 単位はcSmpRateType
	int8_t			cSmpRateType;				//	4:	サンプリングレート単位	0:nsec.	1:μsec	2:msec.	3:sec	4:min	5:hour	6:day
												//			通常は3(sec)
												//			3(sec)の場合、fSmpRateはHzになる
												//		fSmpRateとcSmpRateTypeの関係
												//			2秒毎の計測の場合
												//				cSmpRateType=3の場合、fSmpRate=0.5F
												//				cSmpRateType=4の場合、fSmpRate=30.0F
												//				cSmpRateType=5の場合、fSmpRate=3600.0F
												//			0.1秒毎の計測の場合
												//				cSmpRateType=2の場合、fSmpRate=0.01F
												//				cSmpRateType=3の場合、fSmpRate=10.0F
	uint32_t		dwChNum;					//	5:	1ステップ中のデータ数
												//		HSS_TMD_HEADER構造体以降に格納されるHSS_TMD_DATAINFO構造体の数
	uint32_t		dwStepNum;					//	6:	収録データ数
												//		nTypeが0の場合（非圧縮）は0でも良い
												//		その場合は読み込み時にファイルサイズから仮のステップ数を算出する
	uint32_t		dwStepSize;					//	7:	1ステップのデータサイズ　byte
												//				この数字は各チャンネルのHSS_TMD_DATAINFO.cDataTypeで表されるデータサイズ
												//				の総和になる
												//				nTypeが1の場合(NIFSQ8圧縮)、データが2byte単位で扱われるため、パッキングに
												//				気をつけること
												//				基本的にcDataTypeが4、5、10など1データ1byteの型は推奨しない
	uint32_t		dwDataSize;					//	8:	データサイズ　byte (nTypeが0以外の場合、展開した際のデータサイズ)
												//			dwStepNumとdwDataSizeが0の場合の処理
												//				チャンネル情報以降のデータサイズによって適切に読み込むこと
												//				読み込み後にdwStepNumとdwDataSize値をセットする
	char			szTime[20];					//	9:	計測開始日時を文字列で格納する ????/??/??-??:??:??\0
												//		チャンネルに時刻情報がない場合は、この文字列かtら算出される日時を基点として
												//		各ステップの時刻を算出する
	char			szDeviceName[65];			//	10:	計測装置名文字列 64文字+\0
	char			szzComment[4][129];			//	11:	コメント文字列 128文字+\0×4
} HSS_TMD_HEADER;								//	634 byte
//---------------------------------------------------------------------------------------------------------------------

//---------------------------------------------------------------------------------------------------------------------
// [機能]	HSS_TMD_DATAINFO 構造体の宣言
//				連続計測データのチャンネル情報
//			注意)	以下のデータは全てIntel形式(Little Endian)である
//					この構造体のアラインメントは1byteである
//					設定しない部分は0で埋めること
//					使用前に0で初期化し、必要項目を設定すること
//---------------------------------------------------------------------------------------------------------------------
typedef struct {
	char			szDeviceName[33];			//	1:	計測ユニット名 32文字+\0
												//		省略可能
	char			szTagName[33];				//	2:	データ識別名 32文字+\0
												//		省略不可
												//		以下の正規表現で表される文字列
												//			[A-Za-z][0-9A-Za-z_]*
	char			szDataName[65];				//	3:	データ名 64文字+\0
	char			szUnit[17];					//	4:	単位 16文字+\0
												//		省略可能
	char			szMeasUnit[9];				//	5:	計測単位 8文字+\0
												//		省略可能
	char			szReserve1[41];				//	6:	予備		注意)常に0で埋める
	int8_t			cDataType;					//	7:	データタイプ
												//				0:unsigned short 1:short 2:unsigned long 3:long
												//				4:unsigned char 5:char 6:float 7:double
												//				10:8bit BIT 11:16bit BIT 12:32bit BIT
												//				13:UNIX TIME 14:EXCEL時刻シリアル
												//			注)	10～12の場合4～6、8～14、16の変数は無効
												//		省略不可
	float			fSlope;						//	8:	記録データからEUへの変換係数
												//		省略不可
	float			fOffset;					//	9:	記録データからEUへの変換係数
												//		省略不可
	float			fMin;						//	10:	元データのゼロ点
												//		省略不可
	float			fMax;						//	11:	元データの１００％点
												//		省略不可
	float			fZero;						//	12:	変換データの０％点
												//		省略不可
	float			fFull;						//	13:	変換データの１００％点
												//		省略不可
												//	単位変換に関して
												//		[計測データ] = [記録データ] * fSlope + fOffset   単位はszMeasUnit
												//		[最終データ] = ([計測データ] - fMin)
												//												* (fFull - fZero) / (fMax - fMin)
												//												+ fZero   単位はszUnit
												//		[計測データ] = [最終データ]の場合
												//			fMin = fZero、fMax = fFull とすればよい
												//		fZero、fFullはグラフ表示のスケールの初期値などに使用する場合があるので
												//		適切な値を入れることが望ましい
												//		この変換構造はADデータを可能な限り忠実に保存するために設定されている
	int8_t			cDigit;						//	14:	小数点指定(-1で小数点指定なし)
												//		省略不可
	float			fDelay;						//	15:	遅れ時間 単位はHSS_TMD_HEADER.cSmpRateTypeによる
	float			fFilter;					//	16:	入力時フィルタ [Hz]
												//		省略可能
	float			fMinLimit;					//	有効データ最小値
												//		省略可能
	float			fMaxLimit;					//	有効データ最大値
												//		省略可能
	char			szReserve2[20];				//	予備		注意)常に0で埋める
} HSS_TMD_DATAINFO;								//	260 byte
//---------------------------------------------------------------------------------------------------------------------
#pragma pack()


//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CHsTMD
// [機能]	CHsTMDクラス定義、TMDハンドリング簡易版
// [引数]	なし
// [戻値]	なし
// [備考]	なし
// [作成]	2026/03/24	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
class CHsTMD
{
public:
	CHsTMD()
		{
			memset(&HDR, 0, sizeof(HDR));
			memcpy((void*)HDR.szMagic, (void*)MAGIC_NC_TYPE1, 7);
			HDR.fSmpRate		= 1.0f;
			HDR.cSmpRateType	= 3;		// 秒
			CurPos				= 0;
			LstSteps			= 0;
			FlushCount			= 0;
		}
	~CHsTMD() = default;
	const char*	GetMessage()							{ return sMessage.GetBuffer();	}
	void		SetFilename(const char* filename)
	{
		sFileName	= filename;
		FlushCount	= 0;
		ResetCur();
	}
	const char*	GetFilename()							{ return sFileName.GetBuffer();	}
	void 		SetChannelNum(uint32_t NewCount)
		{
			HDR.dwChNum	= NewCount;
			CH.SetSize(NewCount);
			ChOffset.SetSize(NewCount);
			memset(CH.GetData(), 0, NewCount * sizeof(HSS_TMD_DATAINFO));
		}
	void		CalcChannelInfo();
	bool 		SetDataSize(uint32_t NewLen)
		{
			HDR.dwStepNum	= NewLen;
			CalcChannelInfo();
			DAT.SetSize(HDR.dwStepSize * HDR.dwStepNum);
			return (DAT.GetSize() > 0) ? true  : false;
		}
	void		ResetCur()
		{
			pPosCur	= DAT.GetData();
			CurPos	= 0;
		}
	void		IncCur()
		{
			CurPos++;
			pPosCur += HDR.dwStepSize;
		}
	void		SetData(uint32_t ch, uint32_t step, double val)		{	SetData(DAT.GetData() + HDR.dwStepSize * step, ch, val);	}
	void		SetData(uint32_t ch, double val)					{	SetData(pPosCur, ch, val);	}
	bool		Save(const char* szPathName);
	bool		Load(const char* szPathName);
	bool		Flush();
	void		PrintHeader(int nMode);
private:
	bool		WriteDataBlock(FILE* fp, uint32_t WriteSteps);
	void		SetData(uint8_t* pWR, uint32_t ch, double val);

public:
	HSS_TMD_HEADER									HDR;			// ヘッダ情報
	CHsArray<HSS_TMD_DATAINFO, HSS_TMD_DATAINFO&>	CH;				// チャンネル情報

private:
	CHsByteArray									DAT;			// データ部分
	CHsDWordArray									ChOffset;		// 各チャンネルのオフセット
	uint32_t										CurPos;			// 現在の書き込み位置
	uint32_t										LstSteps;		// 保存済のステップ数
	uint8_t*										pPosCur;		// CurPos位置のデータポインタ
	CHsString										sFileName;		// ファイル名
	CHsString										sMessage;		// メッセージ
	uint32_t										FlushCount;		// Flush実行回数
};

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CHsTMD::SetData
// [機能]	ステップ位置のデータポインタとチャンネルを渡しデータを設定する
// [引数]	なし
// [戻値]	なし
// [備考]	BITデータには使用できない
// [作成]	2026/03/24	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline void CHsTMD::SetData(uint8_t* pWR, uint32_t ch, double val)
{
	pWR += ChOffset[ch];
	double	wrVal	= val;
	switch(CH[ch].cDataType)
	{
	case TMD_TYPE_U16:		wrVal	= HsClip(((val - CH[ch].fOffset) / CH[ch].fSlope), 0,			UINT16_MAX);	break;
	case TMD_TYPE_S16:		wrVal	= HsClip(((val - CH[ch].fOffset) / CH[ch].fSlope), INT16_MIN,	INT16_MAX);		break;
	case TMD_TYPE_U32:		wrVal	= HsClip(((val - CH[ch].fOffset) / CH[ch].fSlope), 0, 			UINT32_MAX);	break;
	case TMD_TYPE_S32:		wrVal	= HsClip(((val - CH[ch].fOffset) / CH[ch].fSlope), INT32_MIN,	INT32_MAX);		break;
	case TMD_TYPE_U8:		wrVal	= HsClip(((val - CH[ch].fOffset) / CH[ch].fSlope), 0, 			UINT8_MAX);		break;
	case TMD_TYPE_S8:		wrVal	= HsClip(((val - CH[ch].fOffset) / CH[ch].fSlope), INT8_MIN,	INT8_MAX);		break;
	case TMD_TYPE_R32:		wrVal	= ((val - CH[ch].fOffset) / CH[ch].fSlope);										break;
	case TMD_TYPE_R64:		wrVal	= ((val - CH[ch].fOffset) / CH[ch].fSlope);										break;
	}
	switch(CH[ch].cDataType)
	{
	case TMD_TYPE_U16:		*(uint16_t*)pWR		= (uint16_t)wrVal;	break;
	case TMD_TYPE_S16:		*(int16_t*)pWR		= (int16_t)wrVal;	break;
	case TMD_TYPE_U32:		*(uint32_t*)pWR		= (uint32_t)wrVal;	break;
	case TMD_TYPE_S32:		*(int32_t*)pWR		= (int32_t)wrVal;	break;
	case TMD_TYPE_U8:		*(uint8_t*)pWR		= (uint8_t)wrVal;	break;
	case TMD_TYPE_S8:		*(int8_t*)pWR		= (int8_t)wrVal;	break;
	case TMD_TYPE_R32:		*(float*)pWR		= (float)wrVal;		break;
	case TMD_TYPE_R64:		*(double*)pWR		= wrVal;			break;
	case TMD_TYPE_TIME:		*(time_t*)pWR		= (time_t)val;		break;
	case TMD_TYPE_TIME2:	*(double*)pWR		= val;				break;
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CHsTMD::CalcChannelInfo
// [機能]	設定されているチャンネル情報からdwStepSize、ChOffsetを計算する
// [引数]	なし
// [戻値]	なし
// [備考]	なし
// [作成]	2026/03/24	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline void CHsTMD::CalcChannelInfo()
{
	uint32_t	dwStepSize	= 0;
	uint32_t	nPreOffset	= 0;
	uint32_t	nDtSize;
	int			nBitCount	= 0;

	for (int i=0; i<CH.GetSize(); i++)
	{
		// 型毎のサイズ-----------------------------------------------------------------------------
		nDtSize	= 0;
		switch(CH[i].cDataType)
		{
		case TMD_TYPE_U16:		nDtSize = 2;	break;
		case TMD_TYPE_S16:		nDtSize = 2;	break;
		case TMD_TYPE_U32:		nDtSize = 4;	break;
		case TMD_TYPE_S32:		nDtSize = 4;	break;
		case TMD_TYPE_U8:		nDtSize = 1;	break;
		case TMD_TYPE_S8:		nDtSize = 1;	break;
		case TMD_TYPE_R32:		nDtSize = 4;	break;
		case TMD_TYPE_R64:		nDtSize = 8;	break;
		case TMD_TYPE_B8:		nDtSize = 1;	break;
		case TMD_TYPE_B16:		nDtSize = 2;	break;
		case TMD_TYPE_B32:		nDtSize = 4;	break;
		case TMD_TYPE_TIME:		nDtSize = 4;	break;
		case TMD_TYPE_TIME2:	nDtSize = 8;	break;
		}
		// BITデータの場合--------------------------------------------------------------------------
		if (CH[i].cDataType == TMD_TYPE_B8 || CH[i].cDataType == TMD_TYPE_B16 || CH[i].cDataType == TMD_TYPE_B32)
		{
			int		nBitSize;
			switch(CH[i].cDataType)
			{
			case TMD_TYPE_B8:		nBitSize = 8;	break;
			case TMD_TYPE_B16:		nBitSize = 16;	break;
			case TMD_TYPE_B32:		nBitSize = 32;	break;
			}
			nBitCount++;
			if (nBitCount<nBitSize)
			{
				if (i==1)
				{
					ChOffset[i]		= nPreOffset;
					nPreOffset		+= nDtSize;
					dwStepSize		+= nDtSize;
				}
				else
				{
					ChOffset[i]	= nPreOffset;
				}
			}
			else
			{
				nBitCount	= 0;
				ChOffset[i]	= nPreOffset;
			}
		}
		// その他の場合-----------------------------------------------------------------------------
		else
		{
			ChOffset[i]		= nPreOffset;
			nPreOffset		+= nDtSize;
			dwStepSize		+= nDtSize;
		}
	}
	HDR.dwStepSize	= dwStepSize;
	HDR.dwDataSize	= HDR.dwStepSize * HDR.dwStepNum;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CHsTMD::PrintHeader
// [機能]	ヘッダ情報を標準出力に出力する
// [引数]	nMode	: 出力モード、0:ファイルヘッダのみ、1:チャンネル情報含む
// [戻値]	なし
// [備考]	なし
// [作成]	2026/03/24	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline void CHsTMD::PrintHeader(int nMode)
{
	char	szBuf1[129], szBuf2[129], szBuf3[129], szBuf4[129], szBuf5[129];

	printf("%s,%d\t%d\t%d\t%d\t%s\t%f\t%d\n",
			HDR.szMagic,
			HDR.dwChNum,
			HDR.dwStepNum,
			HDR.dwStepSize,
			HDR.dwDataSize,
			HDR.szTime,
			HDR.fSmpRate,
			HDR.cSmpRateType
		);
	printf("%s\n%s\n%s\n%s\n%s\n",
			CHsConv::SjisToUtf8(HDR.szDeviceName, szBuf1, 129),
			CHsConv::SjisToUtf8(HDR.szzComment[0], szBuf2, 129),
			CHsConv::SjisToUtf8(HDR.szzComment[1], szBuf3, 129),
			CHsConv::SjisToUtf8(HDR.szzComment[2], szBuf4, 129),
			CHsConv::SjisToUtf8(HDR.szzComment[3], szBuf5, 129)
		);
	if (nMode>0)
	{
		for (int i=0; i<HDR.dwChNum; i++)
		{
			printf("%d\t%s\t%s\t%s\t%d\t%f\t%f\n",
					i,
					CH[i].szTagName,
					CHsConv::SjisToUtf8(CH[i].szDataName, szBuf1, 129),
					CHsConv::SjisToUtf8(CH[i].szUnit, szBuf2, 129),
					CH[i].cDataType,
					CH[i].fSlope,
					CH[i].fOffset
				);
		}
	}
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CHsTMD::Load
// [機能]	TMDファイルを読込
// [引数]	szPathName	: 読込ファイル名
// [戻値]	0:正常、-1:異常
// [備考]	なし
// [作成]	2026/03/24	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool CHsTMD::Load(const char* szPathName)
{
	FILE*	fp = fopen(szPathName, "rb");
	if (!fp)
	{
		sMessage	= "Open Failed for Read\n";
		return false;
	}
	fseek(fp, 0, SEEK_END);
	uint32_t	sizeFile = ftell(fp);
	fseek(fp, 0, SEEK_SET);
	// ヘッダ部分読込===============================================================================
	fread(&(HDR), sizeof(HDR), 1, fp);
	if (memcmp((void*)HDR.szMagic, (void*)MAGIC_NC_TYPE0, 7) != 0 &&
		memcmp((void*)HDR.szMagic, (void*)MAGIC_NC_TYPE1, 7) != 0)
	{
		fclose(fp);
		sMessage	= "Incorrect Format(LoadTMD)\n";
		return false;
	}
	// チャンネルヘッダ部分読込=====================================================================
	SetChannelNum(HDR.dwChNum);
	HDR.dwDataSize	= HDR.dwStepSize * HDR.dwStepNum;
	fread(CH.GetData(), HDR.dwChNum * sizeof(HSS_TMD_DATAINFO), 1, fp);

	// データ部分読込===============================================================================
	DAT.SetSize(HDR.dwStepSize * (HDR.dwStepNum + 1));
	// 無圧縮---------------------------------------------------------------------------------------
	if (HDR.nType == 0)
	{
		fread(DAT.GetData(), HDR.dwDataSize, 1, fp);
	}
	// 圧縮-----------------------------------------------------------------------------------------
	else
	{
		CNifsq8	ns;
		ns.SetDataBuffer((u16*)DAT.GetData(), HDR.dwStepSize * (HDR.dwStepNum + 1));
		ns.SetIoBufferSize(sizeFile);
		ns.SetChannels((u16)HDR.dwDataSize / 2);
		ns.Init();
		ns.SetIFD(fp);
		if (ns.DecompressInit()!=0)
		{
			fclose(fp);
			sMessage	= "DecompressInit Failed\n";
			return false;
		}
		if (ns.Decompress() != 0)
		{
			fclose(fp);
			sMessage	= "Decompress Failed\n";
			return false;
		}
		if (!ns.IsDecompressEnd())
		{
			fclose(fp);
			sMessage.Format("Decompress not End : %u\n", (unsigned int)ns.GetSamples());
			return false;
		}
		ns.DecompressEnd();
		ns.End();
	}

	// データ読込後処理=============================================================================
	CalcChannelInfo();

	// 事後処理=====================================================================================
	fclose(fp);
	sMessage.Format("Loaded TMD(%dx%d %d -> %d)", HDR.dwChNum, HDR.dwStepNum,HDR.dwStepSize,HDR.dwDataSize);
	return true;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CHsTMD::WriteDataBlock
// [機能]	TMDファイルで保存
// [引数]	fp	:書き込みポインタ
// [戻値]	0:正常、-1:異常
// [備考]	なし
// [作成]	2026/03/24	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool CHsTMD::WriteDataBlock(FILE* fp, uint32_t WriteSteps)
{
	// 保存ステップ数===============================================================================
	if (WriteSteps == 0 || WriteSteps > HDR.dwStepNum)
	{
		WriteSteps	= HDR.dwStepNum;
	}
	// 無圧縮=======================================================================================
	if (HDR.nType == 0)
	{
		sMessage	= "Write Data Block NonCompressed\n";
		fwrite(DAT.GetData(), HDR.dwStepSize * WriteSteps, 1, fp);
	}
	// 圧縮=========================================================================================
	else
	{
		CNifsq8 ns;
		// IOバッファは余裕を持って dwDataSize 分確保
		ns.SetIoBufferSize(HDR.dwDataSize);
		// チャンネル数は 16bit(2byte) 単位の個数を指定
		ns.SetChannels((u16)(HDR.dwStepSize / 2));
		ns.SetDataBuffer((u16*)DAT.GetData(), HDR.dwStepSize * WriteSteps / 2);
		ns.SetSamples(WriteSteps);
		ns.Init();
		ns.SetOFD(fp);

		if (ns.CompressInit() != 0)
		{
			fclose(fp);
			sMessage	= "CompressInit Failed\n";
			return false;
		}
		// 全ステップを一括圧縮
		if (ns.Compress((u16*)DAT.GetData(), WriteSteps) != 0)
		{
			fclose(fp);
			sMessage	= "Compress Failed\n";
			return false;
		}
		ns.CompressEnd();
		ns.End();
	}
	return true;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CHsTMD::Save
// [機能]	TMDファイルで保存
// [引数]	szPathName	: 保存ファイル名
// [戻値]	0:正常、-1:異常
// [備考]	なし
// [作成]	2026/03/24	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool CHsTMD::Save(const char* szPathName)
{
	// データ保存===================================================================================
	FILE*	fp = fopen(szPathName, "wb");
	if (!fp)
	{
		sMessage	= "Open Failed for Write\n";
		return false;
	}
//	setvbuf(fp, NULL, _IOFBF, 8 * 1024 * 1024);  // 8MB バッファ

	// ヘッダ部分書込-------------------------------------------------------------------------------
	fwrite(&(HDR), sizeof(HDR), 1, fp);
	// チャンネルヘッダ部分書込---------------------------------------------------------------------
	fwrite(CH.GetData(), HDR.dwChNum * sizeof(HSS_TMD_DATAINFO), 1, fp);

	// データ部分書込-------------------------------------------------------------------------------
	if (!WriteDataBlock(fp, HDR.dwStepNum))
	{
		fclose(fp);
		return false;
	}

	// 事後処理=====================================================================================
	fclose(fp);
	sMessage.Format("Saved TMD(%dx%d %d,%d)", HDR.dwChNum, HDR.dwStepNum,HDR.dwStepSize,HDR.nType);
	return true;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CHsTMD::Flush
// [機能]	現在の書き込み位置までのデータをFlushする
// [引数]	なし
// [戻値]	なし
// [備考]	なし
// [作成]	2026/03/24	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool CHsTMD::Flush()
{
	FILE*	fp;

	// 事前設定確認=================================================================================
	// ファイル名設定なし---------------------------------------------------------------------------
	if (sFileName.IsEmpty())
	{
		sMessage	= "FileName is not set\n";
		return false;
	}
	// フラッシュ不要-------------------------------------------------------------------------------
	if (CurPos<1)
	{
		sMessage	= "Not Exist New Data\n";
		return true;
	}
	// 最初は新規作成===============================================================================
	if (FlushCount < 1)
	{
		fp	= fopen(sFileName, "wb");
		if (!fp)
		{
			sMessage	= "Create File Failed\n";
			return false;
		}
		// ヘッダ部分書込---------------------------------------------------------------------------
		fwrite(&(HDR), sizeof(HDR), 1, fp);
		// チャンネルヘッダ部分書込-----------------------------------------------------------------
		fwrite(CH.GetData(), HDR.dwChNum * sizeof(HSS_TMD_DATAINFO), 1, fp);
		fclose(fp);
	}
	// ファイル存在確認（途中で誤って消した場合の対処）=============================================
	else
	{
		fp = fopen(sFileName, "rb");
		if (!fp)
		{
			fp	= fopen(sFileName, "wb");
			if (!fp)
			{
				sMessage	= "Create File Failed\n";
				return false;
			}
			// ヘッダ部分書込---------------------------------------------------------------------------
			fwrite(&(HDR), sizeof(HDR), 1, fp);
			// チャンネルヘッダ部分書込-----------------------------------------------------------------
			fwrite(CH.GetData(), HDR.dwChNum * sizeof(HSS_TMD_DATAINFO), 1, fp);
			fclose(fp);
		}
		else
		{
			fclose(fp);
		}
	}
	// ヘッダ情報の退避=============================================================================
    uint32_t savedStepNum	= HDR.dwStepNum;   // 元の予定総数を退避
    uint32_t savedDataSize	= HDR.dwDataSize;
	// 実際の書込処理===============================================================================
	fp = fopen(sFileName, "rb+");
	if (!fp)
	{
		sMessage	= "Open Failed for Write\n";
		return false;
	}
	setvbuf(fp, NULL, _IOFBF, 8 * 1024 * 1024);  // 8MB バッファ

	// データ部分書込===============================================================================
	fseek(fp, 0, SEEK_END);
	if (!WriteDataBlock(fp, CurPos))
	{
		fclose(fp);
		return false;
	}
	// ヘッダ情報を更新（累積ステップ数を計算して先頭を書き換え）==================================
    LstSteps += CurPos;

    HDR.dwStepNum	= LstSteps;                // 現在までに書き込んだ実数
    HDR.dwDataSize	= HDR.dwStepSize * LstSteps;

    fseek(fp, 0, SEEK_SET);                  // ファイル先頭へ
    fwrite(&HDR, sizeof(HDR), 1, fp);        // ヘッダのみ上書き

    // 状態を戻す=================================================================================
    HDR.dwStepNum	= savedStepNum;
    HDR.dwDataSize	= savedDataSize;

	// 事後処理=====================================================================================
	FlushCount++;
	ResetCur();
	fclose(fp);
	sMessage.Format("Flushed TMD:%d", FlushCount);
	return true;
}
