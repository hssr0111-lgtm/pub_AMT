#pragma once
//---------------------------------------------------------------------------------------------------------------------
//	装置		:	データ圧縮ライブラリ(ＮＩＦＳＱ)
//	ファイル名	:	Nifsq8.h
//	目的		:	NIFSqを利用した圧縮操作用クラス
//	変更		:	渡辺　裕朗
//	オリジナル
//		NIFSqueeze Library 2.02:
//		a fast, delayless data compression library for multichannel 16-bit signals.
//		This is free software.	Feel free to modify/redistribute it.
//		Copyright (c) 1997-1998 Haruhiko Okumura <okumura@matsusaka-u.ac.jp>
//		Matsusaka University, 1846 Kubo-cho, Matsusaka, 515-8511 Japan
//		Phone: +81-598-29-1122	Fax: +81-598-29-1014
//---------------------------------------------------------------------------------------------------------------------
#include "HsCommon.h"

//---------------------------------------------------------------------------------------------------------------------
//	目的:	定数宣言
//---------------------------------------------------------------------------------------------------------------------
#ifndef	s32
	typedef int32_t 			s32; 			//	signed 32-bit integer（longはLinuxで64bitになるため使わない）
#endif	//	s32
#ifndef	u32
	typedef uint32_t			u32; 			//	unsigned 32-bit integer
#endif	//	u32
#ifndef	s16
	typedef short 				s16; 			//	signed 16-bit integer
#endif	//	s16
#ifndef	u16
	typedef unsigned short		u16; 			//	unsigned 16-bit integer
#endif	//	u16

#ifndef	NIFSQ8_HISTLEN
	#define NIFSQ8_HISTLEN 		16				//	history buffer length
#endif	//	u16

//---------------------------------------------------------------------------------------------------------------------
//	目的:	CNifsq8 クラスの宣言
//---------------------------------------------------------------------------------------------------------------------
class CNifsq8
{
public:
	CNifsq8();
	virtual ~CNifsq8();

	enum { UNINITIALIZED, INITIALIZED, COMPRESS_INITIALIZED, DECOMPRESS_INITIALIZED, DECOMPRESS_END } m_Stat;
protected:
	char*		m_pBufTop;
	int			m_iSwapIO;							//	wrong byte order
	u32			m_dwIoBufMaxSize;					//	Allocate Size of m_pwIoBuf
	u32			m_dwIoBufSize;						//	used size of m_pwIoBuf
	u32			m_dwIoBufPtr;						//	position in m_pwIoBuf
	int			m_iBitCnt; 							//	number of bits in m_dwBitBuf
	u32			m_dwBitBuf; 						//	bit buffer
	u32			m_dwPos;								//	position
//	ここから下はm_pBufTopに確保されたメモリ内に確保される
	u16*		m_pwIoBuf; 							//	buffer for compressed I/O
	u32*		m_pdwSum1;							//	sums of absolute diffs
	u32*		m_pdwSum2;
	u32*		m_pdwSum3;
	u16*		m_pwPrevData;						//	previous data
	u16*		m_pwzDiff1[NIFSQ8_HISTLEN];			//	abs diffs
	u16*		m_pwzDiff2[NIFSQ8_HISTLEN];
	u16*		m_pwzDiff3[NIFSQ8_HISTLEN];
	s16*		m_pwPrevDiff1;						//	previous diffs
	s16*		m_pwPrevDiff2;
	char*		m_pcPrevTree;						//	previous tree
//	ここまではm_pBufTopに確保されたメモリ内に確保される
	u16			m_wMethod; 							//	see below
	u16			m_wMaxChannels;						//	max number of m_wChannels
	u16			m_wChannels; 						//	number of m_wChannels
	u16*		m_pwDataBuf; 						//	data buffer
	u32			m_dwDataBufSize; 					//	size of data buffer (bytes)
	u32			m_dwNSamp;							//	number of samples in m_pwDataBuf
	FILE*		m_iIFD;								//	input file descriptor
	FILE*		m_iOFD;								//	output file descriptor
	CHsString	m_strMessage;						//	Error Message
protected:
	unsigned char code[32][16];
	unsigned char table[32][256];
public:
	void	SetIoBufferSize(u32 size)				{	if(m_Stat==UNINITIALIZED) m_dwIoBufMaxSize = size;	}
	u16		GetMethod()								{	return m_wMethod;	}
	void	SetMaxChannels(u16 ch)					{	if(m_Stat==UNINITIALIZED) m_wMaxChannels	= ch;		}
	u16		GetMaxChannels()						{	return m_wMaxChannels;	}
	void	SetChannels(u16 ch)						{	m_wChannels	= ch;		}
	u16		GetChannels()							{	return m_wChannels;	}
	void	SetDataBuffer(u16* pData, u32 dwSize)	{	m_pwDataBuf = pData; m_dwDataBufSize = dwSize;	}
	void	SetIFD(FILE* ifd)						{	m_iIFD = ifd;	}
	void	SetOFD(FILE* ofd)						{	m_iOFD = ofd;	}
	void	SetSamples(u32 num)						{	m_dwNSamp = num;	}
	u32		GetSamples()							{	return m_dwNSamp;	}
	bool	IsDecompressEnd() const					{	return m_Stat == DECOMPRESS_END; }
public:
	virtual	int	Read(void* buffer, u32 size);
	virtual	int	Write(const void* buffer, u32 size);
	int		Init();
	int		End();
	int		CompressInit();
	int		Compress();
	int		Compress(u16* pData, u32 num);
	int		CompressEnd();
	int		DecompressInit();
	int		Decompress();
	int		DecompressEnd();

protected:
	void	SwapByteOrder();
	int		FillIoBuf();
	int		FlushIoBuf(const unsigned iobufptr);
	int		MakeTable();
	int		BitLen(s16 d);

};
//---------------------------------------------------------------------------------------------------------------------
