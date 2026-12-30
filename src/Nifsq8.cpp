//---------------------------------------------------------------------------------------------------------------------
//	���u				:	�f�[�^���k���C�u����(�m�h�e�r�p)
//	�t�@�C����	:	Nifsq8.cpp
//	�ړI				:	dummy
//	�ύX				:	�n�Ӂ@�T�N
//	�I���W�i��
//		NIFSqueeze Library 2.02:
//		a fast, delayless data compression library for multichannel 16-bit signals.
//		This is free software.	Feel free to modify/redistribute it.
//		Copyright (c) 1997-1998 Haruhiko Okumura <okumura@matsusaka-u.ac.jp>
//		Matsusaka University, 1846 Kubo-cho, Matsusaka, 515-8511 Japan
//		Phone: +81-598-29-1122	Fax: +81-598-29-1014
//---------------------------------------------------------------------------------------------------------------------
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "Nifsq8.h"

static const u16 nifsq_magic[2] ={ 0xe0e1, 0x0a00 };
static const u16 swap_nifsq_magic[2] ={ 0xe1e0, 0x000a };

#define CURRENT_METHOD  8

#define	EXPONENTIAL	1
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�ړI:	tables & miscellany
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#ifdef EXPONENTIAL

static const u32 threshold[34] ={
	(		 0UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(	 56920UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(	 93548UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(	153901UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(	247768UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(	308659UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(	406927UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(	667964UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(	832543UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(  1236934UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(  1626786UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(  1851379UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(  2491018UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(  3253572UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(  3728550UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(  4982036UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(  6491156UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(  7457385UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(  9964072UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	( 12982495UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	( 14914769UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	( 19928144UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	( 27921174UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	( 39856288UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	( 55842347UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	( 79712575UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(111684684UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(159422117UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(223225952UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(316294760UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(424777508UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(632825343UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(850842661UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	0xffffffffUL	//	sentinel
};

static const char codelentbl[32][16] ={
	{ 1,2,3,4,6,7,8,8,8,8,8,8,8,8,8,8 },
	{ 2,1,3,4,6,7,8,8,8,8,8,8,8,8,8,8 },
	{ 2,2,2,3,4,6,7,7,8,8,8,8,8,8,8,8 },
	{ 3,2,2,2,4,6,7,7,8,8,8,8,8,8,8,8 },
	{ 4,2,2,2,3,6,7,7,8,8,8,8,8,8,8,8 },
	{ 3,3,2,2,3,4,6,6,8,8,8,8,8,8,8,8 },
	{ 4,3,3,2,2,3,6,6,8,8,8,8,8,8,8,8 },
	{ 4,4,3,2,2,3,4,5,8,8,8,8,8,8,8,8 },
	{ 6,4,3,3,2,2,3,6,8,8,8,8,8,8,8,8 },
	{ 5,4,4,3,2,2,3,4,8,8,8,8,8,8,8,8 },
	{ 5,4,4,3,3,2,2,4,8,8,8,8,8,8,8,8 },
	{ 6,5,5,3,3,2,2,3,6,7,8,8,8,8,8,8 },
	{ 6,6,4,4,3,2,2,3,4,7,8,8,8,8,8,8 },
	{ 6,6,4,4,3,3,2,2,4,7,8,8,8,8,8,8 },
	{ 7,6,5,5,3,3,2,2,3,6,8,8,8,8,8,8 },
	{ 7,6,6,4,4,3,2,2,3,4,8,8,8,8,8,8 },
	{ 8,6,6,4,4,3,3,2,2,4,7,8,8,8,8,8 },
	{ 8,7,6,5,5,3,3,2,2,3,6,8,8,8,8,8 },
	{ 8,7,6,6,4,4,3,2,2,3,4,8,8,8,8,8 },
	{ 8,8,6,6,4,4,3,3,2,2,4,7,8,8,8,8 },
	{ 8,8,7,6,5,5,3,3,2,2,3,6,8,8,8,8 },
	{ 8,8,7,6,6,4,4,3,2,2,3,4,8,8,8,8 },
	{ 8,8,8,7,6,5,5,3,3,2,2,3,6,8,8,8 },
	{ 8,8,8,7,6,6,4,4,3,2,2,3,4,8,8,8 },
	{ 8,8,8,8,7,6,5,5,3,3,2,2,3,6,8,8 },
	{ 8,8,8,8,7,6,6,4,4,3,2,2,3,4,8,8 },
	{ 8,8,8,8,8,7,6,5,5,3,3,2,2,3,6,8 },
	{ 8,8,8,8,8,7,6,6,4,4,3,2,2,3,4,8 },
	{ 8,8,8,8,8,8,7,6,5,5,3,3,2,2,3,6 },
	{ 8,8,8,8,8,8,7,6,6,4,4,3,2,2,3,4 },
	{ 8,8,8,8,8,8,8,8,6,6,4,3,3,2,2,3 },
	{ 8,8,8,8,8,8,8,8,7,7,6,4,3,2,2,2 },
};

#else	//	EXPONENTIAL

static const u32 threshold[34] ={
	(		 0UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(	 38586UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(	 72466UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(	 97792UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(	129779UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(	151924UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(	231082UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(	273613UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(	413319UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(	467414UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(	568279UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(	781447UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(	944854UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(  1273231UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(  1797242UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(  2553170UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(  3604112UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(  5118826UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(  7217784UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	( 10250072UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	( 14445092UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	( 20512534UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	( 28899692UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	( 41037441UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	( 57808882UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	( 82087246UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(115627259UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(164186854UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(231264010UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(328385723UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(462150893UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(611441397UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	(842367377UL + (65536UL / NIFSQ8_HISTLEN - 1)) / (65536UL / NIFSQ8_HISTLEN),
	0xffffffffUL	//	sentinel
};

static const char codelentbl[32][16] ={
	{ 1,2,3,4,7,7,7,7,8,8,8,8,8,8,8,8 },
	{ 2,1,3,4,6,7,8,8,8,8,8,8,8,8,8,8 },
	{ 3,1,2,4,6,7,8,8,8,8,8,8,8,8,8,8 },
	{ 3,2,1,4,6,7,8,8,8,8,8,8,8,8,8,8 },
	{ 4,2,1,3,6,7,8,8,8,8,8,8,8,8,8,8 },
	{ 3,2,2,2,4,6,7,7,8,8,8,8,8,8,8,8 },
	{ 4,2,2,2,3,6,7,7,8,8,8,8,8,8,8,8 },
	{ 4,3,2,2,2,6,7,7,8,8,8,8,8,8,8,8 },
	{ 4,4,2,2,2,4,6,6,8,8,8,8,8,8,8,8 },
	{ 4,3,3,2,2,3,6,6,8,8,8,8,8,8,8,8 },
	{ 6,4,3,2,2,2,7,7,8,8,8,8,8,8,8,8 },
	{ 6,4,4,2,2,2,4,6,8,8,8,8,8,8,8,8 },
	{ 6,4,3,3,2,2,3,6,8,8,8,8,8,8,8,8 },
	{ 6,6,5,3,2,2,2,5,8,8,8,8,8,8,8,8 },
	{ 6,6,4,3,3,2,2,3,8,8,8,8,8,8,8,8 },
	{ 8,6,6,5,3,2,2,2,5,8,8,8,8,8,8,8 },
	{ 8,6,6,4,3,3,2,2,3,8,8,8,8,8,8,8 },
	{ 8,8,6,6,5,3,2,2,2,5,8,8,8,8,8,8 },
	{ 8,8,6,6,4,3,3,2,2,3,8,8,8,8,8,8 },
	{ 8,8,8,6,6,5,3,2,2,2,5,8,8,8,8,8 },
	{ 8,8,8,6,6,4,3,3,2,2,3,8,8,8,8,8 },
	{ 8,8,8,8,6,6,5,3,2,2,2,5,8,8,8,8 },
	{ 8,8,8,8,6,6,4,3,3,2,2,3,8,8,8,8 },
	{ 8,8,8,8,8,6,6,5,3,2,2,2,5,8,8,8 },
	{ 8,8,8,8,8,6,6,4,3,3,2,2,3,8,8,8 },
	{ 8,8,8,8,8,8,6,6,5,3,2,2,2,5,8,8 },
	{ 8,8,8,8,8,8,6,6,4,3,3,2,2,3,8,8 },
	{ 8,8,8,8,8,8,8,6,6,5,3,2,2,2,5,8 },
	{ 8,8,8,8,8,8,8,6,6,4,3,3,2,2,3,8 },
	{ 8,8,8,8,8,8,8,8,6,6,5,3,2,2,2,5 },
	{ 8,8,8,8,8,8,8,8,6,6,4,3,3,2,2,3 },
	{ 8,8,8,8,8,8,8,8,7,7,6,4,3,2,2,2 },
};

#endif	//	EXPONENTIAL

//*********************************************************************
//	Function BitLen(x)
//*********************************************************************

static const int _nifsq_bitlentbl1[256] ={
	0,1,2,2,3,3,3,3,4,4,4,4,4,4,4,4,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,
	6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,
	7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,
	7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,7,
	8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,
	8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,
	8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,
	8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8 };

static const int _nifsq_bitlentbl2[129] ={
	 8, 9,10,10,11,11,11,11,12,12,12,12,12,12,12,12,
	13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,
	14,14,14,14,14,14,14,14,14,14,14,14,14,14,14,14,
	14,14,14,14,14,14,14,14,14,14,14,14,14,14,14,14,
	15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,
	15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,
	15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,
	15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,15 };

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�֐�:	_nifsq_rightbits
//	�ړI:	�Ȃ�
//	����:	�Ȃ�
//	�ߒl:	�Ȃ�
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#define _nifsq_rightbits(n, x) ((x) & ((1 << (n)) - 1))
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�֐�:	_nifsq_getbits
//	�ړI:	�Ȃ�
//	����:	�Ȃ�
//	�ߒl:	�Ȃ�
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#define _nifsq_getbits(n) (m_dwBitBuf >> ((sizeof(m_dwBitBuf)) * 8 - (n)))

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�֐�:	_nifsq_needbits
//	�ړI:	�Ȃ�
//	����:	�Ȃ�
//	�ߒl:	�Ȃ�
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#define _nifsq_needbits(n) \
{ \
	if((n) > m_iBitCnt){ \
		if(m_dwIoBufPtr >= m_dwIoBufSize){ \
			if(FillIoBuf()) \
				return 1; \
			m_dwIoBufPtr = 0; \
		}\
		m_dwBitBuf |= m_pwIoBuf[m_dwIoBufPtr++] << ((sizeof(m_dwBitBuf) - sizeof(m_pwIoBuf[0])) * 8 - m_iBitCnt); \
		m_iBitCnt += (sizeof(m_pwIoBuf[0])) * 8; \
	}\
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�֐�:	_nifsq_dumpbits
//	�ړI:	�Ȃ�
//	����:	�Ȃ�
//	�ߒl:	�Ȃ�
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#define _nifsq_dumpbits(n) \
{ \
	m_dwBitBuf <<= (n); \
	m_iBitCnt -= (n); \
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�֐�:	_nifsq_putbits
//	�ړI:	Put n bits (n = 1..16)
//	����:	�Ȃ�
//	�ߒl:	�Ȃ�
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#define _nifsq_putbits(n, x) \
{ \
	if((n) >= m_iBitCnt){ \
		m_pwIoBuf[m_dwIoBufPtr] |= (x) >> ((n) - m_iBitCnt); \
		if(++m_dwIoBufPtr >= m_dwIoBufMaxSize){ \
			if(FlushIoBuf(m_dwIoBufPtr)) \
				return 1; \
			m_dwIoBufPtr = 0; \
		}\
		m_iBitCnt += 8 * sizeof(m_pwIoBuf[0]); \
	}\
	m_pwIoBuf[m_dwIoBufPtr] |= (x) << (m_iBitCnt -= (n)); \
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�ړI:	initialize and finalize
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#define _nifsq_roundup(x, n) ((((x) + (n) - 1) / (n)) * (n))


//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�֐�:	CNifsq8::CNifsq8
//	�ړI:	�Ȃ�
//	����:	�Ȃ�
//	�ߒl:	�Ȃ�
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
CNifsq8::CNifsq8()
{
	m_Stat = UNINITIALIZED;
	m_iSwapIO			= 0;						//	wrong byte order
	m_dwIoBufMaxSize	= 0x8000;			//	Half of Allocate Size 0x8000->64KB
	m_dwIoBufSize	= 0;						//	used size of m_pwIoBuf
	m_dwIoBufPtr		= 0;						//	position in m_pwIoBuf
	m_iBitCnt			= 0; 						//	number of bits in m_dwBitBuf
	m_dwBitBuf		= 0; 						//	bit buffer
	m_dwPos				= 0;						//	position

	m_pBufTop			= NULL;
	m_pwIoBuf			= NULL; 				//	buffer for compressed I/O
	m_pdwSum1			= NULL;					//	sums of absolute diffs
	m_pdwSum2			= NULL;
	m_pdwSum3			= NULL;
	m_pwPrevData	= NULL;					//	previous data
	memset(m_pwzDiff1, 0, sizeof(u16*) * NIFSQ8_HISTLEN);		//	abs diffs
	memset(m_pwzDiff2, 0, sizeof(u16*) * NIFSQ8_HISTLEN);
	memset(m_pwzDiff3, 0, sizeof(u16*) * NIFSQ8_HISTLEN);
	m_pwPrevDiff1	= NULL;					//	previous diffs
	m_pwPrevDiff2	= NULL;
	m_pcPrevTree	= NULL;					//	previous tree
	m_wMethod	= CURRENT_METHOD; 	//	see below
	m_wMaxChannels	= 2048;				//	max number of m_wChannels
	m_wChannels			= 0; 					//	number of m_wChannels
	m_pwDataBuf			= NULL; 			//	data buffer
	m_dwDataBufSize	= 0;					//	size of data buffer (bytes)
	m_dwNSamp				= 0;					//	number of samples in m_pwDataBuf
	m_iIFD					= 0;					//	input file descriptor
	m_iOFD					= 0;					//	output file descriptor
	MakeTable();
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�֐�:	CNifsq8::~CNifsq8
//	�ړI:	�Ȃ�
//	����:	�Ȃ�
//	�ߒl:	�Ȃ�
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
CNifsq8::~CNifsq8()
{
	End();
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�֐�:	CNifsq8::Write
//	�ړI:	�������ݏ����B�I�[�o�[���C�h���邱�Ƃɂ��e�폑�����ݏ������s��
//	����:	buffer	:	�������݃o�b�t�@
//				size		:	�o�b�t�@�T�C�Y
//	�ߒl:	�������񂾃o�C�g��
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int	CNifsq8::Write(const void* buffer, u32 size)
{
  if(fwrite(buffer, 1, size, (FILE*)m_iOFD) != size)
		return -1;
  return (int)size;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�֐�:	CNifsq8::Read
//	�ړI:	�ǂݍ��ݏ����B�I�[�o�[���C�h���邱�Ƃɂ��e��ǂݍ��ݏ������s��
//	����:	buffer	:	�ǂݍ��݃o�b�t�@
//				size		:	�o�b�t�@�T�C�Y
//	�ߒl:	�ǂݍ��񂾃o�C�g��
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int	CNifsq8::Read(void* buffer, u32 size)
{
  int r = fread(buffer, 1, size, (FILE*)m_iIFD);
  if(r<1)
		return -1;
  return r;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�֐�:	_nifsq_bitlen
//	�ړI:
//	finds the bit length of the absolute value of
//	signed 16-bit x.	For example, _nifsq_bitlen(0) = 0, _nifsq_bitlen(1) = _nifsq_bitlen(-1)
//	= 1, _nifsq_bitlen(2) = _nifsq_bitlen(-2) = _nifsq_bitlen(3) = _nifsq_bitlen(-3) = 2, ...,
//	_nifsq_bitlen(32767) = _nifsq_bitlen(-32767) = 15.	Note: _nifsq_bitlen(-32768) gives 15
//	rather than 16.
//	����:	�Ȃ�
//	�ߒl:	�Ȃ�
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int CNifsq8::BitLen(s16 d)
{
	if(d < 0) d = -d;
	if((d & 0xff00) == 0)
		return _nifsq_bitlentbl1[d];
	else
		return _nifsq_bitlentbl2[(u16)d >> 8];
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�֐�:	CNifsq8::FlushIoBuf
//	�ړI:	�Ȃ�
//	����:	�Ȃ�
//	�ߒl:	�Ȃ�
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int CNifsq8::FlushIoBuf(const unsigned iIoBufPtr)
{
	const int size = sizeof(m_pwIoBuf[0]) * iIoBufPtr;
	if(Write(m_pwIoBuf, size) != size){
		m_strMessage = "Write error";
		return 1;
	}
	memset(m_pwIoBuf, 0, size);
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�֐�:	CNifsq8::MakeTable
//	�ړI:
//	Make tables for Huffman encoding.  We use 32 codes (k = 0..31).
//	For each k, we have 16 characters (b = 0..15) to compress.
//	Characters are to be converted to codewords of lengths 1 to 8 bits.
//	Lengths of codewords are given by codelentbl[k][b].
//
//	Output: code[k][b]	... right-adjusted codeword for character b.
//			table[k][c] ... table for finding character (b) from codeword
//							c (left-adjusted 8-bit value, padded with
//							arbitrary bit strings) such that
//							if table[k][c] == b,
//							then code[k][b] == (c >> codelentbl[k][b]).
//	����:	�Ȃ�
//	�ߒl:	�Ȃ�
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int CNifsq8::MakeTable()
{
	int c, c1, c2, b, k, len;

	for(k = 0; k < 32; k++){
		c1 = 0;
		for(len = 1; len <= 8; len++){
			for(b = 0; b < 16; b++){
				if(codelentbl[k][b] == len){
					code[k][b] = c1 >> (8 - len);
					c2 = c1 + (0x100 >> len);
					for(c = c1; c < c2; c++) table[k][c] = b;
					c1 = c2;
				}
			}
		}
		if(c1 != 0x100){
			m_strMessage = "Error in codelentbl";
			return 1;
		}
	}
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�֐�:	CNifsq8::Init
//	�ړI:	�Ȃ�
//	����:	�Ȃ�
//	�ߒl:	�Ȃ�
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int CNifsq8::Init()
{
	End();
	int i, size;
	char* p;
	if(m_wMaxChannels == 0){
		m_strMessage = "m_wMaxChannels not set";
		return 1;
	}
	size =	2 * m_dwIoBufMaxSize						//	m_pwIoBuf
					+ (4 + 4 + 4						//	m_pdwSum1, m_pdwSum2, m_pdwSum3
					+ 2											//	m_pwPrevData
					+ 2 + 2									//	m_pwPrevDiff1, m_pwPrevDiff2
					+ (2+2+2) * NIFSQ8_HISTLEN			//	m_pwzDiff1, m_pwzDiff2, m_pwzDiff3
					+ 1) 										//	m_pcPrevTree
		* m_wMaxChannels;
	if((p = (char*)malloc(size)) == NULL){
		m_strMessage = "Out of memory";
		return 1;
	}
	memset(p, 0, size);
	m_pBufTop = p;
	m_pwIoBuf = (u16*)p;  p += 2 * m_dwIoBufMaxSize;
	m_Stat = UNINITIALIZED;
	m_pdwSum1 = (u32*)p;	p += 4 * m_wMaxChannels;
	m_pdwSum2 = (u32*)p;	p += 4 * m_wMaxChannels;
	m_pdwSum3 = (u32*)p;	p += 4 * m_wMaxChannels;
	m_pwPrevData = (u16*)p;	p += 2 * m_wMaxChannels;
	m_pwPrevDiff1 = (s16*)p;	p += 2 * m_wMaxChannels;
	m_pwPrevDiff2 = (s16*)p;	p += 2 * m_wMaxChannels;
	for(i = 0; i < NIFSQ8_HISTLEN; i++){
		m_pwzDiff1[i] = (u16*)p;	p += 2 * m_wMaxChannels;
		m_pwzDiff2[i] = (u16*)p;	p += 2 * m_wMaxChannels;
		m_pwzDiff3[i] = (u16*)p;	p += 2 * m_wMaxChannels;
	}
	m_pcPrevTree = p;		//	p += m_wMaxChannels;
	m_Stat = INITIALIZED;
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�֐�:	CNifsq8::End
//	�ړI:	�Ȃ�
//	����:	�Ȃ�
//	�ߒl:	�Ȃ�
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int CNifsq8::End()
{
	if(m_pBufTop == NULL)
		return 0;
	free(m_pBufTop);
	m_pBufTop = NULL;
	m_Stat = UNINITIALIZED;
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�֐�:	CNifsq8::CompressInit
//	�ړI:	�Ȃ�
//	����:	�Ȃ�
//	�ߒl:	�Ȃ�
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int CNifsq8::CompressInit()
{
	int i, p;
	m_iBitCnt = 16;
	m_dwIoBufPtr = 0;

	if(m_pBufTop == NULL){
		m_strMessage = "call Init() first";
		return 1;
	}
	if(m_pwDataBuf == NULL){
		m_strMessage = "m_pwDataBuf is NULL";
		return 1;
	}
	if(m_wChannels <= 0 || m_wChannels > m_wMaxChannels){
		m_strMessage = "m_wChannels out of range";
		return 1;
	}
	if(m_dwDataBufSize < (u32)m_wChannels * 2){
		m_strMessage = "m_dwDataBufSize too Small";
		return 1;
	}
	m_wMethod = CURRENT_METHOD;
	memset(m_pwIoBuf, 0, sizeof(m_pwIoBuf[0]) * m_dwIoBufMaxSize);
	_nifsq_putbits(16, nifsq_magic[0]);
	_nifsq_putbits(16, nifsq_magic[1]);
	_nifsq_putbits(16, m_wMethod);
	_nifsq_putbits(16, m_wChannels);
	for(i = 0; i < m_wChannels; i++){
		for(p = 0; p < NIFSQ8_HISTLEN; p++)
			m_pwzDiff1[p][i] = m_pwzDiff2[p][i] = m_pwzDiff3[p][i] = 0;
		m_pwPrevDiff1[i] = m_pwPrevDiff2[i] = 0;
		m_pdwSum1[i] = m_pdwSum2[i] = m_pdwSum3[i] = 0;
		m_pwPrevData[i] = 0;
		m_pcPrevTree[i] = 31;
	}
	m_dwPos = 0;
	m_Stat = COMPRESS_INITIALIZED;
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�֐�:	CNifsq8::Compress
//	�ړI:	�Ȃ�
//	����:	�Ȃ�
//	�ߒl:	�Ȃ�
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int CNifsq8::Compress(u16* pData, u32 num)
{
	m_pwDataBuf = pData;
	m_dwNSamp = num;
	return Compress();
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�֐�:	CNifsq8::Compress
//	�ړI:	�Ȃ�
//	����:	�Ȃ�
//	�ߒl:	�Ȃ�
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int CNifsq8::Compress()
{
	int i, p, b, c, k;
	s16 d, d1, d2, d3;
	u32 z;
	u16*	data;
	u16 t;

	if(m_Stat != COMPRESS_INITIALIZED){
		m_strMessage = "Not initialized";
		return 1;
	}
	data = m_pwDataBuf;
	while (m_dwNSamp > 0){
		p = m_dwPos % NIFSQ8_HISTLEN;
		for(i = 0; i < m_wChannels; i++){
			//	Differences are calculated modulo 65536 in the range -32768..32767 by casting them to s16.
			d1 = (s16)(data[i] - m_pwPrevData[i]);
			d2 = (s16)(d1 - m_pwPrevDiff1[i]);
			m_pwPrevDiff1[i] = d1;
			d3 = (s16)(d2 - m_pwPrevDiff2[i]);
			m_pwPrevDiff2[i] = d2;
			//	The next line could be if(m_pdwSum1[i] <= m_pdwSum2[i] && m_pdwSum1[i] <= m_pdwSum3[i]) but in practice compression tends to degrade.
			if(m_pdwSum1[i] <= m_pdwSum2[i]){
				d = d1;
				z = m_pdwSum1[i];
			}else if(m_pdwSum2[i] <= m_pdwSum3[i]){
				d = d2;
				z = m_pdwSum2[i];
			}else{
				d = d3;
				z = m_pdwSum3[i];
			}
			if(m_dwPos <= NIFSQ8_HISTLEN){
				if(m_dwPos > 1){
					z = (z * NIFSQ8_HISTLEN) / (m_dwPos - 1);
				}else{
					z = threshold[32];
					if(m_dwPos == 0)
						d1 = d2 = d3 = m_pwPrevDiff1[i] = m_pwPrevDiff2[i] = 0;
				}
			}
			if(z < threshold[32]){
				k = m_pcPrevTree[i];
				if(z < threshold[k]){
					while (z < threshold[--k]);
				}else{
					while (z >= threshold[k + 1])
						k++;
				}
				m_pcPrevTree[i] = (char)k;
				b = BitLen(d);
				c = codelentbl[k][b];
				_nifsq_putbits(c, code[k][b]);
				if(b != 0){
					if(d >= 0){
						t = (u16)_nifsq_rightbits(b - 1, d);
						_nifsq_putbits(b, t);
						if(d == 32767){
							_nifsq_putbits(1, 0);
						}//	else if(d == EOF) PUTBUTS(1,1);
					}else if(d > -32767){
						t = (u16)_nifsq_rightbits(b, -d);
						_nifsq_putbits(b, t);
					}else if(d == -32767){
						_nifsq_putbits(16, (u16)0xfffe);
					}else{ //	if(d == -32768)
						_nifsq_putbits(16, (u16)0xffff);
					}
				}
			}else{
				_nifsq_putbits(16, (u16)d);
				if(d == -32768)
					_nifsq_putbits(1, 0);
				m_pcPrevTree[i] = 31;
			}
			m_pdwSum1[i] -= m_pwzDiff1[p][i];
			d1 = abs(d1);
			m_pdwSum1[i] += (u16)d1;
			m_pwzDiff1[p][i] = d1;
			m_pdwSum2[i] -= m_pwzDiff2[p][i];
			d2 = abs(d2);
			m_pdwSum2[i] += (u16)d2;
			m_pwzDiff2[p][i] = d2;
			m_pdwSum3[i] -= m_pwzDiff3[p][i];
			d3 = abs(d3);
			m_pdwSum3[i] += (u16)d3;
			m_pwzDiff3[p][i] = d3;
		}
		memcpy(m_pwPrevData, data, 2 * m_wChannels);
		m_dwPos++;
		data += m_wChannels;
		m_dwNSamp--;
	}
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�֐�:	CNifsq8::CompressEnd
//	�ړI:	�Ȃ�
//	����:	�Ȃ�
//	�ߒl:	�Ȃ�
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int CNifsq8::CompressEnd()
{
	int c, k;
	s32 z;

	if(m_Stat != COMPRESS_INITIALIZED){
		m_strMessage = "Not initialized";
		return 1;
	}
	//	write end-of-file codeword
	if(m_pdwSum1[0] <= m_pdwSum2[0]){
		z = m_pdwSum1[0];
	}else if(m_pdwSum2[0] <= m_pdwSum3[0]){
		z = m_pdwSum2[0];
	}else{
		z = m_pdwSum3[0];
	}
	if(m_dwPos <= NIFSQ8_HISTLEN){
		if(m_dwPos > 1){
			z = (z * NIFSQ8_HISTLEN) / (m_dwPos - 1);
		}else{
			z = threshold[32];
		}
	}
	if((u32)z < threshold[32]){
		k = 31;
		while ((u32)z < threshold[k]) k--;
		c = codelentbl[k][15];
		_nifsq_putbits(c, code[k][15]);
		_nifsq_putbits(16, (u16)0x7fff);
	}else{
		_nifsq_putbits(16, (u16)0x8000);
		_nifsq_putbits(1, 1);
	}
	if(m_iBitCnt != 16) _nifsq_putbits(m_iBitCnt, 0);
	FlushIoBuf(m_dwIoBufPtr);
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�֐�:	CNifsq8::DecompressInit
//	�ړI:	�Ȃ�
//	����:	�Ȃ�
//	�ߒl:	�Ȃ�
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int CNifsq8::DecompressInit()
{
	int i, j;
	m_dwBitBuf = 0;
	m_iBitCnt = 0;
	m_dwIoBufSize = 0;
	m_dwIoBufPtr = 0;

	if(m_pwDataBuf == NULL){
		m_strMessage = "m_pwDataBuf is NULL";
		return 1;
	}
	_nifsq_needbits(16);
	i = _nifsq_getbits(16);
	_nifsq_dumpbits(16);
	_nifsq_needbits(16);
	j = _nifsq_getbits(16);
	_nifsq_dumpbits(16);
	if(i == nifsq_magic[0] && j == nifsq_magic[1]){
		m_iSwapIO = 0;
	}else if(i == swap_nifsq_magic[0] && j == swap_nifsq_magic[1]){
		m_iSwapIO = 1;
		SwapByteOrder();
	}else{
		m_strMessage = "Bad nifsq_magic number";
		return 1;
	}
	_nifsq_needbits(16);
	m_wMethod = (u16)_nifsq_getbits(16);
	_nifsq_dumpbits(16);
	if(m_wMethod != CURRENT_METHOD){
		m_strMessage = "Bad m_wMethod";
		return 1;
	}
	_nifsq_needbits(16);
	m_wChannels = (u16)_nifsq_getbits(16);
	_nifsq_dumpbits(16);
	if(m_wChannels <= 0 || m_wChannels > m_wMaxChannels){
		m_strMessage = "Number of m_wChannels out of range";
		return 1;
	}
	//	or maybe realloc
	for(i = 0; i < m_wChannels; i++){
		for(j = 0; j < NIFSQ8_HISTLEN; j++)
			m_pwzDiff1[j][i] = m_pwzDiff2[j][i] = m_pwzDiff3[j][i] = 0;
		m_pwPrevDiff1[i] = m_pwPrevDiff2[i] = 0;
		m_pdwSum1[i] = m_pdwSum2[i] = m_pdwSum3[i] = 0;
		m_pwPrevData[i] = 0;
		m_pcPrevTree[i] = 31;
	}
	m_dwPos = 0;
	m_Stat = DECOMPRESS_INITIALIZED;
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�֐�:	CNifsq8::Decompress
//	�ړI:	�Ȃ�
//	����:	�Ȃ�
//	�ߒl:	�Ȃ�
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int CNifsq8::Decompress()
{
	int i, p, b, c, k, t;
	s16 d, d1, d2, d3;
	u32 z;
	u16* data;

	m_dwNSamp = 0;				//	initialize number of samples
	if(m_Stat == DECOMPRESS_END)
		return 0; //	already at EOF
	if(m_Stat != DECOMPRESS_INITIALIZED){
		m_strMessage = "Not initialized";
		return 1;
	}
	data = m_pwDataBuf;
	while ((m_dwNSamp + 1) * 2 * m_wChannels <= m_dwDataBufSize){
		p = m_dwPos % NIFSQ8_HISTLEN;
		for(i = 0; i < m_wChannels; i++){
			if(m_pdwSum1[i] <= m_pdwSum2[i]){
				z = m_pdwSum1[i];
			}else if(m_pdwSum2[i] <= m_pdwSum3[i]){
				z = m_pdwSum2[i];
			}else{
				z = m_pdwSum3[i];
			}
			if(m_dwPos <= NIFSQ8_HISTLEN){
				if(m_dwPos > 1){
					z = (z * NIFSQ8_HISTLEN) / (m_dwPos - 1);
				}else{
					z = threshold[32];
				}
			}
			if(z < threshold[32]){
				k = m_pcPrevTree[i];
				if(z < threshold[k]){
					while (z < threshold[--k]);
				}else{
					while (z >= threshold[k + 1])
						k++;
				}
				m_pcPrevTree[i] = (char)k;
				_nifsq_needbits(8);
				t = _nifsq_getbits(8);
				b = table[k][t];
				c = codelentbl[k][b];
				_nifsq_dumpbits(c);
				if(b != 0){
					s32 mask = 1 << (b - 1);
					_nifsq_needbits(b);
					d = (s16)_nifsq_getbits(b);
					_nifsq_dumpbits(b);
					if(d & mask){
						d = -d;
						if(d == -32767){
							_nifsq_needbits(1);
							d -= (s16)_nifsq_getbits(1);
							_nifsq_dumpbits(1)
						}
					}else{
						d |= mask;
						if(d == 32767){
							_nifsq_needbits(1);
							if(_nifsq_getbits(1)){
								m_Stat = DECOMPRESS_END;
								return 0;
							}
							_nifsq_dumpbits(1);
						}
					}
				}else{		//	b == 0
					d = 0;
				}
			}else{
				_nifsq_needbits(16);
				d = (s16)_nifsq_getbits(16);
				_nifsq_dumpbits(16);
				if(d == -32768){
					_nifsq_needbits(1);
					if(_nifsq_getbits(1)){
						m_Stat = DECOMPRESS_END;
						return 0;
					}
					_nifsq_dumpbits(1);
				}
				m_pcPrevTree[i] = 31;
			}
			if(m_pdwSum1[i] <= m_pdwSum2[i]){
				d1 = d;
				d2 = (s16)(d1 - m_pwPrevDiff1[i]);
				d3 = (s16)(d2 - m_pwPrevDiff2[i]);
			}else if(m_pdwSum2[i] <= m_pdwSum3[i]){
				d2 = d;
				d1 = (s16)(d2 + m_pwPrevDiff1[i]);
				d3 = (s16)(d2 - m_pwPrevDiff2[i]);
			}else{
				d3 = d;
				d2 = (s16)(d3 + m_pwPrevDiff2[i]);
				d1 = (s16)(d2 + m_pwPrevDiff1[i]);
			}
			data[i] = m_pwPrevData[i] + (u16)d1;
			if(m_dwPos == 0)
				d1 = d2 = d3 = 0;
			m_pwPrevDiff1[i] = d1;
			m_pwPrevDiff2[i] = d2;

			m_pdwSum1[i] -= m_pwzDiff1[p][i];
			d1 = abs(d1);
			m_pdwSum1[i] += (u16)d1;
			m_pwzDiff1[p][i] = d1;
			m_pdwSum2[i] -= m_pwzDiff2[p][i];
			d2 = abs(d2);
			m_pdwSum2[i] += (u16)d2;
			m_pwzDiff2[p][i] = d2;
			m_pdwSum3[i] -= m_pwzDiff3[p][i];
			d3 = abs(d3);
			m_pdwSum3[i] += (u16)d3;
			m_pwzDiff3[p][i] = d3;
		}
		memcpy(m_pwPrevData, data, 2 * m_wChannels);
		data += m_wChannels;
		m_dwNSamp++;
		m_dwPos++;
	}
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�֐�:	CNifsq8::DecompressEnd
//	�ړI:	�Ȃ�
//	����:	�Ȃ�
//	�ߒl:	�Ȃ�
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
int CNifsq8::DecompressEnd()
{
	if(m_Stat != DECOMPRESS_INITIALIZED &&
		m_Stat != DECOMPRESS_END){
		m_strMessage = "Not initialized";
		return 1;
	}
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�֐�:	CNifsq8::SwapByteOrder
//	�ړI:	�Ȃ�
//	����:	�Ȃ�
//	�ߒl:	�Ȃ�
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline void CNifsq8::SwapByteOrder()
{
	u32 i;
	for(i = 0; i < m_dwIoBufSize; i++)
		m_pwIoBuf[i] = (m_pwIoBuf[i] << 8) | (m_pwIoBuf[i] >> 8);
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	�֐�:	CNifsq8::FillIoBuf
//	�ړI:	�Ȃ�
//	����:	�Ȃ�
//	�ߒl:	�Ȃ�
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int CNifsq8::FillIoBuf()
{
	int i;
	const int size = sizeof(m_pwIoBuf[0]) * m_dwIoBufMaxSize;

	i = Read(m_pwIoBuf, size);
	if(i < 0){
		m_strMessage = "Read error";
		return 1;
	}
	m_dwIoBufSize = (i + 1) / 2;
	if(m_iSwapIO)
		SwapByteOrder();
	return 0;
}
