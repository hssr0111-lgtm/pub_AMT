#pragma once
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	装置		:	汎用
//	ファイル名	:	HsCommon.h
//	目的		:	汎用クラス定義
//	作成		:	2026/03/21	渡辺　裕朗
//	備考		:	なし
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#include <string>	 // std::getline, std::string のため
#include <sstream>	 // std::ostringstream のため
#include <fstream>	 // std::ifstream のため
#include <unordered_map>
#include <vector>
#include <cstdint>
#include <cstring>
#include <cstdlib>
#include <cmath>
#include <cfloat>
#include <cerrno>
#include <cstdio>
#include <cstdarg>
#include <algorithm>
#include <stdexcept>
#include <fstream>
#include <cstdarg>
#include <iomanip>		// put_time に必要
#include <ctime>
#include <filesystem>	// C++17 標準E
#include <iomanip>
#include <cassert>
#include <cassert>
#include <chrono>
#include <map>
#include <set>			// CHsIniFile アクセス記録（未知キー検出）のため
#include <new>			// placement newのため
#include "../src_ext/stb_truetype.h"

#define PCRE2_CODE_UNIT_WIDTH 8  // pcre2-8.lib を使う宣言
#define PCRE2_STATIC             // 静的リンク（static）の場合に必要
#include <pcre2.h>

#ifdef _WIN32
#include <windows.h>
#else
#include <iconv.h>
#include <errno.h>
#include <unistd.h>		// getpid
#endif

// パスの区切り（文字列の連結用と、1文字）
#ifdef _WIN32
#define HS_SEP			"\\"
#define HS_SEP_CH		'\\'
#else
#define HS_SEP			"/"
#define HS_SEP_CH		'/'
#endif

namespace fs = std::filesystem;

//---------------------------------------------------------------------------------------------------------------------
//	目的:	汎用define定義
//---------------------------------------------------------------------------------------------------------------------
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	経過時間計測 RAII クラス（VER.0.4.6.164 追加、165 で全移行完了・旧マクロ廃止）
//	備考:	コンストラクタで現在時刻を保存。未初期化使用バグ（5-A-14 既往）の根絶用
//			使用例:
//				CHsCrono cr;                                // 計測開始（コンストラクタで時刻保存）
//				double ms = cr.msec();                      // 経過時間取得 [msec]
//				cr.Reset();                                 // 再計測開始（ループ等で繰り返し使用）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
class CHsCrono
{
public:
	CHsCrono() : m_t(std::chrono::system_clock::now()) {}
	void   Reset()       { m_t = std::chrono::system_clock::now(); }
	double sec()   const { return (double)std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now() - m_t).count() / 1000.0; }
	double msec()  const { return (double)std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now() - m_t).count() / 1000.0; }
	double usec()  const { return (double)std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now() - m_t).count(); }
private:
	std::chrono::system_clock::time_point m_t;
};

//---------------------------------------------------------------------------------------------------------------------
//	目的:	汎用マクロ関数
//---------------------------------------------------------------------------------------------------------------------
#define HsClip(VAL, MIN, MAX) ((VAL) < (MIN) ? (MIN) : ((VAL) > (MAX) ? (MAX) : (VAL)))

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [機能]	sビット目の位置からMSBの向きに、nビット分"1"を立てたマスクビット列を生成
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#define	HsMaskBits(s, n)		((~(~0U << (n))) << (s))
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [機能]	ビット単位の読み込み
// [引数]	p	:	読み込みデータの先頭ポインタ
//			x	:	x番目のビットを読み込む
// [戻値]	0 : bit OFF、1 : bit ON
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#define	HsReadBitBE(p, x)		( ( ((uint8_t*)(p))[(x) / 8] >> (7 - ((x) % 8)) ) & 1 )
#define	HsReadBitLE(p, type, x)	( (*(type*)(p) >> (x)) & 1 )
#define	HsReadBit1LE(p, x)		( (*(uint8_t*)(p) >> (x)) & 1 )
#define	HsReadBit2LE(p, x)		( (*(uint16_t*)(p) >> (x)) & 1 )
#define	HsReadBit4LE(p, x)		( (*(uint32_t*)(p) >> (x)) & 1 )
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [機能]	ビット単位の書き込み
// [引数]	p	:	書き込みデータの先頭ポインタ
//			x	:	x番目のビットに書き込み
//			v	:	0 : bit OFF		1 : bit ON
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#define	HsWriteBit1BE(p, x, v)	( *(uint8_t*)p	|= (uint8_t)((v) << (x)); )
#define	HsWriteBit2BE(p, x, v)	( *(uint16_t*)p	|= (uint16_t)((v) << (x)); )
#define	HsWriteBit4BE(p, x, v)	( *(uint32_t*)p	|= (uint32_t)((v) << (x)); )

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [機能]	ビット数で表せる最大数値を得る
// [引数]	bit	:	ビット数
// [戻値]	ビット数で表せる最大数値
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#define		HsBitToNum(bit)			 		(0x1<<(bit))
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [機能]	DIB画像の１ラインのバイト数
// [引数]	bit	:	ビット数
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#define		HsLineByteDIB(bits)			(((bits) + 31) / 32 * 4)
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [機能]	各型をbyteに変換する
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#define	HsInt2Byte(iT)				(((iT)<0) ? 0x0 : ((iT)>255) ? 0xff : (BYTE)(iT) )
#define	HsDbl2Byte(dT)				(((dT)<0.0) ? 0x0 : ((dT)>255.0) ? 0xff : (BYTE)(dT) )
#define	HsDbl2ByteD(dT)				(((dT)<0.0) ? 0.0 : ((dT)>255.0) ? 255.0 : (dT) )
#define	HsSetInt2Byte(dst, src)		{	int TmpI = (src); if(TmpI<0) dst = 0;	else if(TmpI>255) dst = 255;	else dst = (BYTE)TmpI;	}
#define	HsSetDbl2Byte(dst, src)		{	double TmpD = (src); if(TmpD<0.0) dst = 0;		else if(TmpD>255.0) dst = 255;		else dst = (BYTE)TmpD;	}
#define	HsSetDbl2ByteD(dst, src)	{	double TmpD = (src); if(TmpD<0.0) dst = 0.0;	else if(TmpD>255.0) dst = 255.0;	else dst = TmpD;	}
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [機能]	配列の大きさを返す(バイト数ではない)
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#define HsCountOf(array) (sizeof(array)/sizeof(array[0]))
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	BE-LE
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#define	HsSwapByteOrder2(val)	(((val)&0x00FF) << 8) | (((val)&0xFF00) >> 8)
#define	HsSwapByteOrder4(val)	((((val)&0x000000FF) << 24) | (((val)&0x0000FF00) << 8) | (((val)&0x00FF0000) >>8) | (((val)&0xFF000000) >> 24))
#define	HsSwapByteOrder(p1, p2, s)	{	for(int z=0; z<s; z++) ((uint8_t*)p2)[s-z-1]=((uint8_t*)p1)[z];	}

//---------------------------------------------------------------------------------------------------------------------
//	目的:	汎用inline関数
//---------------------------------------------------------------------------------------------------------------------
inline float HsRound(float number, int n)
{
    number = number * pow(10,(double)n - 1);	// 四捨五入したい値を10の(n-1)乗倍する。
    number = round(number);						// 小数点以下を四捨五入する。
    number /= pow(10, (double)n - 1);			// 10の(n-1)乗で割る。
    return number;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	HsIsValidPathText
// [機能]	パスの文字列が、文字コードとして正しいかを判定する
// [引数]	szText	: 判定する文字列
//			bUtf8	: true:UTF-8として判定、false:プロセスの文字コードとして判定
// [戻値]	true:正しい、false:不正（空文字列は正しいとみなす）
// [備考]	Windowsではfs::pathの生成時に異常終了するため、事前に弾く。Linuxのパスは任意のバイト列なので常にtrue
// [作成]	2026/12/30	Claude（VER.0.4.8.005）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool HsIsValidPathText(const char* szText, bool bUtf8)
{
	if (!szText)
	{
		return false;
	}
	#ifdef _WIN32
	return MultiByteToWideChar(bUtf8 ? CP_UTF8 : CP_ACP, MB_ERR_INVALID_CHARS, szText, -1, nullptr, 0) > 0;
	#else
	(void)bUtf8;
	return true;
	#endif
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	HsLocalTime
// [機能]	時刻を地方時の年月日時分秒に直す
// [引数]	t	: 時刻
// [戻値]	地方時
// [備考]	なし
// [作成]	2026/12/30	Claude（VER.0.4.8.005）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline std::tm HsLocalTime(std::time_t t)
{
	std::tm	tm	= {};
	#ifdef _WIN32
	localtime_s(&tm, &t);
	#else
	localtime_r(&t, &tm);
	#endif
	return tm;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	HsGetProcessId
// [機能]	自分のプロセス番号を返す
// [引数]	なし
// [戻値]	プロセス番号
// [備考]	なし
// [作成]	2026/12/30	Claude（VER.0.4.8.005）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline unsigned int HsGetProcessId()
{
	#ifdef _WIN32
	return (unsigned int)GetCurrentProcessId();
	#else
	return (unsigned int)getpid();
	#endif
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	HsPathExistCheck
// [機能]	パスの確認と存在しない場合の作成
// [引数]	szPath	: 存在確認をするパス
// [戻値]	0:成功、-1:失敗
// [備考]	出力ファイルがなくてもない場合は作成する
// [作成]	2026/03/22	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline int HsPathExistCheck(const char* szPath)
{
	if (!szPath || szPath[0] == '\0')
	{
		return -1;
	}
	// 不正な文字列は fs::path の生成時に異常終了するため事前に弾く（例外処理は無効のビルド）
	if (!HsIsValidPathText(szPath, false))
	{
		printf("HsPathExistCheck: invalid path string\n");
		return -1;
	}
	std::error_code	ec;
	const fs::path	result_path(szPath);
	if (fs::exists(result_path, ec))
	{
		return 0;
	}
	// 途中のフォルダがない場合も「存在しない」扱いで作成へ進む
	if (!fs::create_directories(result_path, ec) && ec)
	{
		printf("HsPathExistCheck: create_directories failed: %s (code=%d)\n", szPath, ec.value());
		return -1;
	}
	return 0;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	HsCanUsePath
// [機能]	実行環境の文字コードでパスを正しく扱えるかを判定する
// [引数]	szPath	: 判定するパス（UTF-8）
// [戻値]	true:扱える、false:非ASCII文字を含むがプロセスの文字コードがUTF-8でない
// [備考]	UTF-8化は src/amt.manifest の activeCodePage による（Windows 10 1903以降で有効）。Linuxでは常にtrue
// [作成]	2026/12/29	Claude（VER.0.4.8.000）
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline bool HsCanUsePath(const char* szPath)
{
	#ifdef _WIN32
	if (!szPath || GetACP() == CP_UTF8)
	{
		return true;
	}
	for (const char* p = szPath; *p != '\0'; p++)
	{
		if ((unsigned char)*p >= 0x80)
		{
			return false;
		}
	}
	#else
	(void)szPath;
	#endif
	return true;
}

//---------------------------------------------------------------------------------------------------------------------
//	目的:	汎用クラス
//---------------------------------------------------------------------------------------------------------------------

class CHsStringArray;	// 前方宣言

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [機能]	CHsStringクラスの宣言、VC6 CHsString互換ラッパ (std::string ベース)
// [備考]	なし
// [作成]	2026/03/26	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
class CHsString {
public:
	// --- 内部ストレージ ---
	std::string m_str;

	// ============================================================
	// コンストラクタ
	// ============================================================
	CHsString() = default;
	CHsString(const CHsString&) = default;
	CHsString(CHsString&&) = default;
	CHsString& operator=(const CHsString&) = default;
	CHsString& operator=(CHsString&&) = default;

	CHsString(const char* psz)		   : m_str(psz ? psz : "") {}
	CHsString(const std::string& s)    : m_str(s) {}
	CHsString(char ch, int nRepeat=1)  : m_str(nRepeat, ch) {}

	// ============================================================
	// 基本属性
	// ============================================================
	int 	GetLength()   const { return static_cast<int>(m_str.size()); }
	bool	IsEmpty()	  const { return m_str.empty(); }
	void	Empty() 			{ m_str.clear(); }

	// ============================================================
	// 文字アクセス
	// ============================================================
	char  GetAt(int nIndex) const { return m_str.at(nIndex); }
	void  SetAt(int nIndex, char ch) { m_str.at(nIndex) = ch; }
	char  operator[](int nIndex) const { return m_str[nIndex]; }

	// ============================================================
	// 変換・取得
	// ============================================================
	operator const char*() const { return m_str.c_str(); }
	const char* GetBuffer() 		 const { return m_str.c_str(); }
	// ReleaseBuffer は no-op (std::string は自己管理)
	const char* GetBuffer(int /*nMinBufLength*/) { return m_str.c_str(); }
	void		ReleaseBuffer(int nNewLength = -1)
		{
			if (nNewLength >= 0)
			{
				m_str.resize(nNewLength);
			}
		}

	// ============================================================
	// 代入
	// ============================================================
	CHsString& operator=(const char* psz)	   { m_str = psz ? psz : ""; return *this; }
	CHsString& operator=(const std::string& s) { m_str = s; return *this; }
	CHsString& operator=(char ch)			   { m_str = ch; return *this; }

	// ============================================================
	// 結合
	// ============================================================
	CHsString& operator+=(const CHsString& s)  { m_str += s.m_str; return *this; }
	CHsString& operator+=(const char* psz)	 { if (psz) m_str += psz; return *this; }
	CHsString& operator+=(char ch)			 { m_str += ch; return *this; }

	friend CHsString operator+(const CHsString& a, const CHsString& b) { return CHsString(a.m_str + b.m_str); }
	friend CHsString operator+(const CHsString& a, const char*	 b)  { return CHsString(a.m_str + (b?b:"")); }
	friend CHsString operator+(const char*	 a,  const CHsString& b)  { return CHsString((a?a:"") + b.m_str); }
	friend CHsString operator+(const CHsString& a, char b)			  { return CHsString(a.m_str + b); }

	// ============================================================
	// 比較
	// ============================================================
	int Compare(const char* psz)   const { return m_str.compare(psz ? psz : ""); }
	int CompareNoCase(const char* psz) const
		{
			std::string a = m_str, b = psz ? psz : "";
			std::transform(a.begin(), a.end(), a.begin(), ::tolower);
			std::transform(b.begin(), b.end(), b.begin(), ::tolower);
			return a.compare(b);
		}

	bool operator==(const CHsString& o) const { return m_str == o.m_str; }
	bool operator==(const char* psz)  const { return m_str == (psz ? psz : ""); }
	bool operator!=(const CHsString& o) const { return !(*this == o); }
	bool operator!=(const char* psz)  const { return !(*this == psz); }
	bool operator< (const CHsString& o) const { return m_str <	o.m_str; }
	bool operator> (const CHsString& o) const { return m_str >	o.m_str; }
	bool operator<=(const CHsString& o) const { return m_str <= o.m_str; }
	bool operator>=(const CHsString& o) const { return m_str >= o.m_str; }

	// ============================================================
	// 部分文字列
	// ============================================================
	CHsString Mid(int nFirst, int nCount = -1) const
		{
			if (nFirst < 0)
			{
				nFirst = 0;
			}
			if (nFirst >= GetLength())
			{
				return CHsString();
			}
			if (nCount < 0)
			{
				return CHsString(m_str.substr(nFirst));
			}
			return CHsString(m_str.substr(nFirst, nCount));
		}
	CHsString Left(int nCount) const
		{
			return CHsString(m_str.substr(0, std::max(0, nCount)));
		}
	CHsString Right(int nCount) const
		{
			int len = GetLength();
			nCount = std::max(0, nCount);
			return CHsString(m_str.substr(len > nCount ? len - nCount : 0));
		}

	// ============================================================
	// 検索
	// ============================================================
	int Find(char ch, int nStart = 0) const
		{
			auto pos = m_str.find(ch, nStart);
			return pos == std::string::npos ? -1 : static_cast<int>(pos);
		}
	int Find(const char* psz, int nStart = 0) const
		{
			if (!psz)
			{
				return -1;
			}
			auto pos = m_str.find(psz, nStart);
			return pos == std::string::npos ? -1 : static_cast<int>(pos);
		}
	int ReverseFind(char ch) const
		{
			auto pos = m_str.rfind(ch);
			return pos == std::string::npos ? -1 : static_cast<int>(pos);
		}
	int FindOneOf(const char* pszCharSet) const
		{
			if (!pszCharSet)
			{
				return -1;
			}
			auto pos = m_str.find_first_of(pszCharSet);
			return pos == std::string::npos ? -1 : static_cast<int>(pos);
		}

	// ============================================================
	// 大文字/小文字変換
	// ============================================================
	void MakeUpper() { std::transform(m_str.begin(), m_str.end(), m_str.begin(), ::toupper); }
	void MakeLower() { std::transform(m_str.begin(), m_str.end(), m_str.begin(), ::tolower); }
	void MakeReverse() { std::reverse(m_str.begin(), m_str.end()); }

	// ============================================================
	// トリム
	// ============================================================
	void TrimLeft(const char* pszTargets = " \t\r\n")
		{
			auto pos = m_str.find_first_not_of(pszTargets ? pszTargets : " \t\r\n");
			m_str = (pos == std::string::npos) ? "" : m_str.substr(pos);
		}
	void TrimRight(const char* pszTargets = " \t\r\n")
		{
			auto pos = m_str.find_last_not_of(pszTargets ? pszTargets : " \t\r\n");
			m_str = (pos == std::string::npos) ? "" : m_str.substr(0, pos + 1);
		}
	void Trim(const char* pszTargets = " \t\r\n") { TrimLeft(pszTargets); TrimRight(pszTargets); }
	// ============================================================
	// トリム文字返却
	// ============================================================
	CHsString BothTrim(const char* targets = " \t\r\n　") const
		{
			return LeftTrim(targets).RightTrim(targets);
		}
	CHsString LeftTrim(const char* targets = " \t\r\n　") const
		{
			int start = 0;
			while (start < GetLength())
			{
				bool match = false;
				// 指定された文字に一致するかチェック
				if (strchr(targets, m_str[start]))
				{
					match = true;
				// 全角スペース判定 (SJIS)
				}
				else if (m_str[start] == (char)0x81 && m_str[start+1] == (char)0x40)
				{
					match = true; start++; // 2バイト分
				}

				if (!match)
				{
					break;
				}
				start++;
			}
			return Mid(start);
		}
	CHsString RightTrim(const char* targets = " \t\r\n　") const
		{
			int end = GetLength() - 1;
			while (end >= 0)
			{
				bool match = false;
				if (strchr(targets, m_str[end]))
				{
					match = true;
				}
				// 全角スペース判定 (SJIS末尾)
				else if (end > 0 && m_str[end-1] == (char)0x81 && m_str[end] == (char)0x40)
				{
					match = true; end--;
				}

				if (!match)
				{
					break;
				}
				end--;
			}
			return Left(end + 1);
		}

	// ============================================================
	// 置換・削除・挿入
	// ============================================================
	int Replace(const char* pszOld, const char* pszNew)
		{
			if (!pszOld || m_str.empty())
			{
				return 0;
			}
			std::string result;
			std::string old_s(pszOld), new_s(pszNew ? pszNew : "");
			int count = 0;
			size_t pos = 0, found;
			while ((found = m_str.find(old_s, pos)) != std::string::npos)
			{
				result += m_str.substr(pos, found - pos);
				result += new_s;
				pos = found + old_s.size();
				++count;
			}
			result += m_str.substr(pos);
			m_str = std::move(result);
			return count;
		}
	int Replace(char chOld, char chNew)
		{
			int count = 0;
			for (char& c : m_str)
			{
				if (c == chOld)
				{
					c = chNew;
					++count;
				}
			}
			return count;
		}
	int Remove(char chRemove)
		{
			int before = GetLength();
			m_str.erase(std::remove(m_str.begin(), m_str.end(), chRemove), m_str.end());
			return before - GetLength();
		}
	void Insert(int nIndex, const char* psz)
		{
			if (psz)
			{
				m_str.insert(std::min((size_t)nIndex, m_str.size()), psz);
			}
		}
	void Insert(int nIndex, char ch)
		{
			m_str.insert(std::min((size_t)nIndex, m_str.size()), 1, ch);
		}
	void Delete(int nIndex, int nCount = 1)
		{
			if (nIndex >= 0 && nIndex < GetLength())
			{
				m_str.erase(nIndex, nCount);
			}
		}

	// ============================================================
	// 数値化
	// ============================================================
	// intへの変換
	int ToInt()
	{
    	return std::atoi(m_str.c_str()); // 失敗時は0を返す
	}
	// doubleへの変換
	double ToDouble()
	{
		char* end;
		double res = std::strtod(m_str.c_str(), &end);
		// 全く変換できなかった場合はendがm_str.c_str()を指す
		return (end == m_str.c_str()) ? 0.0 : res;
	}
	// ============================================================
	// 正規表現抽出、マッチ確認
	// ============================================================
	CHsString RegexpExtract(const char* pattern, int group = 1) const
		{
			uint32_t options = PCRE2_UTF | PCRE2_UCP;
			int errornumber;
			PCRE2_SIZE erroroffset;
			pcre2_code	*re	= pcre2_compile(
								(PCRE2_SPTR)pattern,
								PCRE2_ZERO_TERMINATED,
								options,
								&errornumber,
								&erroroffset,
								NULL);
			if (!re)
			{
				return "";
			}

			pcre2_match_data*	match_data = pcre2_match_data_create_from_pattern(re, NULL);
			int	rc = pcre2_match(re, (PCRE2_SPTR)GetBuffer(), GetLength(), 0, 0, match_data, NULL);
			CHsString result = "";
			if (rc > group)
			{
				PCRE2_SIZE	*ovector	= pcre2_get_ovector_pointer(match_data);
				PCRE2_SIZE	start		= ovector[2 * group];
				PCRE2_SIZE	end			= ovector[2 * group + 1];
				result					= Mid(start, end - start);
			}
			pcre2_match_data_free(match_data);
			pcre2_code_free(re);
			return result;
		}
	bool RegexpLike(const char* pattern) const
		{
			// 内部でpcre2_matchを呼び出し、rc > 0 なら true
			return (RegexpExtract(pattern, 0).IsEmpty() == false);
		}
	// ============================================================
	// デリミタによる抽出
	// ============================================================
		CHsStringArray Split(const char* delimiter) const;

	// ============================================================
	// 書式化
	// ============================================================
	void Format(const char* pszFormat, ...)
		{
			va_list args;
			va_start(args, pszFormat);
			va_list args_copy;
			va_copy(args_copy, args);
			int size = vsnprintf(nullptr, 0, pszFormat, args_copy);
			va_end(args_copy);
			if (size < 0)
			{
				va_end(args); return;
			}
			m_str.resize(size);
			vsnprintf(&m_str[0], size + 1, pszFormat, args);
			va_end(args);
		}
	void AppendFormat(const char* pszFormat, ...)
		{
			va_list args;
			va_start(args, pszFormat);
			va_list args_copy;
			va_copy(args_copy, args);
			int size = vsnprintf(nullptr, 0, pszFormat, args_copy);
			va_end(args_copy);
			if (size < 0)
			{
				va_end(args);
				return;
			}
			size_t old_size = m_str.size();
			m_str.resize(old_size + size);
			vsnprintf(&m_str[old_size], size + 1, pszFormat, args);
			va_end(args);
		}

	// ============================================================
	// std::string との相互運用
	// ============================================================
	const std::string& ToStdString() const { return m_str; }
	std::string&	   ToStdString()	   { return m_str; }
};

// グローバル比較演算子 (左辺が const char* の場合)
inline bool operator==(const char* a, const CHsString& b) { return b == a; }
inline bool operator!=(const char* a, const CHsString& b) { return b != a; }

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [機能]	CHsStringArrayクラスの宣言、VC6 CHsString互換ラッパ (std::string ベース)
// [備考]	なし
// [作成]	2026/03/26	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
class CHsStringArray {
public:
	CHsStringArray() : m_pData(nullptr), m_nSize(0), m_nMaxSize(0) {}
	~CHsStringArray() { RemoveAll(); }

	int GetSize() const { return m_nSize; }
	int GetUpperBound() const { return m_nSize - 1; }

	// 要素追加
	int Add(const char* pszElement)
		{
			int nIndex = m_nSize;
			if (!SetAtGrow(nIndex, pszElement))
			{
				return -1;
			}
			return nIndex;
		}

	// 要素アクセス
	CHsString GetAt(int nIndex) const
		{
			if (nIndex < 0 || nIndex >= m_nSize)
			{
				return "";
			}
			return m_pData[nIndex];
		}

	CHsString& operator[](int nIndex)
		{
			return m_pData[nIndex];
		}

	void RemoveAll()
		{
			if (m_pData)
			{
				for (int i = 0; i < m_nMaxSize; i++)
				{
					m_pData[i].~CHsString(); // 明示的デストラクタ呼び出し
				}
				free(m_pData);
				m_pData = nullptr;
			}
			m_nSize = m_nMaxSize = 0;
		}

private:
	bool SetAtGrow(int nIndex, const char* pszElement)
		{
			if (nIndex >= m_nMaxSize)
			{
				int nNewMax = m_nMaxSize + (m_nMaxSize < 64 ? 32 : m_nMaxSize / 2);
				if (nIndex >= nNewMax)
				{
					nNewMax = nIndex + 1;
				}

				CHsString* pNew = (CHsString*)malloc(nNewMax * sizeof(CHsString));
				if (!pNew)
				{
					return false; // メモリ確保失敗
				}

				// std::stringは自分の中を指すポインタを持つ実装があり、reallocで移すと壊れるため、要素ごとに移す
				for (int i = 0; i < m_nMaxSize; i++)
				{
					new (&pNew[i]) CHsString(std::move(m_pData[i]));
					m_pData[i].~CHsString();
				}
				// 新規領域を初期化（placement new）
				for (int i = m_nMaxSize; i < nNewMax; i++)
				{
					new (&pNew[i]) CHsString();
				}
				free(m_pData);
				m_pData		= pNew;
				m_nMaxSize	= nNewMax;
			}
			m_pData[nIndex] = pszElement;
			if (nIndex >= m_nSize)
			{
				m_nSize = nIndex + 1;
			}
			return true;
		}

	CHsString*	m_pData;
	int			m_nSize;
	int			m_nMaxSize;
};

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CHsString::Split
// [機能]	デリミタで区切りられた文字列を分割してCHsStringArrayで返す
// [引数]	delimiter  : 区切り文字
// [戻値]	分割したCHsStringArray
// [備考]	なし
// [作成]	2026/04/25	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
inline CHsStringArray CHsString::Split(const char* delimiter) const
{
	CHsStringArray results;
	std::vector<char>	tmp(m_str.c_str(), m_str.c_str() + m_str.size() + 1);	// strtokが書き換えるので写しを使う
	char*				token	= strtok(tmp.data(), delimiter);
	while (token != NULL)
	{
		results.Add(CHsString(token));
		token	= strtok(NULL, delimiter);
	}
	return results;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [機能]	CHsArrayクラスの宣言、汎用配列、VC6のCArray互換
// [備考]	なし
// [作成]	2026/03/26	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
template <class TYPE, class ARG_TYPE = const TYPE&>
class CHsArray {
public:
	CHsArray() : m_pData(nullptr), m_nSize(0), m_nMaxSize(0), m_nGrowBy(0) {}
	~CHsArray() { RemoveAll(); }

	// 状態取得
	int GetSize() const { return m_nSize; }
	int GetCount() const { return m_nSize; }
	bool IsEmpty() const { return m_nSize == 0; }
	int GetUpperBound() const { return m_nSize - 1; }

	// サイズ調整
	void SetSize(int nNewSize, int nGrowBy = -1);
	void RemoveAll();
	void FreeExtra();

	// 要素アクセス
	TYPE GetAt(int nIndex) const
		{
			assert(nIndex >= 0 && nIndex < m_nSize);
			return m_pData[nIndex];
		}
	void SetAt(int nIndex, ARG_TYPE newElement)
		{
			assert(nIndex >= 0 && nIndex < m_nSize);
			m_pData[nIndex] = newElement;
		}
	TYPE& ElementAt(int nIndex)
		{
			assert(nIndex >= 0 && nIndex < m_nSize);
			return m_pData[nIndex];
		}

	// 演算子
	TYPE operator[](int nIndex) const { return GetAt(nIndex); }
	TYPE& operator[](int nIndex) { return ElementAt(nIndex); }

	// 追加・挿入・削除
	int Add(ARG_TYPE newElement)
		{
			int nIndex = m_nSize;
			SetAtGrow(nIndex, newElement);
			return nIndex;
		}

	void InsertAt(int nIndex, ARG_TYPE newElement, int nCount = 1);
	void RemoveAt(int nIndex, int nCount = 1);

	// メモリ直接参照
	const TYPE* GetData() const { return m_pData; }
	TYPE* GetData()				{ return m_pData; }
	TYPE& ElemntAt(int nIndex)	{ return m_pData[nIndex]; }

private:
	void SetAtGrow(int nIndex, ARG_TYPE newElement);

	TYPE*		m_pData;
	uint32_t	m_nSize;
	uint32_t	m_nMaxSize;
	uint32_t	m_nGrowBy;

	// コピー禁止 (VC6 CArrayもデフォルトはコピー不可)
	CHsArray(const CHsArray&) = delete;
	CHsArray& operator=(const CHsArray&) = delete;
};

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CHsArray<TYPE, ARG_TYPE>::SetSize(
// [機能]	なし
// [引数]	なし
// [戻値]	なし
// [備考]	なし
// [作成]	2026/03/26	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
template <class TYPE, class ARG_TYPE>
void CHsArray<TYPE, ARG_TYPE>::SetSize(int nNewSize, int nGrowBy)
{
	if (nGrowBy != -1)
	{
		m_nGrowBy = nGrowBy;
	}
	if (nNewSize == 0)
	{
		RemoveAll();
		return;
	}

	if (nNewSize <= m_nMaxSize)
	{
		if (nNewSize > m_nSize)
		{
			for (int i = m_nSize; i < nNewSize; i++) new(&m_pData[i]) TYPE();
		}
		else if (m_nSize > nNewSize)
		{
			for (int i = nNewSize; i < m_nSize; i++) m_pData[i].~TYPE();
		}
		m_nSize = nNewSize;
		return;
	}

	// メモリ拡張
	int nGrow = m_nGrowBy;
	if (nGrow == 0)
	{
		nGrow = m_nSize / 8;
		if (nGrow < 4)
		{
			nGrow = 4;
		}
	}
	int nNewMax = (nNewSize < m_nMaxSize + nGrow) ? (m_nMaxSize + nGrow) : nNewSize;

	TYPE* pNewData = (TYPE*)std::malloc(nNewMax * sizeof(TYPE));
	if (!pNewData)
	{
		return;
	}

	if (m_pData)
	{
		std::memcpy(pNewData, m_pData, m_nSize * sizeof(TYPE));
		std::free(m_pData);
	}

	for (int i = m_nSize; i < nNewSize; i++)
	{
		new(&pNewData[i]) TYPE();
	}

	m_pData		= pNewData;
	m_nSize		= nNewSize;
	m_nMaxSize	= nNewMax;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CHsArray<TYPE, ARG_TYPE>::SetAtGrow(int nIndex, ARG_TYPE newElement)
// [機能]	なし
// [引数]	なし
// [戻値]	なし
// [備考]	なし
// [作成]	2026/03/24	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
template <class TYPE, class ARG_TYPE>
void CHsArray<TYPE, ARG_TYPE>::SetAtGrow(int nIndex, ARG_TYPE newElement)
{
	if (nIndex >= m_nSize)
	{
		SetSize(nIndex + 1);
	}
	m_pData[nIndex] = newElement;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CHsArray<TYPE, ARG_TYPE>::RemoveAt(int nIndex, int nCount)
// [機能]	なし
// [引数]	なし
// [戻値]	なし
// [備考]	なし
// [作成]	2026/03/24	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
template <class TYPE, class ARG_TYPE>
void CHsArray<TYPE, ARG_TYPE>::RemoveAt(int nIndex, int nCount)
{
	assert(nIndex >= 0 && nCount >= 0 && (nIndex + nCount <= m_nSize));

	for (int i = 0; i < nCount; i++) m_pData[nIndex + i].~TYPE();

	int nMoveCount = m_nSize - (nIndex + nCount);
	if (nMoveCount > 0)
	{
		std::memmove(&m_pData[nIndex], &m_pData[nIndex + nCount], nMoveCount * sizeof(TYPE));
	}
	m_nSize -= nCount;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	CHsArray<TYPE, ARG_TYPE>::RemoveAll
// [機能]	なし
// [引数]	なし
// [戻値]	なし
// [備考]	なし
// [作成]	2026/03/24	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
template <class TYPE, class ARG_TYPE>
void CHsArray<TYPE, ARG_TYPE>::RemoveAll()
{
	if (m_pData)
	{
		for (int i = 0; i < m_nSize; i++) m_pData[i].~TYPE();
		std::free(m_pData);
		m_pData = nullptr;
	}
	m_nSize = m_nMaxSize = 0;
}

//---------------------------------------------------------------------------------------------------------------------
//	目的:	クラスの定義
//---------------------------------------------------------------------------------------------------------------------
typedef		CHsArray<uint8_t, uint8_t>			CHsByteArray;
typedef		CHsArray<uint16_t, uint16_t&>		CHsWordArray;
typedef		CHsArray<uint32_t, uint32_t&>		CHsDWordArray;
typedef		CHsArray<int, int&>					CHsIntArray;
typedef		CHsArray<int8_t, int8_t&>			CHsCharArray;
typedef		CHsArray<int16_t, int16_t&>			CHsShortArray;
typedef		CHsArray<int32_t, int32_t&>			CHsLongArray;
typedef		CHsArray<uint8_t, uint8_t>			CHsboolArray;
typedef		CHsArray<float, float&>				CHsFloatArray;
typedef		CHsArray<double, double&>			CHsDoubleArray;
typedef		CHsArray<void*, void*&>				CHsPtrArray;

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// 目的	: HsIniFileクラスヘルパ
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	StringToLong
// [機能]	共通の文字列から数値への変換補助関数 (static)
// [引数]	なし
// [戻値]	なし
// [備考]	なし
// [作成]	2026/03/22	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static bool StringToLong(const std::string& s, long long& out)
{
	if (s.empty())
	{
		return false;
	}
	char* endptr = nullptr;
	errno = 0;
	long long val = std::strtoll(s.c_str(), &endptr, 10);	// "08"等を8進数と解釈しない
	if (errno == ERANGE || endptr == s.c_str() || *endptr != '\0')
	{
		return false;
	}
	out = val;
	return true;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [関数]	StringToDouble
// [機能]	なし
// [引数]	なし
// [戻値]	なし
// [備考]	なし
// [作成]	2026/03/22	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
static bool StringToDouble(const std::string& s, double& out)
{
	if (s.empty())
	{
		return false;
	}
	char* endptr = nullptr;
	errno = 0;
	double val = std::strtod(s.c_str(), &endptr);
	if (errno == ERANGE || endptr == s.c_str() || *endptr != '\0')
	{
		return false;
	}
	out = val;
	return true;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [機能]	CHsIniFileクラスの宣言、Windows INIファイル形式のファイルから設定を読み込む
// [備考]	なし
// [作成]	2026/03/22	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
class CHsIniFile {
public:
	explicit CHsIniFile(const char* fname)
	{
		std::ifstream file(fname);
		if (!file.is_open())
		{
			return;
		}

		std::string line, current_section;
		while (std::getline(file, line)) {
			line = Trim(line);
			if (line.empty() || line[0] == ';' || line[0] == '#')
			{
				continue;
			}

			if (line[0] == '[' && line.back() == ']')
			{
				current_section = line.substr(1, line.size() - 2);
			}
			else
			{
				size_t pos = line.find('=');
				if (pos != std::string::npos)
				{
					std::string key = Trim(line.substr(0, pos));
					std::string value = StripInlineComment(Trim(line.substr(pos + 1)));
					if (!current_section.empty())
					{
						m_data[current_section][key] = value;
					}
				}
			}
		}
	}

	// 整数系ゲッター
	bool GetInt32(const char* s, const char* k, int32_t& v)  { return GetInt(s, k, v); }
	bool GetUint32(const char* s, const char* k, uint32_t& v) { return GetUint(s, k, v); }
	bool GetInt16(const char* s, const char* k, int16_t& v)  { return GetInt(s, k, v); }
	bool GetUint16(const char* s, const char* k, uint16_t& v) { return GetUint(s, k, v); }
	bool GetInt8(const char* s, const char* k, int8_t& v)	 { return GetInt(s, k, v); }
	bool GetUint8(const char* s, const char* k, uint8_t& v)   { return GetUint(s, k, v); }

	// 浮動小数点系
	bool GetFloat(const char* s, const char* k, float& v)
		{
			double d;
			if (GetDouble(s, k, d))
			{
				v = static_cast<float>(d); return true;
			}
			return false;
		}

	bool GetDouble(const char* sec, const char* key, double& val)
		{
			const std::string* s = GetValueStr(sec, key);
			if (!s)
			{
				return false;
			}
			char* endptr = nullptr;
			errno = 0;
			double tmp = std::strtod(s->c_str(), &endptr);
			if (errno == ERANGE || endptr == s->c_str() || *endptr != '\0')
			{
				return false;
			}
			val = tmp;
			return true;
		}

	// 文字列系
	bool GetString(const char* sec, const char* key, char* val, int max_len)
		{
			const std::string* s = GetValueStr(sec, key);
			if (!s || !val || max_len <= 0)
			{
				return false;
			}
			std::strncpy(val, s->c_str(), max_len - 1);
			val[max_len - 1] = '\0';
			return true;
		}

	// 整数リスト系（区切りは '/' と ',' の両対応）
	bool GetIntList(
		const char*	sec,
		const char*	key,
		int*		vals,
		int&		count,
		int			max_count,
		int			min_val,
		int			max_val,
		bool		bClip,
		bool		bStrict
	)
		{
			count = 0;
			const std::string* s = GetValueStr(sec, key);
			if (!s || !vals || max_count <= 0)
			{
				return false;
			}

			std::string str = *s;
			for (size_t i = 0; i < str.size(); i++)
			{
				if (str[i] == ',')
				{
					str[i] = '/';
				}
			}

			size_t pos = 0;
			while (pos <= str.size() && count < max_count)
			{
				size_t next = str.find('/', pos);
				std::string token = Trim(str.substr(pos, (next == std::string::npos) ? std::string::npos : next - pos));
				if (!token.empty())
				{
					long long nVal = 0;
					if (!StringToLong(token, nVal))
					{
						if (bStrict)
						{
							return false;
						}
						nVal = 0;
					}
					if (bClip)
					{
						nVal = HsClip(nVal, min_val, max_val);
					}
					vals[count++] = (int)nVal;
				}
				if (next == std::string::npos)
				{
					break;
				}
				pos = next + 1;
			}
			return true;
		}

	//-----------------------------------------------------------------------------------------------------------------
	// [関数]	GetUnusedKeys
	// [機能]	ファイルに記載があるが、一度も Get*() で参照されなかったキーの一覧を返す。
	//			設定キーの綴り・セクション誤り、廃止キーの残存検出に使う（cfg読込完了後に呼ぶ）。
	// [引数]	out	: [out] "[セクション] キー" 形式の文字列リスト（クリアしてから格納）
	// [戻値]	なし
	// [備考]	参照記録は GetValueStr() で自動収集する。本クラスはログ機構に依存しないため、
	//			警告表示は呼出側（LoadConfig 等）で行うこと。
	//-----------------------------------------------------------------------------------------------------------------
	void GetUnusedKeys(std::vector<std::string>& out) const
		{
			out.clear();
			for (const auto& sec : m_data)
			{
				auto a_it = m_accessed.find(sec.first);
				for (const auto& kv : sec.second)
				{
					if (a_it == m_accessed.end() || a_it->second.find(kv.first) == a_it->second.end())
					{
						out.push_back("[" + sec.first + "] " + kv.first);
					}
				}
			}
		}

private:
	std::map<std::string, std::map<std::string, std::string>> m_data;
	std::map<std::string, std::set<std::string>> m_accessed;	// Get*()で参照されたsec/key（未知キー検出用）

	std::string Trim(const std::string& str)
		{
			const char* ws = " \t\r\n";
			size_t start = str.find_first_not_of(ws);
			return (start == std::string::npos) ? "" : str.substr(start, str.find_last_not_of(ws) - start + 1);
		}

	std::string StripInlineComment(const std::string& str)
		{
			for (size_t i = 0; i < str.size(); i++)
			{
				if (str[i] == '#' && (i == 0 || str[i - 1] == ' ' || str[i - 1] == '\t'))
				{
					return Trim(str.substr(0, i));
				}
			}
			return str;
		}

	const std::string* GetValueStr(const char* sec, const char* key)
		{
			m_accessed[sec].insert(key);	// 参照記録（未ヒットの照会も「コードが読む既知キー」として記録）
			auto s_it = m_data.find(sec);
			if (s_it != m_data.end())
			{
				auto k_it = s_it->second.find(key);
				if (k_it != s_it->second.end())
				{
					return &(k_it->second);
				}
			}
			return nullptr;
		}

	template<typename T>
	bool GetInt(const char* sec, const char* key, T& val)
		{
			const std::string* s = GetValueStr(sec, key);
			if (!s)
			{
				return false;
			}
			char* endptr = nullptr;
			errno = 0;
			long long tmp = std::strtoll(s->c_str(), &endptr, 10);	// "08"等を8進数と解釈しない
			if (errno == ERANGE || endptr == s->c_str() || *endptr != '\0')
			{
				return false;
			}
			val = static_cast<T>(tmp);
			return true;
		}

	template<typename T>
	bool GetUint(const char* sec, const char* key, T& val)
		{
			const std::string* s = GetValueStr(sec, key);
			if (!s)
			{
				return false;
			}
			char* endptr = nullptr;
			errno = 0;
			unsigned long long tmp = std::strtoull(s->c_str(), &endptr, 10);
			if (errno == ERANGE || endptr == s->c_str() || *endptr != '\0')
			{
				return false;
			}
			val = static_cast<T>(tmp);
			return true;
		}
};

///+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	CHsLogクラスの宣言、ログ出力と標準出力を同時に行う
//	作成:	2026/03/22	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
class CHsLog {
public:
	CHsLog()	{	}
	~CHsLog() 	{	Close(); 	}

	void Open(const char* argv0, const char* dir)
		{
			std::string		ext		= "log";
			std::error_code ec;

			// 実行ファイルの絶対パスを取得
			fs::path exe_path = fs::absolute(argv0, ec);
			if (ec)
			{
				return;
			}

			// ディレクトリとファイル名（拡張子なし）を抽出
			fs::path parent_dir = exe_path.parent_path();
			std::string stem_name = exe_path.stem().string();

			// 日時文字列の作成
			std::time_t t = std::time(nullptr);
			std::tm tm = HsLocalTime(t);

			std::ostringstream oss;
			oss << std::put_time(&tm, "%Y%m%d_%H%M%S");

			// <実行パス>\log ディレクトリの作成
			fs::path log_dir = parent_dir / dir;
			if (!fs::exists(log_dir))
			{
				fs::create_directories(log_dir);
			}
			if (!fs::exists(log_dir, ec))
			{
				// ディレクトリが存在しない、かつチェック自体にエラーがない場合のみ作成
				if (!ec)
				{
					fs::create_directories(log_dir, ec);
					if (ec)
					{
						return;
					}
				}
			}
			// フルパスの組み立て
			fs::path	final_path	= log_dir / (stem_name + "_" + oss.str() + "_" + std::to_string(HsGetProcessId()) + "." + ext);	// 同時起動時の衝突防止にPIDを付与
			Flush();
			m_strFileName			= final_path.string();
		}
	bool Flush()
		{
			if (m_strBuf.IsEmpty())
			{
				m_strBuf.Empty();
				return true;
			}
			FILE*	fp = std::fopen(m_strFileName, "a"); // 追記モード
			if (!fp)
			{
				return false;
			}
			size_t written = std::fwrite(m_strBuf.GetBuffer(), 1, m_strBuf.GetLength(), fp);
			fclose(fp);
			if (written != m_strBuf.GetLength())
			{
				return false;
			}
			m_strBuf.Empty();
			return true;
		}
	void Close()
		{
			Flush();
			m_strFileName	= "";
		}
	const char* GetFileName() const
		{
			return m_strFileName.GetBuffer();
		}
	void Print(const char* sFmt, ...)
			{
				if (m_strFileName.IsEmpty())			// 出力先設定がない場合は何もしない
				{
					return;
				}
				char buf[4096]; // 1回の出力上限
				va_list args;
				va_start(args, sFmt);					// 文字列の整形
				int len = std::vsnprintf(buf, sizeof(buf), sFmt, args);
				va_end(args);
				if (len > 0)
				{
					// 標準出力へ表示 (WindowsのDOS窓/Linuxコンソール)
					std::fputs(buf, stdout);
					std::fflush(stdout);
					// ファイル出力用バッファへ追加
					m_strBuf += buf;
				}
			}
	// 現在のログファイルを destPath に移動する（パスは絶対/相対どちらでも可）
	// 親ディレクトリが無ければ作成、既存ファイルは上書き
	// rename失敗（異なるボリューム等）時は copy + remove へフォールバック（Linux想定）
	// 戻値: true=成功（m_strFileName は destPath に更新され、以降の出力は移動先へ追記される）
	//       false=失敗（m_strFileName は変更されず、出力は元ファイルへ継続）
	bool MoveTo(const char* destPath)
		{
			if (!destPath || destPath[0] == '\0')	{	return false;	}
			Flush();
			if (m_strFileName.IsEmpty())			{	return false;	}

			std::error_code ec;
			fs::path src(m_strFileName.GetBuffer());
			fs::path dst(destPath);

			fs::path dstDir = dst.parent_path();
			if (!dstDir.empty() && !fs::exists(dstDir, ec))
			{
				fs::create_directories(dstDir, ec);
				if (ec)							{	return false;	}
			}
			// 既存ファイルがあれば削除（rename上書き挙動はWin/Linuxで差があるため明示削除）
			if (fs::exists(dst, ec))
			{
				fs::remove(dst, ec);
				if (ec)							{	return false;	}
			}
			fs::rename(src, dst, ec);
			if (ec)
			{
				// クロスデバイス等で rename 失敗 → copy + remove へフォールバック
				ec.clear();
				fs::copy_file(src, dst, fs::copy_options::overwrite_existing, ec);
				if (ec)							{	return false;	}
				fs::remove(src, ec);
				// remove失敗はログ移動自体の成否には影響させない（dstは生成済み）
			}
			m_strFileName = dst.string().c_str();
			return true;
		}
private:
	CHsString			m_strFileName;
	CHsString			m_strBuf;
};

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [機能]	CHsTextOutクラスの宣言、テキスト出力をバッファリングしながら行う
// [備考]	別定義での複数ファイル出力前提
//			ファイル名設定をしなければ何もしない
//			　⇒同一コードでファイル名設定有無で出力を制御可能
// [作成]	2026/03/22	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
class CHsTextOut {
public:
	CHsTextOut()	{	}
	~CHsTextOut() 	{	Close(); 	}

	void Open(const char* fname)
		{
			Flush();
			m_strFileName	= fname;
		}
	bool Flush()
		{
			if (m_strBuf.IsEmpty())
			{
				m_strBuf.Empty();
				return true;
			}
			FILE*	fp = std::fopen(m_strFileName, "a"); // 追記モード
			if (!fp)
			{
				return false;
			}
			size_t written = std::fwrite(m_strBuf.GetBuffer(), 1, m_strBuf.GetLength(), fp);
			fclose(fp);
			if (written != m_strBuf.GetLength())
			{
				return false;
			}
			m_strBuf.Empty();
			return true;
		}
	void Close()
		{
			Flush();
			m_strFileName	= "";
		}
	const char* GetFileName() const
		{
			return m_strFileName.GetBuffer();
		}
	void Print(const char* sFmt, ...)
			{
				if (m_strFileName.IsEmpty())			// 出力先設定がない場合は何もしない
				{
					return;
				}
				char buf[4096]; // 1回の出力上限
				va_list args;
				va_start(args, sFmt);					// 文字列の整形
				int len = std::vsnprintf(buf, sizeof(buf), sFmt, args);
				va_end(args);
				if (len > 0)
				{
					m_strBuf += buf;
				}
			}
private:
	CHsString			m_strFileName;
	CHsString			m_strBuf;
};

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [機能]	CCHsConvクラスの宣言、SiftJIS↔UTF8変換
// [備考]	なし
// [作成]	2026/03/22	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
class CHsConv {
public:
	// 1. std::string を返す (最も柔軟・安全)
	static std::string SjisToUtf8(const char* pszSjis)
		{
			if (!pszSjis || *pszSjis == '\0')
			{
				return "";
			}
#ifdef _WIN32
			int nw = MultiByteToWideChar(932, 0, pszSjis, -1, nullptr, 0);
			if (nw <= 0)
			{
				return "";
			}
			std::vector<wchar_t> wbuf(nw);
			MultiByteToWideChar(932, 0, pszSjis, -1, wbuf.data(), nw);

			int n8 = WideCharToMultiByte(CP_UTF8, 0, wbuf.data(), -1, nullptr, 0, nullptr, nullptr);
			if (n8 <= 0)
			{
				return "";
			}
			std::string res(n8 - 1, '\0'); // -1 は null終端分
			WideCharToMultiByte(CP_UTF8, 0, wbuf.data(), -1, &res[0], n8, nullptr, nullptr);
			return res;
#else
			return ConvertIconv(pszSjis, "CP932", "UTF-8");
#endif
		}

	// 2. 外部バッファに書き込む (C言語スタイル)
	// 戻り値は dest そのもの。失敗時は空文字をセットして nullptr を返す
	static const char* SjisToUtf8(const char* pszSjis, char* dest, int dest_max)
		{
			if (!dest || dest_max <= 0)
			{
				return nullptr;
			}
			dest[0] = '\0';

			std::string res = SjisToUtf8(pszSjis);
			if (res.empty() && pszSjis && *pszSjis != '\0')
			{
				return nullptr;
			}

			std::strncpy(dest, res.c_str(), dest_max - 1);
			dest[dest_max - 1] = '\0';
			return dest;
		}

	// --- 同様に Utf8ToSjis も実装 ---
	static std::string Utf8ToSjis(const char* pszUtf8)
		{
			if (!pszUtf8 || *pszUtf8 == '\0')
			{
				return "";
			}
#ifdef _WIN32
			int nw = MultiByteToWideChar(CP_UTF8, 0, pszUtf8, -1, nullptr, 0);
			if (nw <= 0)
			{
				return "";
			}
			std::vector<wchar_t> wbuf(nw);
			MultiByteToWideChar(CP_UTF8, 0, pszUtf8, -1, wbuf.data(), nw);

			int ns = WideCharToMultiByte(932, 0, wbuf.data(), -1, nullptr, 0, nullptr, nullptr);
			if (ns <= 0)
			{
				return "";
			}
			std::string res(ns - 1, '\0');
			WideCharToMultiByte(932, 0, wbuf.data(), -1, &res[0], ns, nullptr, nullptr);
			return res;
#else
			return ConvertIconv(pszUtf8, "UTF-8", "CP932");
#endif
		}

	static const char* Utf8ToSjis(const char* pszUtf8, char* dest, int dest_max)
		{
			if (!dest || dest_max <= 0)
			{
				return nullptr;
			}
			dest[0] = '\0';
			std::string res = Utf8ToSjis(pszUtf8);
			if (res.empty() && pszUtf8 && *pszUtf8 != '\0')
			{
				return nullptr;
			}
			std::strncpy(dest, res.c_str(), dest_max - 1);
			dest[dest_max - 1] = '\0';
			return dest;
		}

private:
#ifndef _WIN32
	static std::string ConvertIconv(const char* src, const char* from, const char* to)
		{
			iconv_t cd = iconv_open(to, from);
			if (cd == (iconv_t)-1)
			{
				return "";
			}

			size_t in_size = std::strlen(src);
			char* in_ptr = const_cast<char*>(src);

			size_t out_max = in_size * 4 + 1;
			std::vector<char> out_buf(out_max, 0);
			char* out_ptr = out_buf.data();
			size_t out_left = out_max - 1;

			if (iconv(cd, &in_ptr, &in_size, &out_ptr, &out_left) == (size_t)-1)
			{
				iconv_close(cd);
				return "";
			}
			iconv_close(cd);
			return std::string(out_buf.data());
		}
#endif
};


//---------------------------------------------------------------------------------------------------------------------
//	目的:	クラス宣言
//---------------------------------------------------------------------------------------------------------------------
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//	目的:	CHsTextRendererで使用するGlyphBitmap構造体
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
struct GlyphBitmap {
	int width;
	int height;
	int xoff;
	int yoff;
	int advance;
	std::vector<unsigned char> bitmap;
};

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// [機能]	CHsTextRendererクラスの宣言、画像への文字列インポーズ
// [備考]	なし
// [作成]	2026/03/22	渡辺　裕朗
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
class CHsTextRenderer {
private:
	std::vector<unsigned char>				fontBuffer;
	std::unordered_map<char, GlyphBitmap>	glyphCache;
    int  									ascent_px; // ピクセル単位のアセント（上方向への伸び）
public:
	int				nImgFontHeight;				// フォント高さ（ピクセル）、0で出力なし
	int				nImgFontPosX;				// インポーズ位置起点X座標
	int				nImgFontPosY;				// インポーズ位置起点Y座標
	std::string		strText;					// インポーズする文字列
	stbtt_fontinfo	font;
	float			scale;						// フォント単位⇒ピクセル変換係数

public:
	CHsTextRenderer()	{}
	~CHsTextRenderer()	{}
	bool Init(const std::string& fontPath, int h)
		{
			nImgFontHeight = h;

			std::ifstream ifs(fontPath, std::ios::binary);
			if (!ifs)
			{
				return false;
			}

			fontBuffer.assign(
				std::istreambuf_iterator<char>(ifs),
				std::istreambuf_iterator<char>());

			if (!stbtt_InitFont(&font, fontBuffer.data(),
					stbtt_GetFontOffsetForIndex(fontBuffer.data(), 0))
			)
			{
				return false;
			}

			// 設定=========================================================================================
			// スケールを計算（ここで「高さhピクセル」に基づいた倍率が決まる）
			scale					= stbtt_ScaleForPixelHeight(&font, (float)h);
			// 垂直メトリクスを取得してアセントをピクセル化する
			int		ascent_raw;
			int		descent_raw;
			int		lineGap_raw;
			stbtt_GetFontVMetrics(&font, &ascent_raw, &descent_raw, &lineGap_raw);
			// raw値にscaleを掛けることで、実際のピクセル数としての「上方向の高さ」が出る
			this->ascent_px			= (int)(ascent_raw * scale);

			// 必要文字だけ事前キャッシュ（年月日時刻）がデフォルト=========================================
			const std::string chars	= "0123456789-+*/: ()%[],.ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz";
			for (char c : chars)
			{
				cacheGlyph(c);
			}

			return true;
		}
	void cacheGlyph(char c)
		{
			int w, h, xoff, yoff;
			unsigned char*	bmp = stbtt_GetCodepointBitmap(&font, 0, scale, c, &w, &h, &xoff, &yoff);

			int advance, lsb;
			stbtt_GetCodepointHMetrics(&font, c, &advance, &lsb);

			GlyphBitmap	g;
			g.width		= w;
			g.height	= h;
			g.xoff		= xoff;
			g.yoff		= yoff;
			g.advance	= (int)(advance * scale);
			g.bitmap.assign(bmp, bmp + w * h);

			stbtt_FreeBitmap(bmp, nullptr);

			glyphCache[c] = std::move(g);
		}
	void renderTextRow(
		uint8_t*			rowBuffer,
		int 				rowY,
		int					imgWidth,
		const std::string&	text,
		int					posX,
		int					posY,
		uint8_t				textValue = 255
	)
	{
		// 左上基準にするため、ベースラインの位置を計算
		int		cursorX		= posX;
		int		baselineY	= posY + ascent_px;

		for (char c : text)
		{
			auto it		= glyphCache.find(c);
			if (it == glyphCache.end())
			{
				continue;
			}

			const GlyphBitmap&	g	= it->second;

			// ベースラインを基準に、各文字のオフセットを適用-------------------------------------------
			int		glyphTop		= baselineY + g.yoff;
			int		glyphBottom		= glyphTop + g.height;

			// rowY の範囲チェック----------------------------------------------------------------------
			if (rowY < glyphTop || rowY >= glyphBottom)
			{
				cursorX += g.advance;
				continue;
			}

			int		glyphRow		= rowY - glyphTop;

			for (int gx = 0; gx < g.width; gx++)
			{
				// xoffも同様にcursorX（各文字の開始位置）に加算----------------------------------------
				int imgX = cursorX + g.xoff + gx;
				if (imgX < 0 || imgX >= imgWidth)
				{
					continue;
				}

				uint8_t alpha = g.bitmap[glyphRow * g.width + gx];
				if (alpha > 0)
				{
					rowBuffer[imgX] = textValue;
				}
			}
			cursorX += g.advance;
		}
	}
	void renderTextRow(uint8_t* rowBuffer, int rowY, int imgWidth, uint8_t textValue = 255)
		{
			renderTextRow(rowBuffer, rowY, imgWidth, strText, nImgFontPosX, nImgFontPosY, textValue);
		}
};
