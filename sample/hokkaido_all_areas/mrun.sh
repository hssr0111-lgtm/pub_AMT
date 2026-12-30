#!/usr/bin/env bash
# AMT の見本: 北海道の全市区町村を、32区域ずつ6回に分けて解析し、結果を1つにまとめる
# Windows の Git Bash と、Linux の両方で使える。考え方と、設定ファイルの直し方は README.md にある
#
# 使い方:  bash mrun.sh
# 保存するとき: 文字コードは UTF-8、改行は LF

# ---- [1] 場所。自分の環境に合わせて直す -------------------------------------
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# AMT のフォルダー。このファイルをほかの場所へ写したときは、全部の場所を書く
AMT_ROOT="$HERE/../.."
# 設定ファイルのフォルダー
CFG_DIR="$HERE"
if [ "$(uname -s)" = Linux ]
then
	AMT_EXE="$AMT_ROOT/bin_linux/amt"
	# 結果のフォルダー。設定ファイルの RESULT_PATH と同じにする
	RESULT_DIR="$HOME/AMT/Result/hokkaido_all_areas"
	PYTHON=python3
else
	AMT_EXE="$AMT_ROOT/bin_win/amt.exe"
	RESULT_DIR="C:/AMT/Result/hokkaido_all_areas"
	PYTHON=python
	# 実行に使う DLL（vcpkg）のフォルダー
	export PATH="/c/vcpkg/installed/x64-windows/bin:$PATH"
fi

# ---- [2] 動作 ----------------------------------------------------------------
STOP_ON_ERROR=1		# 1: 失敗したら残りを実行しない、0: 次へ進む
RUN_MERGE=1			# 1: 最後に結果をまとめる（Python、numpy、netCDF4 が要る）、0: まとめない

# ---- [3] 実行する設定ファイル。上から順に1つずつ実行する -----------------------
# 途中からやり直すときは、終わった行の先頭に # を付ける
# ほかの設定の連続実行に使うときは、この一覧を入れ替え、RUN_MERGE を 0 にする
CFG_LIST=(
	hok_allmuni_p01.cfg
	hok_allmuni_p02.cfg
	hok_allmuni_p03.cfg
	hok_allmuni_p04.cfg
	hok_allmuni_p05.cfg
	hok_allmuni_p06.cfg
	hok_centroid.cfg
)
# 名前の合うものを全部実行するときは、上の代わりに次の行を使う
# CFG_LIST=($(cd "$CFG_DIR" && ls hok_*.cfg))

# ---- ここから下は、直さなくてよい ---------------------------------------------
if [ ! -f "$AMT_EXE" ]
then
	echo "実行ファイルがありません: $AMT_EXE"
	exit 1
fi
# 解析が終わってから結合に失敗しないよう、先に調べる
if [ $RUN_MERGE -eq 1 ] && ! "$PYTHON" -c 'import numpy, netCDF4'
then
	echo "エラー: 結合に必要な Python、numpy、netCDF4 がそろっていません。導入するか、RUN_MERGE を 0 にしてください"
	exit 1
fi

n_ok=0
n_ng=0
for name in "${CFG_LIST[@]}"
do
	cfg="$CFG_DIR/$name"
	echo
	echo "[開始] $(date '+%Y/%m/%d %H:%M:%S')  $cfg"
	if [ -f "$cfg" ]
	then
		"$AMT_EXE" "$cfg"
		rc=$?			# 0: 完了、1: 失敗、2: 一部だけ完了
	else
		echo "設定ファイルがありません"
		rc=1
	fi
	echo "[終了] $(date '+%Y/%m/%d %H:%M:%S')  終了コード $rc"
	if [ $rc -eq 0 ]
	then
		n_ok=$((n_ok + 1))
	else
		n_ng=$((n_ng + 1))
		if [ $STOP_ON_ERROR -eq 1 ]
		then
			break
		fi
	fi
done
echo
echo "[結果] 完了 $n_ok 件、失敗または一部だけ完了 $n_ng 件"
if [ $n_ng -gt 0 ]
then
	exit 1
fi

# ---- [4] 6回分の結果を、年月×市区町村の表にまとめる ----------------------------
if [ $RUN_MERGE -eq 1 ]
then
	echo "[結合] $RESULT_DIR/merge"
	cp "$CFG_DIR/hok_allmuni_manifest.tsv" "$RESULT_DIR/" || exit 1
	"$PYTHON" "$AMT_ROOT/tools/make_area_merge.py" "$RESULT_DIR" "$RESULT_DIR/merge" HOK250_ALLMUNI_P || exit 1
fi
exit 0
