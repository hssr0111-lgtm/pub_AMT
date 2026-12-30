@echo off
rem AMT sample: all 188 municipalities of Hokkaido in 6 runs of 32 areas.
rem Japanese notes for [1] - [4] are at the END of this file. See README.md too.
rem (Keep this part ASCII only. cmd.exe misreads UTF-8 comments.)
chcp 65001 > nul
setlocal

rem ---- [1] paths ------------------------------------------------------------
set "AMT_ROOT=%~dp0..\.."
set "DLL_DIR=C:\vcpkg\installed\x64-windows\bin"
set "CFG_DIR=%~dp0."
set "RESULT_DIR=C:\AMT\Result\hokkaido_all_areas"

rem ---- [2] options ------------------------------------------------------------
set "STOP_ON_ERROR=1"
set "RUN_MERGE=1"

rem ---- setup (no need to edit) ------------------------------------------------
set "AMT_EXE=%AMT_ROOT%\bin_win\amt.exe"
set "PATH=%DLL_DIR%;%PATH%"
set /a N_OK=0
set /a N_NG=0
if not exist "%AMT_EXE%" (
	echo amt.exe not found: "%AMT_EXE%"
	exit /b 1
)
if "%RUN_MERGE%"=="1" (
	python -c "import numpy, netCDF4" || (
		echo [ERROR] Python with numpy and netCDF4 is required to merge. Install them, or set RUN_MERGE=0.
		exit /b 1
	)
)

rem ---- [3] cfg files to run, from top to bottom -------------------------------
call :RUN "hok_allmuni_p01.cfg"
call :RUN "hok_allmuni_p02.cfg"
call :RUN "hok_allmuni_p03.cfg"
call :RUN "hok_allmuni_p04.cfg"
call :RUN "hok_allmuni_p05.cfg"
call :RUN "hok_allmuni_p06.cfg"
call :RUN "hok_centroid.cfg"

echo.
echo [RESULT] complete: %N_OK%  failed or partial: %N_NG%
if %N_NG% gtr 0 exit /b 1
if not "%RUN_MERGE%"=="1" exit /b 0

rem ---- [4] merge the 6 results into one table ----------------------------------
echo [MERGE] "%RESULT_DIR%\merge"
copy /y "%CFG_DIR%\hok_allmuni_manifest.tsv" "%RESULT_DIR%\" > nul || exit /b 1
python "%AMT_ROOT%\tools\make_area_merge.py" "%RESULT_DIR%" "%RESULT_DIR%\merge" HOK250_ALLMUNI_P || exit /b 1
exit /b 0

rem ---- :RUN  run one cfg (no need to edit) ------------------------------------
:RUN
if %STOP_ON_ERROR% equ 1 if %N_NG% gtr 0 exit /b 1
set "CFG=%CFG_DIR%\%~1"
echo.
echo [START] %DATE% %TIME%  "%CFG%"
if not exist "%CFG%" (
	echo [END]   cfg not found
	set /a N_NG+=1
	exit /b 1
)
"%AMT_EXE%" "%CFG%"
set "RC=%ERRORLEVEL%"
echo [END]   %DATE% %TIME%  exit code %RC%
if %RC% equ 0 (
	set /a N_OK+=1
) else (
	set /a N_NG+=1
)
exit /b %RC%

=============================================================================
 ここから下は説明。cmd はここまで進まないので、日本語で書いてよい。
 上の命令の部分には、日本語のコメントを書かない（文字の区切りを読み違えて、
 コメントの途中を命令として実行することがある）。
=============================================================================

北海道の全市区町村を、32区域ずつ6回に分けて解析し、結果を1つにまとめる。
考え方と、設定ファイルの直し方は README.md にある。
文字コードは UTF-8、改行は CR LF で保存する。

[1] 場所
  AMT_ROOT    AMT のフォルダー。%~dp0 は、このファイルのあるフォルダー。
              ほかの場所へ写したときは C:\AMT\src のように全部の場所を書く。
  DLL_DIR     実行に使う DLL（vcpkg）のフォルダー。
  CFG_DIR     設定ファイルのフォルダー。
  RESULT_DIR  結果のフォルダー。設定ファイルの RESULT_PATH と同じにする。
              ここでは最後に \ を付けない。

[2] 動作
  STOP_ON_ERROR  1: 失敗したら残りを実行しない   0: 次へ進む
  RUN_MERGE      1: 最後に結果をまとめる（Python、numpy、netCDF4 が要る。
                    ないときは、解析を始める前にエラーで止まる）
                 0: まとめない

[3] 実行する設定ファイル
  上から順に1つずつ実行する。
  ・増やすとき        call :RUN "名前.cfg" の行を加える。
  ・途中からやり直すとき  終わった行の先頭に rem を付ける。
  ・ほかの設定の連続実行に使うとき  この行を入れ替え、RUN_MERGE を 0 にする。

[4] 結果をまとめる
  6回分の結果を、年月×市区町村の表にする。出力は RESULT_DIR の merge。

画面の表示を残すときは、mrun.bat > mrun.log 2>&1 のようにする。
終了コードは、0: 全部完了、1: 失敗か、一部だけ完了のものがある。
