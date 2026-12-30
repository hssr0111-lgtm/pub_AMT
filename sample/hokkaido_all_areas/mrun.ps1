# AMT の見本: 北海道の全市区町村を、32区域ずつ6回に分けて解析し、結果を1つにまとめる
# 考え方と、設定ファイルの直し方は README.md にある
#
# 使い方:  powershell -ExecutionPolicy Bypass -File mrun.ps1
# 保存するとき: 文字コードは UTF-8（BOM付き）。BOM がないと、Windows PowerShell では日本語が化ける

# ---- [1] 場所。自分の環境に合わせて直す -------------------------------------
# AMT のフォルダー。このファイルをほかの場所へ写したときは、'C:\AMT\src' のように全部の場所を書く
$AmtRoot   = Join-Path $PSScriptRoot '..\..'
# 実行に使う DLL（vcpkg）のフォルダー
$DllDir    = 'C:\vcpkg\installed\x64-windows\bin'
# 設定ファイルのフォルダー
$CfgDir    = $PSScriptRoot
# 結果のフォルダー。設定ファイルの RESULT_PATH と同じにする
$ResultDir = 'C:\AMT\Result\hokkaido_all_areas'

# ---- [2] 動作 ----------------------------------------------------------------
$StopOnError = $true	# $true: 失敗したら残りを実行しない、$false: 次へ進む
$RunMerge    = $true	# $true: 最後に結果をまとめる（Python、numpy、netCDF4 が要る）

# ---- [3] 実行する設定ファイル。上から順に1つずつ実行する -----------------------
# 途中からやり直すときは、終わった行の先頭に # を付ける
# ほかの設定の連続実行に使うときは、この一覧を入れ替え、$RunMerge を $false にする
$CfgList = @(
	'hok_allmuni_p01.cfg'
	'hok_allmuni_p02.cfg'
	'hok_allmuni_p03.cfg'
	'hok_allmuni_p04.cfg'
	'hok_allmuni_p05.cfg'
	'hok_allmuni_p06.cfg'
	'hok_centroid.cfg'
)
# 名前の合うものを全部実行するときは、上の代わりに次の行を使う
# $CfgList = (Get-ChildItem $CfgDir -Filter 'hok_*.cfg' | Sort-Object Name).Name

# ---- ここから下は、直さなくてよい ---------------------------------------------
[Console]::OutputEncoding = New-Object System.Text.UTF8Encoding $false
$env:PATH = "$DllDir;$env:PATH"
$AmtExe = Join-Path $AmtRoot 'bin_win\amt.exe'
if (-not (Test-Path -LiteralPath $AmtExe))
{
	Write-Host "実行ファイルがありません: $AmtExe"
	exit 1
}
if ($RunMerge)
{
	# 解析が終わってから結合に失敗しないよう、先に調べる
	$rc = 1
	if (Get-Command python -ErrorAction SilentlyContinue)
	{
		& python -c 'import numpy, netCDF4'
		$rc = $LASTEXITCODE
	}
	if ($rc -ne 0)
	{
		Write-Host 'エラー: 結合に必要な Python、numpy、netCDF4 がそろっていません。導入するか、$RunMerge を $false にしてください'
		exit 1
	}
}

$nOk = 0
$nNg = 0
foreach ($name in $CfgList)
{
	$cfg = Join-Path $CfgDir $name
	Write-Host "`n[開始] $(Get-Date -Format 'yyyy/MM/dd HH:mm:ss')  $cfg"
	if (Test-Path -LiteralPath $cfg)
	{
		& $AmtExe $cfg
		$rc = $LASTEXITCODE		# 0: 完了、1: 失敗、2: 一部だけ完了
	}
	else
	{
		Write-Host '設定ファイルがありません'
		$rc = 1
	}
	Write-Host "[終了] $(Get-Date -Format 'yyyy/MM/dd HH:mm:ss')  終了コード $rc"
	if ($rc -eq 0)
	{
		$nOk++
	}
	else
	{
		$nNg++
		if ($StopOnError)
		{
			break
		}
	}
}
Write-Host "`n[結果] 完了 $nOk 件、失敗または一部だけ完了 $nNg 件"
if ($nNg -gt 0)
{
	exit 1
}

# ---- [4] 6回分の結果を、年月×市区町村の表にまとめる ----------------------------
if ($RunMerge)
{
	$out = Join-Path $ResultDir 'merge'
	Write-Host "[結合] $out"
	Copy-Item -LiteralPath (Join-Path $CfgDir 'hok_allmuni_manifest.tsv') -Destination $ResultDir -Force -ErrorAction Stop
	& python (Join-Path $AmtRoot 'tools\make_area_merge.py') $ResultDir $out 'HOK250_ALLMUNI_P'
	exit $LASTEXITCODE
}
exit 0
