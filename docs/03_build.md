# 構築方法

プログラムのビルドと、解析に使うデータの準備をまとめる。

1. [必要なもの](#1-必要なもの)
2. [ビルドする](#2-ビルドする)
3. [Linux でビルドする](#3-linux-でビルドする)
4. [DEMを作る](#4-demを作る)
5. [アメダスのデータを用意する](#5-アメダスのデータを用意する)
6. [行政区域を用意する](#6-行政区域を用意する)

## 1. 必要なもの

| 項目 | 内容 |
|---|---|
| Git for Windows | Git Bash を使う |
| GNU make 4 以降 | 例: `winget install ezwinports.make`。入れた後は、ターミナルを開き直す |
| Visual Studio 2022 以降 | 「C++ によるデスクトップ開発」と「Windows 用 C++ Clang ツール」。コンパイラは clang-cl |
| vcpkg | ライブラリを入れる |

ライブラリは、GDAL、NetCDF、Blosc2 を DLL で、libpng、zlib、PCRE2 を静的に使う。

```bash
git clone https://github.com/microsoft/vcpkg /c/vcpkg
cd /c/vcpkg && ./bootstrap-vcpkg.bat
./vcpkg install gdal[tools]:x64-windows netcdf-c[tools]:x64-windows blosc2:x64-windows
./vcpkg install libpng:x64-windows-static zlib:x64-windows-static pcre2:x64-windows-static
```

GDAL のビルドには時間がかかる。`tools` は、DEM を作る `gdal_translate` などを入れる指定。

GDAL に `poppler`（PDF を読む機能。GPL）を加えると、GDAL の DLL が GPL のライブラリを使うようになる。AMT には要らない。ビルドした実行ファイルを DLL ごと人に渡すつもりなら、加えないで作る。

## 2. ビルドする

Git Bash で、このリポジトリのフォルダーから実行する。

```bash
make win-rel                    # 配布用。出力は bin_win/amt.exe
make win-dev                    # テスト用。win-rel と同じオプションで、出力は bin_win/amt_dev.exe
make win-dbg                    # デバッグ用（最適化なし、デバッグ情報つき）。出力は bin_win/debug/amt.exe
make run CFG=my.cfg             # win-rel を作り、DLL の場所を PATH に加えて実行する
make clean                      # 中間ファイル（build/）を消す。実行ファイルは残る
make                            # 使い方を表示する
```

ソースを直したときは、`win-dev` で作って試すと、使っている `amt.exe` を残したまま結果や速さを比べられる。

Visual Studio の開発者用プロンプトは要らない。

### 場所の指定

| 変数 | 既定 | 内容 |
|---|---|---|
| `VCPKG_ROOT` | `C:/vcpkg` | vcpkg のフォルダー |
| `LLVM_ROOT` | 自動 | `bin/clang-cl.exe` のあるフォルダー。指定がなければ、Visual Studio の中を探す |
| `JOBS` | `8` | 同時にコンパイルする数 |
| `WSL_DISTRO` | `Ubuntu` | Linux 版に使う WSL の名前 |

make の引数か環境変数で、その都度変えられる。`D:/vcpkg`、`/d/vcpkg`、`'D:\vcpkg'` のどの書き方でもよい。

```bash
make win-rel VCPKG_ROOT=D:/vcpkg
```

毎回同じなら、リポジトリのフォルダーに `local.mk` を作って書いておく（git には入らない）。

```make
VCPKG_ROOT = D:/vcpkg
JOBS       = 16
```

### VS Code で使う

ターミナルの既定を Git Bash にする。ユーザーの設定（`settings.json`）に加える。

```json
"terminal.integrated.defaultProfile.windows": "Git Bash"
```

### 実行に必要なファイル

`amt.exe` は、vcpkg の `installed/x64-windows/bin` の DLL を使う。`make run` を使うか、このフォルダーを PATH に加えて起動する。

Visual Studio の OpenMP ランタイム `libomp140.x86_64.dll` も使う。Visual Studio を入れたPCには入っている。

座標系の定義（`proj.db`）は、実行ファイルの横の `proj` フォルダー、環境変数 `PROJ_DATA`、ビルドしたときの vcpkg の順に探す。

### ビルドの困りごと

| 症状 | 対処 |
|---|---|
| `could not open 'zlib.lib'` | 新しい vcpkg では `zs.lib` という名前。どちらも自動で選ぶので、`installed/x64-windows-static/lib` にあるかを確かめる |
| `make: command not found` | GNU make を入れて、ターミナルを開き直す |
| `clang-cl not found` | Visual Studio インストーラーで「Windows 用 C++ Clang ツール」を加える。場所が違うときは `LLVM_ROOT` を指定する |
| `libraries not found` | 1章の `vcpkg install` を行う。場所が違うときは `VCPKG_ROOT` を指定する |

## 3. Linux でビルドする

WSL2 の Ubuntu 26.04（clang++ 21、g++ 15、GDAL 3.12）で、ビルドと実行を確かめた。ほかのディストリビューションは試していない。

### 必要なもの

```bash
sudo apt install clang libomp-dev make pkg-config \
  libgdal-dev libnetcdf-dev libblosc2-dev libpng-dev zlib1g-dev libpcre2-dev
```

ライブラリの場所は `pkg-config` で調べるので、`VCPKG_ROOT` や `LLVM_ROOT` は使わない。

### ビルドと実行

Linux の端末からは、次のようにする。

```bash
make linux-rel                  # 出力は bin_linux/amt
make linux-dev                  # テスト用。linux-rel と同じオプションで、出力は bin_linux/amt_dev
make linux-dbg                  # デバッグ用。出力は bin_linux/debug/amt
make linux-rel CXX_LINUX=g++    # g++ で作る
make run CFG=my.cfg             # linux-rel を作って実行する
```

コンパイラを替えるときは、先に `make clean` で中間ファイルを消す。

`linux-rel`、`linux-dev`、`linux-dbg` は、Windows の Git Bash からも実行できる。WSL の中で同じ Makefile を呼ぶ。使う WSL の名前は `WSL_DISTRO` で変えられる。Windows での `make run` は、Windows 版を実行する。

### 設定ファイルの違い

- パスの区切りは `/` にする。`DEM_PATH`、`TERRAIN_DEM_PATH`、`RESULT_PATH`、`AMEDAS_PATH` に `\` があると、エラーで止まる。区域の `shp:` のパスも直す（こちらは警告だけで、その区域が空になる）。
- `FONT_PATH` を Linux のフォントにする。例: `/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf`
- ファイル名は大文字と小文字を区別する。アメダスのデータは、[5章](#5-アメダスのデータを用意する)のとおりの名前で置く。
- WSL から Windows のファイルを使うときは、`/mnt/c/AMT/DEM/hokkaidou_250m.tif` のように書く。区域のファイルの読込みは遅いので、WSL の中へ写した方がよい。

### Windows 版との違い

全出力、確率、オプティカルフロー、補間の評価、観測網の特性の5つの設定で、同じ入力の出力を比べた。

| 出力 | 結果 |
|---|---|
| 統計のテキスト | 一致（実行日時とパスを書く概要とログを除く） |
| 気温の PNG、GeoTIFF、GRD | 約458万画素のうち0から5画素で、最小の1段階だけ違う |
| フロー、発散 | 1枚に数十画素以下で、最大 0.013 違う |
| NetCDF | 度数が1つずれる所と、小数の最後の桁の違いがわずかにある |

違いは、数学関数と小数の丸めによる。テキストの改行は、Windows 版が CR LF、Linux 版が LF になる。

## 4. DEMを作る

### 必要な形

| 項目 | 内容 |
|---|---|
| 形式 | GDAL で読める1バンドのラスター（GeoTIFF など） |
| 座標 | 緯度経度（度）。上が北 |
| 値 | 標高 [m] |
| 海 | NoData の値を `-9999` にする。**`-9998` 以下のメッシュを海とみなす** |

解析の範囲とメッシュの大きさは、この DEM で決まる。陸のメッシュだけを計算するので、海が広くても計算時間はほとんど増えない。

### 手順

国土地理院の[基盤地図情報ダウンロードサービス](https://service.gsi.go.jp/kiban/)（利用者登録が必要）の「数値標高モデル」から作る。250m から 50m のメッシュなら、10m メッシュ（DEM10B）だけで足りる。

1. 必要な範囲の `FG-GML-*-DEM10B-*.zip` を、1つのフォルダーに置く。解凍しない。

2. 1次メッシュごとの GeoTIFF にする。

   ```bash
   export PATH="/c/vcpkg/installed/x64-windows/tools/gdal:/c/vcpkg/installed/x64-windows/bin:$PATH"
   export PROJ_DATA='C:\vcpkg\installed\x64-windows\share\proj'
   pip install numpy tifffile
   python scripts/conv_10m_dem.py 'C:\AMT\DEM10B\SRC' 'C:\AMT\DEM10B\CNV'
   ```

   QGIS の QuickDEM4JP プラグインなど、ほかの道具で GeoTIFF にしてもよい。

3. 1つの仮想ファイル（VRT）にまとめる。

   ```bash
   gdalbuildvrt -allow_projection_difference -srcnodata -9999 -vrtnodata -9999 \
     C:/AMT/DEM/all_japan.vrt C:/AMT/DEM10B/CNV/*.tiff
   ```

   5m メッシュ（DEM5A）もあるときは、それぞれの VRT を作り、`5A` を先、`10B` を後の順にまとめる。後に書いた方が上に重なるので、5m を優先したいときは `10B`、`5A` の順にする。

4. 範囲とメッシュの大きさを決めて切り出す。

   ```bash
   # 北海道 250m
   gdal_translate -of GTiff -r average \
     -projwin 139.0 46.0 146.0 41.3333 \
     -tr 0.0031707 0.0022495 \
     -co COMPRESS=LZW -co TILED=YES \
     C:/AMT/DEM/all_japan.vrt C:/AMT/DEM/hokkaidou_250m.tif
   ```

   `-projwin` は、左上の経度、左上の緯度、右下の経度、右下の緯度。日本全国、北海道、長野、群馬、九州などの値は [MakeDEM.md](../MakeDEM.md) にある。

### メッシュの大きさ（-tr）の決め方

1度の長さから計算する。緯度 φ、メッシュ D [m] のとき、

- 緯度の幅 ≒ D ÷ 111,000
- 経度の幅 ≒ D ÷ (111,320 × cos φ)

北緯44度で 250m なら、緯度 0.00225、経度 0.00312。日本全国のように南北に広い範囲では、北と南で東西の長さが変わる。

### 確かめる

```bash
gdalinfo -stats C:/AMT/DEM/hokkaidou_250m.tif
```

`NoData Value=-9999`、`STATISTICS_MINIMUM` が海を含まない値（0付近）になっていればよい。解析のときに `OUTPUT_GEOTIFF.BASE = 1` にすると、海と陸の判定などの確認用の GeoTIFF が出る。

### 地形補正用の DEM

`TERRAIN_CORR` を使うときだけ要る（[02の8章](02_special_features.md#8-地形による補正)）。50m メッシュで、解析範囲の外の観測点も入るように一回り広く切り出す。

## 5. アメダスのデータを用意する

気象庁のアメダス観測年報の、2000年以前のバイナリ形式を読む。**データはこのリポジトリに含まれない。** 新しい年のデータや、CSV で手に入れたデータは、この形式に直して使う。

### 置き方

```
<AMEDAS_PATH>\
  2024\
    AMD2024.01              … 2024年1月の時別値
    AMD2024.02
    STNIDX\IDX\IDX2024.01   … 2024年1月の観測点の一覧
    STNIDX\IDX\IDX2024.02
```

### 観測点の一覧（IDX）

1点54バイトの文字データ。観測点の数だけ続く。数字は空白か0で桁をそろえる。

| 位置 | 長さ | 内容 |
|---:|---:|---|
| 0 | 5 | 観測所番号 |
| 5 | 14 | 名称（漢字、Shift_JIS） |
| 19 | 11 | 名称（カタカナ） |
| 30 | 7 | 略称（カタカナ） |
| 37 | 2 | 緯度 [度] |
| 39 | 3 | 緯度 [0.1分] |
| 42 | 3 | 経度 [度] |
| 45 | 3 | 経度 [0.1分] |
| 48 | 4 | 標高 [m] |
| 52 | 2 | 改行（CR LF） |

### 時別値（AMD）

1点1日で256バイト。リトルエンディアンで、詰め物はない。

| 位置 | 型 | 内容 |
|---:|---|---|
| 0 | int16 | 256（固定） |
| 2 | int32 | 観測所番号 |
| 6 | int16 | 種別（1: 雨量だけ、4: 4要素） |
| 8 | int16 × 3 | 年、月、日 |
| 14 | 8バイト × 24 | 1時から24時の時別値 |
| 206 | int16 × 17 | 日別値。AMT は使わない |
| 240 | 16バイト | 予備 |

時別値の8バイト:

| 位置 | 型 | 内容 | 欠測 |
|---:|---|---|---:|
| 0 | int16 | 降水量 [1mm] | 32767 |
| 2 | uint8 | 風向（16方位） | 255 |
| 3 | uint8 | 風速 [m/s] | 255 |
| 4 | int16 | 日照時間 [0.1時間] | 32767 |
| 6 | int16 | **気温 [0.1℃]** | 32767 |

AMT が使うのは気温だけなので、ほかは欠測の値でよい。時別値は、気象庁の1時を先頭に、24時を末尾に入れる。24時が翌日の0時と書かれているデータ（気象庁の CSV など）は、前の日の末尾に入れる。

AMT は先頭の値を0時、末尾の値を23時として扱う。そのため、設定と出力の時刻は、観測の時刻より1時間早い（AMT の0時は、観測の1時）。

Python で作る例:

```python
import struct

def day_record(station, year, month, day, temps):
    """temps は1時から24時の気温[℃]。欠測は None"""
    rec = struct.pack("<hihhhh", 256, station, 4, year, month, day)
    for t in temps:
        rec += struct.pack("<hBBhh", 32767, 255, 255, 32767, 32767 if t is None else round(t * 10))
    return rec + struct.pack("<17h", *[32767] * 17) + bytes(16)      # 合計256バイト
```

## 6. 行政区域を用意する

市区町村ごとに集計するときだけ要る。[国土数値情報](https://nlftp.mlit.go.jp/ksj/)の「行政区域データ」（N03）のシェープファイルを使う。

全国版をそのまま使える。ファイルを小さくしたいときは、使う地方だけを切り出す。北海道（市区町村コードが `01` で始まる）の例:

```bash
ogr2ogr -lco ENCODING=UTF-8 -where "N03_007 LIKE '01%'" \
  C:/AMT/GIS/N03_hokkaido.shp C:/AMT/GIS/N03-20250101.shp
```

北海道の32の区域を作る時間は、全国版でも切り出したものでも約2秒だった。集計の結果は同じになる。
