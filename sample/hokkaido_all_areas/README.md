# 北海道の全市区町村を区域として解析する見本

AMT に一度に指定できる区域は32まで。この見本は、北海道の188市区町村（札幌市は区ごと）を**32ずつ6つの設定に分けて続けて実行し、結果を1つの表にまとめる**。33以上の区域を扱うときの、ひな形として使える。

![分割の様子と、結合した結果](all_areas.png)

## 1. 考え方

```mermaid
flowchart LR
    S[行政区域 188] --> G[32ずつ分ける]
    G --> P1[p01.cfg<br>32区域]
    G --> P2[p02.cfg<br>32区域]
    G --> PX[p03 ～ p05]
    G --> P6[p06.cfg<br>28区域]
    P1 --> A[AMT を<br>1つずつ実行]
    P2 --> A
    PX --> A
    P6 --> A
    A --> M[make_area_merge.py]
    M --> T[年月 × 188区域の表]
```

- **6つの設定で違うのは、2か所だけ。** `FILE_KEY_ST`（結果の名前）と `[AREA]`（区域）。期間、補間方法、閾値などは、全部同じにする。違うと、結合した表の中で条件がそろわなくなる。

  | ファイル | `FILE_KEY_ST` | `[AREA]` |
  |---|---|---|
  | `hok_allmuni_p01.cfg` | `HOK250_ALLMUNI_P01` | 1～32番目（札幌市中央区～） |
  | `hok_allmuni_p02.cfg` | `HOK250_ALLMUNI_P02` | 33～64番目 |
  | … | … | … |
  | `hok_allmuni_p06.cfg` | `HOK250_ALLMUNI_P06` | 161～188番目（28区域） |

- **気温の計算は、毎回同じことを繰り返す。** 分けるのは集計だけなので、「全域」の値は6回とも同じになる。時間は、およそ6倍かかる。
- **区域と関係のない解析は、別の設定で1回だけ行う。** 等温線の重心は区域を使わないので、6つの設定では止めて（`CENTROID = 0`）、`hok_centroid.cfg` に分けた。
- **どの区域が何番の設定にあるかは、対応表に書く。** `hok_allmuni_manifest.tsv` がそれで、結合のときに使う。

## 2. ファイル

| ファイル | 内容 |
|---|---|
| `hok_allmuni_p01.cfg` ～ `p06.cfg` | 区域を分けた設定。気温統計、ヒストグラム、閾値の統計と確率 |
| `hok_centroid.cfg` | 等温線の重心だけの設定（1月だけ、16地点） |
| `hok_allmuni_manifest.tsv` | 区域の番号、名前、市区町村コードと、設定ファイルの対応表 |
| `mrun.bat`、`mrun.ps1`、`mrun.sh` | 続けて実行し、最後に結合する。**3つとも同じ働きなので、使う端末に合わせて1つを選ぶ** |

設定は、北海道 250m メッシュ、Ordinary Kriging（`METHOD = 7`）、地形補正あり（`TERRAIN_CORR = 1`）、1979～2025年の1、2、3、12月。補間方法や期間は、目的に合わせて変えてよい。

## 3. 準備

1. AMT をビルドし、DEM、アメダスのデータ、行政区域を用意する（[構築方法](../../docs/03_build.md)）。DEM は、解析用と地形補正用の2つが要る。行政区域は、北海道だけを切り出した `N03_hokkaido.shp` を使う。
2. 結合には Python と numpy、netCDF4 が要る。Windows では `pip install numpy netCDF4`、Ubuntu では `sudo apt install python3-numpy python3-netcdf4` で入る。ないときは、解析を始める前にエラーで止まる。結合しないなら、スクリプトの `RUN_MERGE` を 0（PowerShell では `$RunMerge` を `$false`）にすれば要らない。
3. このフォルダーを写して、設定ファイルのパスを直す。見本は、データが `C:\AMT` の下にあるものとして書いてある。

   | 使うもの | 見本のパス |
   |---|---|
   | DEM | `C:\AMT\DEM\hokkaidou_250m.tif`、`hokkaidou_ref_terrain_50m.tif` |
   | アメダス | `C:\AMT\AMeDAS\` |
   | 行政区域 | `C:\AMT\GIS\N03_hokkaido.shp` |
   | 結果 | `C:\AMT\Result\hokkaido_all_areas\` |

区域の行にもパスがあるので、7つのファイルをまとめて置き換える。例では、`D:\weather` に変える。

PowerShell:

```powershell
Get-ChildItem *.cfg | ForEach-Object {
    $t = [IO.File]::ReadAllText($_.FullName)
    [IO.File]::WriteAllText($_.FullName, $t.Replace('C:\AMT\', 'D:\weather\'))
}
```

Git Bash:

```bash
sed -i 's#C:\\AMT\\#D:\\weather\\#g' *.cfg
```

Linux（区切りを `/` に変え、フォントも置き換える。例では `/home/me/AMT`）:

```bash
sed -i -e '/C:\\AMT/s#\\#/#g' -e 's#C:/AMT#/home/me/AMT#g' \
  -e 's#C:/Windows/Fonts/arial.ttf#/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf#' *.cfg
```

**最初は、短い期間で試す。** 全部の期間では何時間もかかる。2024年1月だけにする例:

```powershell
# PowerShell
Get-ChildItem *.cfg | ForEach-Object {
    $t = [IO.File]::ReadAllText($_.FullName)
    $t = $t -replace '(?m)^MULTI_YEAR .*?=[^#\r\n]*', 'MULTI_YEAR = 2024/2024 '
    $t = $t -replace '(?m)^MULTI_MONTH .*?=[^#\r\n]*', 'MULTI_MONTH = 1 '
    [IO.File]::WriteAllText($_.FullName, $t)
}
```

```bash
# Git Bash、Linux
sed -i -e 's/^MULTI_YEAR [^#]*/MULTI_YEAR = 2024\/2024 /' -e 's/^MULTI_MONTH [^#]*/MULTI_MONTH = 1 /' *.cfg
```

## 4. 実行

スクリプトの `[1]` の場所を直す。`RESULT_DIR`（結果のフォルダー）は、設定ファイルの `RESULT_PATH` と同じにする。

| 端末 | 実行のしかた | 直し方の説明 |
|---|---|---|
| コマンドプロンプト | `mrun.bat` | ファイルの末尾 |
| PowerShell | `powershell -ExecutionPolicy Bypass -File mrun.ps1` | 各行のそば |
| Git Bash、Linux | `bash mrun.sh` | 各行のそば |

動きは、次のとおり。

1. 設定ファイルを上から順に1つずつ実行する。AMT は CPU を全部使うので、同時に実行しても速くならない。
2. 1つでも失敗したら、そこで止める。`STOP_ON_ERROR` で、止めずに進めることもできる。
3. 全部終わったら、対応表を結果のフォルダーへ写し、`tools/make_area_merge.py` で結合する。

**途中からやり直すとき**は、一覧の中の終わった行をコメントにする。失敗した設定は、その結果（`HOK250_ALLMUNI_P03_…` など）を消してから実行する。残っていると、テキストが前の結果の後ろに追記される。

時間の目安（Ryzen 9 7940HS）: 2024年1月だけなら、7つの設定と結合で約1分15秒。1979～2025年の4か月ずつでは、以前の版で1つの設定に約19分、6つで約2時間だった。結果は全部で約3.5GBになる。

## 5. 結果

| 場所 | 内容 |
|---|---|
| `HOK250_ALLMUNI_P01_…` ～ `P06_…` | 設定ごとの結果。形式は[出力の形式](../../docs/07_output.md) |
| `HOK250_CENTROID_…_bound_centroid.nc` | 等温線の重心 |
| `merge/temp/` | 気温の平均、最低、最高、中央値、5、10、90、95パーセンタイル |
| `merge/threshold/` | 閾値を下回った（以上の）面積、時刻数、出現と消滅の回数 |
| `merge/prob/`、`merge/prob_hist/` | 閾値の確率の平均、最大、分布 |
| `merge/meta/` | 列の並び、区域の陸のメッシュ数、元のファイルの一覧 |

結合した表は、1行が1か月、1列が1区域のタブ区切り。表計算ソフトで、そのまま開ける。平均気温（`temp_avg`）の例:

| year | month | 全域 | 札幌市中央区 | 札幌市北区 | 札幌市東区 | … |
|---:|---:|---:|---:|---:|---:|---|
| 2024 | 1 | -6.6403 | -3.3539 | -2.7503 | -2.8451 | … |

それぞれの表の詳しい説明は [make_area_merge.md](../../tools/make_area_merge.md)。

## 6. 区域や条件を変える

補間方法や閾値などを変えるときは、`hok_allmuni_p01.cfg` だけを直し、6つの設定と対応表を作り直すと、条件の食い違いが起きない。`FILE_KEY_ST` と `[AREA]` だけが差し替わる。

```bash
python scripts/make_hok_area_cfg_passes.py --base-cfg C:/AMT/work/hok_allmuni_p01.cfg \
  --out-dir C:/AMT/work/new --source-shp 'C:\AMT\GIS\N03_hokkaido.shp'
```

`--add-sapporo-aggregate` を付けると、札幌市全体も1つの区域として加わる。

このスクリプトは、北海道専用。ほかの地域では、`[AREA]` を手で書いて32ごとに分け、同じ形の対応表を作る。対応表のファイル名は、`hok_allmuni_manifest.tsv` のままにする（結合の道具が、この名前で読む）。
