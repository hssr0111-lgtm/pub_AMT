# cnv_bcen_nc2gpx.py 仕様

`bound_centroid.nc` から境界面重心のGPXファイルを作成する。

GPXはQGISなどで時系列軌跡として確認するための可視化用出力とする。数値解析は別スクリプトで行う前提。

---

## 入力

`bound_centroid.nc`

主に以下の変数を使用する。

| 変数 | 内容 |
|---|---|
| `time` | Unix秒（日本時間の年月日時をUTCとみなした値） |
| `threshold` | 閾値温度 |
| `target_id` | target番号。全域は0、POIは1始まり |
| `target_name` | target名。全域は「全域」 |
| `centroid_lat` / `centroid_lon` | 境界面重心の緯度経度 |
| `centroid_x_px` / `centroid_y_px` | 境界面重心のピクセル座標 |
| `pixel_count` | 境界面ピクセル数 |
| `min_x_px` / `max_x_px` / `min_y_px` / `max_y_px` | 外接矩形 |
| `width_px` / `height_px` | 外接矩形サイズ |
| `valid_flag` | 有効フラグ |

---

## 出力

NCファイル格納先配下に `GPX` フォルダを作成し、GPXを出力する。

```text
<ncファイル格納先>\GPX\
```

GPXは以下の単位で分割する。

```text
1閾値 × 1 target × 1期間 = 1 GPX
```

ファイル名:

```text
<ncファイル名拡張子除き>_<閾値温度>_<target名>_<期間・オプション>.gpx
```

例:

```text
HOK250_1979-2025_1-2-3-12_bound_centroid_m20C_全域_1999冬_h22.gpx
```

閾値温度のファイル名表記:

| 閾値 | 表記 |
|---|---|
| `-20` | `m20C` |
| `-5` | `m05C` |
| `0` | `p00C` |
| `5` | `p05C` |
| `10` | `p10C` |

Windowsファイル名で使用できない文字は `_` に置換する。日本語名は保持する。

---

## GPX構成

- 1ファイルに1つの `<trk>` を出力する。
- 月ごとに `<trkseg>` を分ける。
- 各点は `<trkpt>` として出力する。
- `<time>` は日本時間（`+09:00` 付き）のISO8601形式。
- `<desc>` に以下の補助情報を格納する。

```text
source
threshold
target_id
target_name
pixel_count
centroid_x_px
centroid_y_px
bbox_min_x
bbox_max_x
bbox_min_y
bbox_max_y
bbox_width
bbox_height
segment_ym
```

---

## 除外条件

以下の点はGPXに出力しない。

| 条件 | 内容 |
|---|---|
| `valid_flag == 0` | 無効データ |
| `pixel_count < --min-pixels` | 境界面ピクセル数が小さいデータ |
| 緯度経度がNaNまたは範囲外 | 異常座標 |

---

## 引数

| 引数 | 必須 | 内容 |
|---|---|---|
| `--nc` | 必須 | 入力 `bound_centroid.nc` |
| `--threshold` | 必須 | 閾値指定。単独、複数、範囲指定に対応 |
| `--target` | 任意 | target_id指定。既定は `0` |
| `--ym` | 任意 | 特定年月 `YYYYMM` |
| `--year` | 任意 | 特定年 |
| `--months` | 任意 | 対象月。`12/1/2/3` のような年跨ぎ指定も可能 |
| `--hours` | 任意 | 出力対象時刻 |
| `--step` | 任意 | 期間・時刻抽出後のN点間引き |
| `--min-pixels` | 任意 | 出力する最小境界面ピクセル数。既定は1 |

`--ym` と `--year` は同時指定できない。

---

## 閾値指定

### 単独指定

```bat
--threshold -10
```

### 複数指定

```bat
--threshold -20/-15/-10
```

### 範囲指定

```bat
--threshold -20,-10
```

範囲指定では、NetCDF内に存在する閾値のうち `-20 <= threshold <= -10` のものを選択する。

---

## target指定

全域は `0`。

```bat
--target 0
```

複数target:

```bat
--target 0/1/2
```

指定したtarget_idがNetCDF内に存在しない場合はエラー終了する。

---

## 期間指定

### 特定年月

```bat
--ym 200101
```

ファイル名suffix:

```text
200101
```

### 特定年

```bat
--year 1999
```

ファイル名suffix:

```text
1999
```

### 特定年 + 月指定

```bat
--year 1999 --months 1/2/3
```

ファイル名suffix:

```text
1999
```

### 冬季指定

`--months` の先頭月が最終月より大きい場合、年跨ぎ指定として扱う。

```bat
--year 1999 --months 12/1/2/3
```

この場合、対象は以下になる。

```text
1999年12月 + 2000年1月～3月
```

ファイル名suffix:

```text
1999冬
```

11月から翌年3月:

```bat
--year 1999 --months 11/12/1/2/3
```

---

## 時刻抽出・間引き

### 時刻指定

```bat
--hours 22
```

複数時刻:

```bat
--hours 0/6/12/18
```

夜間:

```bat
--hours 22/23/0/1/2/3
```

ファイル名suffix例:

```text
1999冬_h22
1999冬_h00-06-12-18
```

### step間引き

期間・時刻抽出後のデータをN点ごとに出力する。

```bat
--step 6
```

ファイル名suffix例:

```text
1999冬_step6
```

### 時刻指定とstepの併用

```bat
--hours 0/6/12/18 --step 2
```

ファイル名suffix例:

```text
1999冬_h00-06-12-18_step2
```

---

## 使用例

以下では入力ファイルを次とする。

```bat
set NC=C:\AMT\Result\20260510_北海道\HOK250_1979-2025_1-2-3-12_bound_centroid.nc
```

### 1. 単独閾値、全域、特定年

```bat
python tools\cnv_bcen_nc2gpx.py ^
  --nc %NC% ^
  --threshold -10 ^
  --target 0 ^
  --year 1999
```

### 2. 複数閾値、全域、特定年

```bat
python tools\cnv_bcen_nc2gpx.py ^
  --nc %NC% ^
  --threshold -20/-15/-10 ^
  --target 0 ^
  --year 1999
```

### 3. 閾値範囲指定、全域、特定年

```bat
python tools\cnv_bcen_nc2gpx.py ^
  --nc %NC% ^
  --threshold -20,-10 ^
  --target 0 ^
  --year 1999
```

### 4. 複数target指定

```bat
python tools\cnv_bcen_nc2gpx.py ^
  --nc %NC% ^
  --threshold -10 ^
  --target 0/1/2 ^
  --year 1999
```

### 5. 特定年月指定

```bat
python tools\cnv_bcen_nc2gpx.py ^
  --nc %NC% ^
  --threshold -10 ^
  --target 0 ^
  --ym 200101
```

### 6. 通常の月範囲指定

```bat
python tools\cnv_bcen_nc2gpx.py ^
  --nc %NC% ^
  --threshold -10 ^
  --target 0 ^
  --year 1999 ^
  --months 1/2/3
```

### 7. 冬季指定

```bat
python tools\cnv_bcen_nc2gpx.py ^
  --nc %NC% ^
  --threshold -10 ^
  --target 0 ^
  --year 1999 ^
  --months 12/1/2/3
```

### 8. 冬季、複数閾値、複数target

```bat
python tools\cnv_bcen_nc2gpx.py ^
  --nc %NC% ^
  --threshold -20/-15/-10 ^
  --target 0/1/2 ^
  --year 1999 ^
  --months 12/1/2/3 ^
  --min-pixels 10
```

### 9. 22時のみ出力

```bat
python tools\cnv_bcen_nc2gpx.py ^
  --nc %NC% ^
  --threshold -20/-15/-10 ^
  --target 0/1/2 ^
  --year 1999 ^
  --months 12/1/2/3 ^
  --hours 22 ^
  --min-pixels 10
```

### 10. 6時間おきに出力

```bat
python tools\cnv_bcen_nc2gpx.py ^
  --nc %NC% ^
  --threshold -20/-15/-10 ^
  --target 0/1/2 ^
  --year 1999 ^
  --months 12/1/2/3 ^
  --step 6 ^
  --min-pixels 10
```

### 11. 0/6/12/18時を抽出

```bat
python tools\cnv_bcen_nc2gpx.py ^
  --nc %NC% ^
  --threshold -10 ^
  --target 0 ^
  --year 1999 ^
  --months 12/1/2/3 ^
  --hours 0/6/12/18
```

### 12. 0/6/12/18時を抽出後、2点ごとに間引き

```bat
python tools\cnv_bcen_nc2gpx.py ^
  --nc %NC% ^
  --threshold -10 ^
  --target 0 ^
  --year 1999 ^
  --months 12/1/2/3 ^
  --hours 0/6/12/18 ^
  --step 2
```

### 13. 境界面ピクセル数が小さい点を除外

```bat
python tools\cnv_bcen_nc2gpx.py ^
  --nc %NC% ^
  --threshold -10 ^
  --target 0 ^
  --year 1999 ^
  --months 12/1/2/3 ^
  --min-pixels 100
```

---

## 注意点

### Windows日本語パス

Pythonの `Path.exists()` では存在確認できても、`netCDF4/HDF5` ライブラリが日本語を含むパスを直接開けない場合がある。

本スクリプトでは、Windows環境ではまず `GetShortPathNameW()` により8.3形式のshort nameへ変換してNetCDFを開く。short name取得に失敗した場合、またはNetCDFライブラリがshort nameでも開けない場合は、NCファイルをASCIIのみの一時フォルダへコピーして読み込む。

出力先は常に元のNCファイル配下の `GPX` のまま。

INFO例:

```text
INFO: NetCDFライブラリが元パスを直接開けないため、一時ASCIIパスで読み込みます: C:\Users\...\Temp\amt_nc_xxxxx\input.nc
```

### GPXの時刻

GPXの `<time>` は日本時間で、`+09:00` を付けて出力する。

### GeoJSON

GeoJSONは出力しない。属性情報の自由度は高いが、ファイルサイズがGPXより大きくなりやすいため、現時点では対象外とする。
