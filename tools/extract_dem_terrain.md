# extract_dem_terrain.py 仕様

観測点TSV（`analyze_stnbr.py` の `*_station.tsv` や ST_NBR_DUMP TSV）とDEM GeoTIFFから、各観測点メッシュ周辺の地形特徴量を抽出する。

出力は 1行 = `target_id` の地形特徴量TSV。近傍・LOOCV集計とは分離し、`target_id` で後から結合する前提（`analyze_stnbr.py --terrain` / `fit_stnbr_residual.py` の説明変数の素材）。

AMT本体の地形補正（`AREA_CONFIG.TERRAIN_CORR`、`CalcTerrainFeatureAtLonLat` の `r2000m_ridge_height_p10` 相当）と同種の特徴量を、複数半径・複数定義で一括生成して比較検討するためのツール。

---

## 入力

### DEM GeoTIFF（--dem）

`rasterio` で読み込む。NODATA値はNaNに変換して集計から除外する。
本体解析DEMと同一である必要はない（地形特徴量抽出用の高解像度DEM推奨。本体の `TERRAIN_DEM_PATH` と同じ運用）。

### 観測点TSV（--station、複数指定・ワイルドカード可）

以下のいずれかの列構成を自動判別する。

| 列 | 対応する別名 |
|---|---|
| `target_id` | `ID` |
| `target_name` | `観測点名` |
| `target_x` / `target_y` | `メッシュX` / `メッシュY` |
| `target_lat` / `target_lon` | `緯度` / `経度` |
| `target_alt` | `観測点高度` |
| `target_mesh_alt` | `メッシュ高度` |

同一 `target_id` は最初の1件のみ採用する。DEM範囲外の点は除外する。

**座標の解釈に注意**: 既定では `target_x` / `target_y` を「`--dem` で指定したDEM上のピクセル座標」として使用する。station TSVの座標が解析DEM（例: 250m）由来で、`--dem` に別解像度（例: 50m）を渡す場合は `--xy-from-lonlat` を指定し、緯度経度からDEM座標を再計算すること（`--include-neighbors` 指定時は自動的に緯度経度ベースになる）。

---

## 出力（--out）

1行 = 観測点のTSV。基本列 + 半径別特徴量列。

### 基本列

| 列 | 内容 |
|---|---|
| `target_id` / `target_name` / `target_x` / `target_y` / `target_lat` / `target_lon` | 識別・座標 |
| `station_alt` / `station_mesh_alt` | 入力TSV由来の観測点標高・メッシュ標高 |
| `dem_alt` | `--dem` 上の中心ピクセル標高 |
| `dem_station_alt_diff` / `dem_mesh_alt_diff` | DEM標高 − 観測点標高／メッシュ標高 |
| `slope_deg_3x3` / `aspect_deg_3x3` | Horn法3×3の傾斜[度]・斜面方位[度、北=0時計回り、斜面が下る向き] |
| `northness_3x3` / `eastness_3x3` | cos(aspect) / sin(aspect) |

### 半径別特徴量列（半径ごとに以下のセット）

プレフィックスは `--radii-px` 指定で `r{N}px`、`--radii-m` 指定で `r{N}m`。

| 列 | 内容 |
|---|---|
| `_n` | 集計に使った有効ピクセル数 |
| `_mean_alt` / `_min_alt` / `_max_alt` / `_std_alt` / `_range_alt` | 窓内標高の統計 |
| `_p10_alt` / `_p50_alt` / `_p90_alt` | 窓内標高のパーセンタイル |
| `_tpi_mean` / `_tpi_p50` | 中心 − 窓平均／窓中央値（TPI: 正=尾根・負=谷） |
| `_valley_depth_p90` | p90 − 中心（周囲が高い=谷の深さ） |
| `_ridge_height_p10` | 中心 − p10（周囲低位面からの高さ。**本体 `TERRAIN_CORR` の特徴量と同形**） |
| `_ring_mean_alt` / `_ring_p90_alt` | リング（内半径=半径/2、外半径=半径）内の平均・p90 |
| `_center_minus_ring_mean` / `_ring_p90_minus_center` | 中心とリングの相対関係 |

- `--radii-px` の窓は矩形（(2r+1)²ピクセル）、`--radii-m` の窓は物理距離円形（緯度による東西ピクセル距離差を吸収）
- ピクセル→メートル換算は経度111,320×cos(緯度) m/度・緯度110,540 m/度の近似

---

## 引数

| 引数 | 必須 | 内容 |
|---|---|---|
| `--dem` | 必須 | DEM GeoTIFF |
| `--station` | 必須 | 観測点TSV。複数指定・ワイルドカード可 |
| `--out` | 必須 | 出力TSV |
| `--radii-px` | 任意 | 集計半径[pixel]。カンマまたは`/`区切り。既定: `5,10,20,40` |
| `--radii-m` | 任意 | 集計半径[m]。カンマまたは`/`区切り。既定: なし |
| `--include-neighbors` | 任意 | ST_NBR_DUMP TSVの `nbr_lat`/`nbr_lon` から近傍観測点も対象に追加 |
| `--xy-from-lonlat` | 任意 | `target_x`/`target_y` を使わず緯度経度からDEM座標を計算 |

`--radii-px` と `--radii-m` は併用可。両方空にはできない。

本体の `CalcTerrainFeatureAtLonLat`（半径2000m・p10基準）に対応する特徴量を得るには `--radii-m 2000` を指定し `r2000m_ridge_height_p10` 列を参照する。

---

## 使用例

### 1. 基本（station.tsv のピクセル座標を使用）

```bat
python tools\extract_dem_terrain.py ^
  --dem U:\DEM\Gunma-Toyama_50m.tif ^
  --station C:\AMT\Result\20260504\stnbr_20230112_station.tsv ^
  --out C:\AMT\Result\20260504\gnt50_terrain.tsv
```

### 2. 半径を変更

```bat
python tools\extract_dem_terrain.py ^
  --dem U:\DEM\Gunma-Toyama_50m.tif ^
  --station C:\AMT\Result\20260504\stnbr_20230112_station.tsv ^
  --radii-px 3,5,10,20,40 ^
  --out C:\AMT\Result\20260504\gnt50_terrain.tsv
```

### 3. 物理距離半径（本体TERRAIN_CORR特徴量との比較用）

```bat
python tools\extract_dem_terrain.py ^
  --dem U:\DEM\Japan_50m.tif ^
  --station C:\AMT\Result\20260504\StNbrDump\*\HOK250_stnbr_*.tsv ^
  --include-neighbors ^
  --radii-m 250,500,1000,2000 ^
  --out C:\AMT\Result\20260504\hok_stnbr12_jpn50_terrain_m.tsv
```

### 4. 近傍点も含めて抽出（diff_terrain_* 算出の前提）

```bat
python tools\extract_dem_terrain.py ^
  --dem U:\DEM\Japan_50m.tif ^
  --station C:\AMT\Result\20260504\GNT250_stnbr_20230112_*.tsv ^
  --include-neighbors ^
  --out C:\AMT\Result\20260504\jpn50_terrain_with_nbr.tsv
```

`analyze_stnbr.py --terrain` で近傍加重平均差分（`diff_terrain_*`）を作る場合、近傍点の特徴量も必要になるため `--include-neighbors` を付けて生成しておくこと。

---

## 依存

```bat
pip install numpy rasterio
```

## 注意点

- DEM全体をfloat32でメモリへ読み込む（日本全国50m級では十数GB必要。対象地域を切り出したDEMを推奨）。
- `slope/aspect` は中心3×3がすべて有効値の場合のみ算出（端・NODATA隣接はNaN→空文字）。
- 出力TSVはUTF-8（BOMなし）・LF改行。
