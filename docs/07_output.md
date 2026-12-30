# 出力の形式

結果は、設定の `RESULT_PATH` のフォルダーに出る。

## 1. ファイル名

| 種類 | 名前の形 |
|---|---|
| 統計（`CONTINUOUS`） | `<FILE_KEY_ST>_<開始の年月日>_<時>_<種類>` 例: `HOK250_20240115_00_temp_stat_hourly.txt` |
| 統計（`MULTI_YEAR`） | `<FILE_KEY_ST>_<開始年>-<終了年>_<月>_<種類>` 例: `HOK250_2020-2024_1-2-3_temp_stat_monthly.txt` |
| 画像、GIS | `<FILE_KEY>_<種類>_<年月日>_<時>` など |

テキストは、UTF-8（BOM なし）、タブ区切り、改行 CR LF（評価の表の一部は LF）。1行目はファイルの種類を示す。

## 2. 統計

以下では `<FILE_KEY_ST>_<期間>` を `*` と書く。「全域」は陸の全部、その後に `[AREA]` の区域が並ぶ。

### 気温統計

`AREA_STAT = 1` が必要。値は、平均、最低、最高、中央値 [℃]。

| ファイル | 設定 |
|---|---|
| `*_temp_stat_hourly.txt` / `.nc` | `TEMP_STAT.HOUR_OUT`（1: テキスト、2: NetCDF、3: 両方） |
| `*_temp_stat_daily.txt` | `TEMP_STAT.DAY_OUT = 1` |
| `*_temp_stat_monthly.txt` | `TEMP_STAT.MONTH_OUT = 1`（`MULTI_YEAR` だけ） |
| `*_temp_stat_total.txt` | `TEMP_STAT.TOTAL_OUT = 1` |

最低と最高は、その期間の全メッシュ、全時刻の中の値。中央値は、時別は0.1℃、日別より長いものは0.5℃の刻みで数えて求めている。

### 気温のヒストグラム

`AREA_HIST = 1` が必要。気温の刻みごとの、メッシュの割合 [%]。`FG_CNT = 1` でメッシュ数も出る。

| ファイル | 設定 |
|---|---|
| `*_temp_hist_hourly.txt` / `.nc` | `TEMP_HIST.HOUR_OUT` |
| `*_temp_hist_daily.txt`、`_monthly.txt`、`_total.txt` | `TEMP_HIST.DAY_OUT`、`MONTH_OUT`、`TOTAL_OUT` |

`BIN = 1` のとき、`-5` の行は -5.5℃以上 -4.5℃未満。範囲の端の行は、それより外の値も含む。

### 閾値の統計

`AREA_STAT = 1` と `[THRESHOLD] VALUE` が必要。`lo` は T < 閾値、`hi` は T ≥ 閾値。

`*_threshold_stat_hourly.txt` / `.nc`（`THRESHOLD_ANAL.HOUR_OUT`）: 1時間ごとの、閾値を下回ったメッシュの割合 [%]。

`*_threshold_lo_stat_monthly.txt`、`*_threshold_hi_stat_monthly.txt`（`LO_OUT`、`HI_OUT`）: 月ごとの集計。

| 列 | 内容 |
|---|---|
| Steps | その月の時刻の数 |
| 発生時間数 | 条件に合うメッシュが1つでもあった時間数 |
| 平均メッシュ数、最大メッシュ数 | 条件に合うメッシュの数の、月の平均と最大 |
| 消滅回数、出現回数 | 条件に合うメッシュが、なくなった回数と現れた回数 |

### 確率

`PROB_MODE` が1以上で出る。メッシュごとに「条件に合った時間 ÷ その月の時間」を求め、それを集計する。

| ファイル | 内容 |
|---|---|
| `*_prob_lo_monthly.txt`、`*_prob_hi_monthly.txt` | 1度でも条件に合ったメッシュの数と割合、確率の最大と平均 |
| `*_prob_lo_histgram.txt`、`*_prob_hi_histgram.txt` | 確率ごとのメッシュ数 |

`PROB_MODE = 1` か `2` のときは、名前に `lo`、`hi` が付かない。

### そのほか

| ファイル | 設定 | 内容 |
|---|---|---|
| `*_bound_centroid.nc` | `CENTROID = 1` | 等温線の重心。全域と地点ごと |
| `*_analysis_summary.txt` | いつも | 実行の条件 |
| `*_area_land_pixels.txt` | `AREA.NUM` が1以上 | 区域ごとの陸のメッシュ数 |
| `*_stdat.nc` | `OUTPUT.ST_DAT = 1` | 観測点ごとの観測値、補間値、補正の量 |
| `*.log` | いつも | 画面に出た内容 |
| `*.tmd` | いつも | 処理時間の記録 |

## 3. 画像と GIS

| 出力 | 設定 | 場所と名前 |
|---|---|---|
| 気温の PNG | `OUTPUT_PNG.TEMP = 1` | `TempPNG\<年>\KEY_temp_20240115_06.png` |
| 等温線の PNG | `TEMP = 1` と `CONT = 1` | `ContourPNG\<年>\KEY_bound_ctr_20240115_06.png` |
| 気温と等温線の PNG | `OUTPUT_PNG.TEMP = 2` | `TempContourPNG\<年>\KEY_tempctr_20240115_06.png` |
| 確率の PNG | `OUTPUT_PNG.PROB = 1` | `ProbPNG\Lo\-10C\KEY_prob_202401_-10C_lo.png`（以上は `Hi`）。`PROB_ANNUAL = 1` で、全期間の `ALL` も出る |
| 気温の GeoTIFF | `OUTPUT_GEOTIFF.TEMP = 1` | `TemperatureGeoTIFF\<年>\KEY_Temperature_20240115_06.tif` |
| 確率の GeoTIFF | `OUTPUT_GEOTIFF.PROB = 1` | `KEY_prob_202401_-10C_lo.tif` |
| 等温線の GeoTIFF | `OUTPUT_GEOTIFF.CONT = 1` | `BoundMaskGeoTIFF\<閾値>\<月>\` |
| フローの GeoTIFF | `OUTPUT_GEOTIFF.FLOW = 1` | `FlowUGeoTIFF\<年>\KEY_FlowU_*.tif`。`FlowV`、`Diverg`、`Vorticity` も同じ形。`FlowV` は南向きが正 |
| フローの GeoPackage | `OUTPUT_VECTOR.FLOW = 1` | `Vector\` の下に `KEY_Vector_*.gpkg` |

画像はパレットの8ビット PNG で、大きさは DEM のメッシュ数と同じ（1メッシュが1画素）。

## 4. 独自のバイナリー（GRD）

`OUTPUT_GRD.GRD = 1` で、気温やフローを圧縮した `.tva` を出す。ほかのプログラムで読むための中間ファイルで、形は `src/WriteGRD.h` にある。気温は `int16` で、500で割ると℃になる。圧縮を並列で行うので、同じ条件でもファイルのバイト列は毎回変わる（中の値は同じ）。

## 5. 特殊なモードの出力

| MODE | ファイル |
|---|---|
| `EVAL_INTERP` | `*_eval_summary_<日時>.txt`（方法と区分ごとの誤差）、`*_eval_loocv_<日時>.txt`（観測点ごと） |
| `OPTIM_PARAMS` | `*_eval_optimize_<日時>.txt`（全部の候補）、`*_optim_result_<日時>.txt`（推奨値） |
| `AREA_CHAR` | `*_area_char_<年月>_<量>.tif`、`_summary.txt`、`_stations.txt` |
| `ST_NBR_EVAL` | `StNbrDump\<年>\*_stnbr_<日時>.tsv`、`StNbrDump\*_eval_manifest.tsv` |
| `VALUE_SURVEY` | `*_value_survey_<年月>.txt` |

誤差の指標: RMSE（二乗平均平方根誤差）、MAE（平均絶対誤差）、MaxErr（最大の誤差）、Bias（偏り。＋は高すぎ）、NSE（1に近いほどよい。0以下は平均値を使うより悪い）、r（相関係数）。LapMean と Lap95p は、気温の面のでこぼこの大きさ。
