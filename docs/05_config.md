# 設定の一覧

設定ファイルは INI 形式で、文字コードは UTF-8。`#` と `;` の後はコメント。見本は [sample/](../sample/) にある。ブラウザーの画面で編集するときは、[設定エディター](06_cfg_editor.md)を使う。

- 書かなかったキーは、下の「既定」の値になる。**見本の値と既定は違う**ものがある。
- 範囲の外の値は、多くは範囲の端に直される。`CONT_START` と `CONT_DUR` は直さず、エラーで止まる。
- 一覧の値は `/` で区切る（`,` でもよい）。`[THRESHOLD]`、`[AREA]`、`[POI_CENTROID]` は `,` で区切る。
- 読み込んだ値は、ログの先頭に出る。

## [MAIN] [PATH]

| キー | 内容 |
|---|---|
| `TYPE` | `main`（固定） |
| `DEM_PATH` | 解析に使う DEM |
| `TERRAIN_DEM_PATH` | 地形補正用の DEM。`TERRAIN_CORR` が1以上のとき使う。書かなければ `DEM_PATH` |
| `RESULT_PATH` | 結果のフォルダー |
| `AMEDAS_PATH` | アメダスのデータのフォルダー。最後に `\` を付ける |
| `FILE_KEY` | 画像と GIS のファイル名の先頭 |
| `FILE_KEY_ST` | 統計とログのファイル名の先頭 |

## [RUN] 実行

| キー | 既定 | 内容 |
|---|---:|---|
| `MODE` | `CONTINUOUS` | `CONTINUOUS`、`MULTI_YEAR`、`EVAL_INTERP`、`OPTIM_PARAMS`、`AREA_CHAR`、`ST_NBR_EVAL`、`VALUE_SURVEY` |
| `CONT_START` | 2000/1/1/0 | 開始の年/月/日/時 |
| `CONT_DUR` | 4/0 | 時間数/日数。日数が1以上なら日数を使い、開始は0時にする |
| `MULTI_YEAR` | 1979/2006 | 開始年/終了年 |
| `MULTI_MONTH` | — | 対象の月。例 `1/2/3/12`。`MULTI_YEAR` では必ず書く |
| `DAYS`、`HOURS` | — | `ST_NBR_EVAL` の日と時刻 |
| `EVAL_METHODS` | 3 | 評価する補間方法と順番 |
| `PARALLEL_SLICES` | 1 | 同時に計算する時刻の数（1～8）。大きいほど速く、メモリを使う |
| `USE_NBR_FLOAT` | 3 | 観測点の表の持ち方。3: 全部 float、2と1: 一部を整数、0: 全部整数。小さいほどメモリが減る |
| `ALTW_CACHE` | 0 | 1: 標高の補正を時間帯ごとに覚えておく（速い、メモリを使う） |

## [EXT_ANAL] 解析の種類

| キー | 既定 | 内容 |
|---|---:|---|
| `AREA_STAT` | 0 | 1: 気温統計と閾値統計 |
| `AREA_HIST` | 0 | 1: ヒストグラム |
| `PROB_MODE` | 0 | 閾値の確率。1: 下回る、2: 以上、3: 両方 |
| `PROB_ANNUAL` | 0 | 1: 全期間の確率も出す（メモリを使う） |
| `CENTROID` | 0 | 1: 等温線の重心 |
| `OPT_FLOW` | 0 | 気温の場の動き。1: 勾配法、2: Horn-Schunck 法 |

## [INTERP] 補間

| キー | 既定 | 内容 |
|---|---:|---|
| `METHOD` | 3 | 0: IDW、1: RBF、2: Shepard、3: Barnes、4: Barnes 2回、5: TPS、6: 簡易 Kriging、7: Ordinary Kriging の近似 |
| `COAST_L` | 20000 | 海岸からの距離の違いで重みを下げる尺度 [m]。0で使わない |
| `BARNES_KAPPA_FAC` | 2.0 | Barnes と Kriging の広がり。大きいほど滑らか |
| `BARNES_GAMMA` | 0.3 | Barnes 2回目の縮め方 |
| `RBF_SIGMA` | 80000 | RBF の広がり [m] |
| `IDW_POWER` | 1.5 | Shepard のべき乗（0～6）。IDW は2で固定 |

## [LAPSE] 標高による補正

| キー | 内容 |
|---|---|
| `EST_MODE` | 0: 表を使う（標準）、1: 月ごとに推定、2: 月と時刻ごとに推定 |
| `LAT` | 緯度帯の境界。4つの値で5つに分ける |
| `SEASON` | 春、夏、秋の始まる月。例 `3/6/9` |
| `HOUR` | 時間帯の境界。例 `6/11/17/22`。書かなければ、時間帯で分けない |
| `VALUE<帯>_<時間帯>` | 冬/春/夏/秋の減率 [℃/m]。帯は1～5、時間帯は0（夜）～3。`HOUR` を書いたとき使う |
| `VALUE<帯>` | 同上。`HOUR` を書かないとき使う |

減率は、高いほど寒いときに負の値になる。

## [AREA_CONFIG] 地形による補正

| キー | 既定 | 内容 |
|---|---:|---|
| `TERRAIN_CORR` | 0 | 0: しない、1: 値を補正、2: 重みを補正（Barnes だけ） |
| `TERRAIN_CORR_CLIP` | 4.0 | 補正の幅の上限 [℃] |
| `TERRAIN_CORR_COAST_MIN` | 0 | 海岸からこの距離 [m] より近い所は補正しない |
| `TERRAIN_CORR_L` | 200 | `2` のときの効き方。小さいほど強い |
| `SEASON`、`HOUR` | `[LAPSE]` と同じ | 季節と時間帯の境界 |
| `WINTER_CORR` など | 0 | 季節ごとの係数。時間帯の順に4つ |

## 統計の出力

`[TEMP_STAT]`（気温統計）、`[TEMP_HIST]`（ヒストグラム）、`[THRESHOLD_ANAL]`（閾値統計）に共通のキー:

| キー | 既定 | 内容 |
|---|---:|---|
| `HOUR_OUT` | 1 | 時別。0: なし、1: テキスト、2: NetCDF、3: 両方 |
| `DAY_OUT`、`MONTH_OUT`、`TOTAL_OUT` | 1 | 日別、月別、全期間のテキスト（`THRESHOLD_ANAL` にはない） |
| `NUM_DEC` | 1 | 小数の桁数（1か2） |
| `THINNING` | 1 | 時別のテキストを何時間おきに出すか。NetCDF は毎時 |
| `FG_CNT` | 0 | 1: メッシュ数も出す（`TEMP_STAT` にはない） |

`[TEMP_HIST]` には `MIN`（-50）、`MAX`（50）、`BIN`（1）がある。`[THRESHOLD_ANAL]` には `LO_OUT`、`HI_OUT`（月別の統計。既定は1）がある。

## [THRESHOLD] [AREA] [POI_CENTROID]

| キー | 内容 |
|---|---|
| `VALUE` | 閾値 [℃]。-50～50の整数で最大16 |
| `NUM`、`AREA_1`～ | 区域の数（最大32。[超えるとき](../sample/hokkaido_all_areas/README.md)）と定義。`名前,shp:ファイル,項目名,値` か `名前,南,北,西,東`。値は1つ（`01204`）、範囲（`01101-01110`）、複数（`[01204,01207]`、中に範囲も可）の形で書く |
| `COUNT`、`POI_1`～ | 重心を追う地点の数（最大16）と、`名前,緯度,経度` |
| `SEARCH_R` | 地点の近くの等温線を探す半径 [メッシュ]。既定は50 |

## 画像と GIS

| セクション | キー | 既定 | 内容 |
|---|---|---:|---|
| `[OUTPUT_PNG]` | `TEMP` | 0 | 1: 気温、2: 気温と等温線を左右に並べる |
| | `CONT` | 0 | 1: 等温線（`TEMP = 1` のとき） |
| | `PROB` | 0 | 1: 確率 |
| | `TEMP_MIN`、`TEMP_MAX` | -40、40 | 色の範囲 [℃] |
| | `ENGINE` | 0 | 0: libpng、1: 並列に圧縮。**1が速い**。絵は同じ |
| | `USE_SIMD` | 0 | 1: 変換に SIMD を使う |
| `[OUTPUT_GEOTIFF]` | `TEMP`、`FLOW`、`PROB`、`CONT` | 0 | 気温、フロー、確率、等温線 |
| | `BASE` | 0 | 陸と海の判定などの確認用 |
| | `THINNING`、`THINNING_XY` | 6、1 | 時間と空間の間引き |
| `[OUTPUT_VECTOR]` | `FLOW` | 0 | フローの GeoPackage |
| | `THINNING`、`THINNING_XY` | 6、20 | 時間と空間の間引き |
| `[OUTPUT_GRD]` | `GRD` | **1** | 独自のバイナリー。使わなければ0にする |
| | `THINNING`、`CH_NUM`、`CH_TAG1`～ | 1、7、— | 時間の間引き、出す項目の数と名前（`TEMP`、`FLOWU`、`FLOWV`、`MAGNITUDE`、`DIVERG`、`VORTICITY`、`BOUND`） |

画像の文字は `[PNG_OPT]`（日時）、`[LEGEND_TP]`（気温の凡例）、`[LEGEND_PR]`（確率の凡例）、`[LEGEND_TC]`（等温線の凡例）で決める。

| キー | 内容 |
|---|---|
| `FONT_PATH`、`FONT_HEIGHT` | フォントのファイルと、文字の高さ [画素] |
| `IMPOSE_X`、`IMPOSE_Y` | 置く位置 [画素] |
| `BAR_HIGHT`、`BAR_BIN_WIDTH` | 凡例の帯の高さと、1℃（1%）の幅 [画素] |

位置は画像の大きさに合わせて決める。画像の外に置くと表示されない。

## [OUTPUT] ログなど

| キー | 既定 | 内容 |
|---|---:|---|
| `COMMENT`、`TIME`、`KEY_TIME`、`DEBUG` | 1、1、0、0 | ログに出す内容 |
| `ST_DAT` | 0 | 1: 観測点ごとの値を NetCDF に出す |
| `ST_NBR_DUMP` | — | 観測点の周りの詳細を出す日時。`年月日時` を `/` で区切る。例 `2024011522` |
