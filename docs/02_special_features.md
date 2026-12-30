# 特殊機能の説明

標準の解析（[01](01_user_guide.md)）の外にある機能をまとめる。設定の値は [05](05_config.md)、出力の形式は [07](07_output.md) にある。

| 章 | 機能 | 設定 |
|---|---|---|
| 2 | 補間方法を比べる | `MODE = EVAL_INTERP` |
| 3 | パラメーターを探す | `MODE = OPTIM_PARAMS` |
| 4 | 補間の難しい場所を調べる | `MODE = AREA_CHAR` |
| 5 | 観測点の周りを調べる | `MODE = ST_NBR_EVAL`、`VALUE_SURVEY` |
| 6 | 等温線と気温の場の動きを見る | `CENTROID`、`OPT_FLOW` |
| 7 | 標高による補正 | `[LAPSE]` |
| 8 | 地形による補正 | `[AREA_CONFIG]` |
| 9 | 後処理の道具 | `tools/` |

## 1. 補間方法

`[INTERP]` の `METHOD` で選ぶ。どの方法も、近くの観測点（最大16点）の気温を、標高の差を補正してから重み付きで平均する。海岸からの距離が違う観測点は重みを下げる（`COAST_L`）。

| 値 | 方法 | 特徴 |
|---:|---|---|
| 0 | IDW | 距離の2乗に反比例。観測点の近くに丸い模様が出やすい |
| 1 | ガウス型 RBF | 広がりを `RBF_SIGMA` で決める |
| 2 | Shepard | べき乗 `IDW_POWER`（0～6）を変えられる IDW |
| **3** | **Barnes（標準）** | 滑らかで、精度との釣り合いがよい |
| 4 | Barnes 2回 | 残差をもう一度補間する。観測点がまばらだと、かえって悪くなりやすい |
| 5 | TPS（薄板スプライン） | 計算が重い |
| 6 | 簡易 Kriging | 球形モデルの共分散を重みに使う。行列は解かない |
| 7 | Ordinary Kriging の近似 | 近くの8点で行列を解く。観測点の値はよく再現するが、点の間では外れやすい |

4と5は複数の時刻を同時に計算できないので、`PARALLEL_SLICES` は自動で1になる。

## 2. 補間方法を比べる（EVAL_INTERP）

観測点を1つ外し、残りの点だけで本番と同じ補間をして、外した点の観測値と比べる。これを全部の観測点で繰り返す（LOOCV）。観測点の近くでだけ合う方法と、観測点のない場所でも合う方法を見分けられる。

```ini
[RUN]
MODE         = EVAL_INTERP
CONT_START   = 2001/2/28/6      # この時刻を評価する
CONT_DUR     = 1/0
EVAL_METHODS = 3/6/7            # 比べる方法。書いた順に出る
```

![補間方法の比較](img/txt_eval_summary.png)

*`*_eval_summary_*.txt` の「全体」の行。「通常」は観測点を外さないときの誤差、「LOOCV」は外したときの誤差*

この例では、方法7は「通常」の誤差がいちばん小さいのに、LOOCV ではいちばん大きい。観測点のない場所の推定には LOOCV の値で選ぶ。

緯度、経度、標高で分けた値も出る。観測点ごとの誤差は `*_eval_loocv_*.txt` にある。

## 3. パラメーターを探す（OPTIM_PARAMS）

方法ごとに、パラメーターの候補を LOOCV で比べ、いちばん誤差の小さい値を、設定ファイルに貼れる形で出す。

```ini
[RUN]
MODE       = OPTIM_PARAMS
CONT_START = 2024/1/15/6
CONT_DUR   = 1/0
```

![パラメーターの推奨値](img/txt_optim_result.png)

*`*_optim_result_*.txt`*

- 1つの時刻だけの結果なので、いくつかの日時で試し、共通して良い値を選ぶ。
- 「スキャン上限値」の警告は、候補の端が選ばれたという印。もっと良い値が外にあるかもしれない。

## 4. 補間の難しい場所を調べる（AREA_CHAR）

観測点の配置と標高から、メッシュごとに推定の難しさを表す量を出す。気温は使わない。

```ini
[RUN]
MODE       = AREA_CHAR
CONT_START = 2024/1/1/0         # この月の観測点の配置を使う
CONT_DUR   = 1/0
```

| 量 | 意味 |
|---|---|
| `d_nn` | いちばん近い観測点までの距離 [m] |
| `mean_d` | 使う観測点までの平均の距離 [m] |
| `cv_d` | その距離のばらつき。大きいほど配置が偏っている |
| `alt_std` | 観測点との標高差のばらつき [m]。大きいほど、いろいろな高さの点が混ざっている |
| `alt_range` | 観測点との標高差の幅 [m] |
| `nbr_n` | 使える観測点の数 |

GeoTIFF、標高ごとの集計、観測点の位置での値が出る。

## 5. 観測点の周りを調べる

**ST_NBR_EVAL** は、観測点ごとに、どの点をどの重みで使ったかを書き出す。`MULTI_YEAR` と `MULTI_MONTH` の月の、`DAYS` の日、`HOURS` の時刻が対象になる。

```ini
[RUN]
MODE        = ST_NBR_EVAL
MULTI_YEAR  = 2024/2024
MULTI_MONTH = 1
DAYS        = 15
HOURS       = 22
```

結果は `StNbrDump\` に出る。`tools/analyze_stnbr.py` で集計し、`extract_dem_terrain.py` の地形の量と合わせて `fit_stnbr_residual.py` で回帰すると、8章の補正係数の材料になる。

`HOURS = 0/23` のように離れた時刻を書いても、間の時刻も計算する。出力は書いた時刻だけになる。

**VALUE_SURVEY** は、内部で使う値の範囲を調べる。整数化（`USE_NBR_FLOAT`）で値があふれないかを確かめる、開発者向けの機能。

## 6. 等温線と気温の場の動き

### 等温線の重心（CENTROID）

`[EXT_ANAL] CENTROID = 1` で、閾値ごとに等温線の重心の位置を1時間ごとに記録する。`[POI_CENTROID]` に地点を書くと、その地点に近い等温線だけの重心も追う。寒気の広がりや後退の向きを、少ない数字で比べられる。

結果は `*_bound_centroid.nc`。`tools/cnv_bcen_nc2gpx.py` で GPX にすると、QGIS などで軌跡として見られる。

### オプティカルフロー（OPT_FLOW）

1時間前との差から、気温の模様が動いた向きと速さを推定する。

| 値 | 方法 |
|---:|---|
| 0 | 計算しない |
| 1 | 勾配法。メッシュごとに計算する |
| 2 | Horn-Schunck 法。周りと滑らかにつながるように、繰り返し計算する |

出力は `OUTPUT_GEOTIFF.FLOW = 1`（東西、南北の成分と、発散、渦度）か、`OUTPUT_VECTOR.FLOW = 1`（間引いた矢印の GeoPackage）。

![気温の場の動き](img/flow_hokkaido.png)

*勾配法のベクトル（間引いて表示）。背景は同じ時刻の気温*

単位は、1時間に動いたメッシュの数。気温の変化がなだらかな所では、計算を安定させるために小さく出るので、速さそのものより、向きと強弱を見る。

**これは風ではない。** 日射や放射冷却で一斉に暖まる、冷えるときも、模様が動いたように見える。等温線の直角の向きの動きしか分からないことにも注意する。

## 7. 標高による補正

観測点とメッシュの標高差に、気温減率 [℃/m] を掛けて補正する。減率は `[LAPSE]` に、緯度帯（5）、季節（4）、時間帯（4）ごとの表で書く。見本の表は、アメダスの観測値から推定した値。

減率の決め方は `EST_MODE` で変えられる。

| 値 | 決め方 | 位置づけ |
|---:|---|---|
| 0 | 表の値を使う | 標準 |
| 1 | その月の観測値から推定する | 評価用。良くなる月もあるが、海岸と内陸の差を標高の差と取り違えることがある |
| 2 | その月の、時刻ごとに推定する | 研究用。`PARALLEL_SLICES` は1になる |

自分の地域と期間の表は、`tools/est_lapse_rate_robust.py` で作れる（[説明](../tools/est_lapse_rate_robust.md)）。

## 8. 地形による補正

盆地や谷は、同じ高さの尾根より冷えやすい。`[AREA_CONFIG]` の `TERRAIN_CORR` で、周り2kmの地形の量を使って補正する。

| 値 | 方法 | 注意 |
|---:|---|---|
| 0 | しない | 標準 |
| 1 | 地形の量の差に係数を掛けて、気温に足す | 係数は、季節と時間帯ごとに `WINTER_CORR` などへ書く。観測点のない地形では外挿になるので、`TERRAIN_CORR_CLIP` で幅を抑える |
| 2 | 地形の似た観測点の重みを上げる | Barnes（`METHOD = 3`）専用。効き方は `TERRAIN_CORR_L` で決め、小さいほど強い |

地形の量を計算する DEM を `TERRAIN_DEM_PATH` に指定する。解析範囲の外の観測点でも使うので、解析用より一回り広く作る。

係数は地域と時間帯に固有の値で、北海道の見本の値は冬の夜に合わせたもの。ほかの地域には、そのまま使えない。長い期間の傾向を見るときは、0と1の両方で実行し、結論が変わらないことを確かめる。

## 9. 後処理の道具

`tools/` にある。Python は numpy と netCDF4 など、動画は ffmpeg が必要。使い方の詳しい説明は、それぞれの `.md` にある。

| 道具 | 内容 |
|---|---|
| [cnv_tstat_nc2tsv.py](../tools/cnv_tstat_nc2tsv.md) | 気温統計の NetCDF を、時別、日別、月別、全期間のテキストにする |
| [cnv_thist_nc2tsv.py](../tools/cnv_thist_nc2tsv.md) | ヒストグラムの NetCDF を同じようにテキストにする |
| [cnv_thrstat_nc2tsv.py](../tools/cnv_thrstat_nc2tsv.md) | 閾値統計の NetCDF を同じようにテキストにする |
| [cnv_bcen_nc2gpx.py](../tools/cnv_bcen_nc2gpx.md) | 等温線の重心を GPX にする |
| [make_area_merge.py](../tools/make_area_merge.md) | 33以上の区域を何回かに分けて実行した結果を、1つにまとめる。[見本](../sample/hokkaido_all_areas/README.md) |
| [est_lapse_rate_robust.py](../tools/est_lapse_rate_robust.md) | 気温減率の表を作る（[基本版](../tools/est_lapse_rate.md)もある） |
| [analyze_stnbr.py](../tools/analyze_stnbr.md)、[extract_dem_terrain.py](../tools/extract_dem_terrain.md)、[fit_stnbr_residual.py](../tools/fit_stnbr_residual.md) | 5章の結果の集計、地形の量の計算、補正係数の回帰 |
| `mk_mpg.bat` など | PNG をつなげて動画にする |

例:

```bat
python tools\cnv_tstat_nc2tsv.py --nc HOK250_2020-2024_1-2-3_temp_stat_hourly.nc --mode daily/monthly
python tools\cnv_bcen_nc2gpx.py --nc HOK250_2020-2024_1-2-3_bound_centroid.nc --threshold -10 --year 2024 --months 1
```

本体が出すテキストと、NetCDF から変換したテキストは、同じ数値になるように作ってある。
