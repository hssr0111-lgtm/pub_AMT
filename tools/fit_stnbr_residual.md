# fit_stnbr_residual.py 仕様

`analyze_stnbr.py` が作成した `*_station.tsv` を読み込み、LOOCV残差（`loocv_diff = loocv_temp - obs_temp`）を地形差分特徴量で回帰し、補正式候補を評価する。

AMT本体の地形補正（`TERRAIN_CORR=1` の `WINTER_CORR` 等の係数）を決める際の根拠データを作るツール。係数は標準化スケールと元スケールの両方で出力され、元スケール係数が cfg の補正係数検討に直接使える。

```text
analyze_stnbr.py（--terrain 結合済み *_station.tsv）
  └→ fit_stnbr_residual.py
       ├→ <out>_summary.txt … 補正前後RMSE・係数・単変量ランキング
       ├→ <out>_pred.tsv    … 行別の予測残差・補正後残差
       └→ <out>_by_*.tsv    … --by 指定時のグループ別係数・改善量
```

---

## 入力（--station）

`analyze_stnbr.py` の `*_station.tsv`。目的変数 `loocv_diff` と、説明変数に使う特徴量列（既定は `--terrain` 結合で生成される `diff_terrain_*` 列）を持つこと。

文字コードは utf-8-sig / utf-8 / cp932 を自動判別する。

---

## モデルと評価

- モデル: 標準化（平均0・分散1）した説明変数による線形回帰。`--alpha > 0` でRidge（L2正則化、切片は罰則対象外）、`--alpha 0`（既定）でOLS相当
- 評価（--cv）:

| 値 | 内容 |
|---|---|
| `loso`（既定） | Leave-One-Station-Out。`target_id` 単位で除外。同じ観測点の複数時刻が学習と評価に同時に入ることを防ぐ |
| `group5` | 観測点単位の5分割クロスバリデーション |
| `fit` | 学習データへの当てはめのみ（CV列=fit列） |

- 学習行: `loocv_diff` と全特徴量が有効値の行のみ使用（1つでも欠損があれば除外）

---

## 出力

### `<out>_summary.txt`

| 項目 | 内容 |
|---|---|
| `metrics` | raw（補正前）／corrected_cv（CV予測で補正後）／corrected_fit（当てはめ補正後）の n・mean・MAE・RMSE・p50・p90_abs |
| `cv_rmse_improve` / `_ratio` | CV補正によるRMSE改善量・改善率。**補正式採否はこの値で判断する** |
| `coefficients_standardized` | 標準化スケールの係数（特徴量間の影響度比較用） |
| `coefficients_original_scale` | 元スケールの係数と切片（`residual = intercept + Σ coef×feature`。cfg係数検討用） |
| `single_feature_correlation` | 各特徴量と残差の単変量Pearson相関（絶対値降順） |

### `<out>_pred.tsv`

1行 = 学習に使用した行。`loocv_diff`（補正前残差）、`pred_resid_cv` / `corrected_resid_cv`（CV予測・補正後）、`pred_resid_fit` / `corrected_resid_fit`（当てはめ予測・補正後）。

### `<out>_by_<グループ>.tsv`（--by 指定時のみ）

グループごとに回帰をやり直し、1行 = グループで係数と改善量を出力する。行数が `max(4, 特徴量数+2)` 未満のグループはスキップ。

| 列 | 内容 |
|---|---|
| `group` / `rows` / `stations` | グループキー・行数・観測点数 |
| `raw_*` / `cv_*` / `fit_rmse` | 補正前後の統計 |
| `cv_rmse_improve` / `_ratio` | グループ内CV改善量・率 |
| `intercept` / `coef_<特徴量>` | 元スケール係数 |
| `corr_<特徴量>` | グループ内単変量相関 |

季節別・時刻帯別の補正係数（cfg の `WINTER_CORR`〜`AUTUMN_CORR` × 時刻帯）を検討する場合は `--by season_hour` を使う。

---

## 引数

| 引数 | 必須 | 内容 |
|---|---|---|
| `--station` | 必須 | `analyze_stnbr.py` の `*_station.tsv` |
| `--out` | 必須 | 出力プレフィックス |
| `--features` | 任意 | 説明変数列。カンマまたは`/`区切り。未指定は既定10特徴量 |
| `--alpha` | 任意 | Ridge正則化係数。既定: 0（OLS） |
| `--cv` | 任意 | `loso` / `group5` / `fit`。既定: `loso` |
| `--aggregate` | 任意 | `rows`（時刻行単位、既定）/ `station_mean`（地点平均してから回帰） |
| `--by` | 任意 | グループ別係数TSVの追加出力。`none`（既定）/ `datetime` / `hour` / `month`（年月） / `month_of_year`（月のみ） / `month_hour` / `season` / `season_hour` / `year` |
| `--min-coast-m` | 任意 | 対象点・近傍加重平均の両方に適用する最小海岸距離[m] |
| `--min-target-coast-m` | 任意 | 対象点の最小海岸距離[m]（`--min-coast-m` より優先） |
| `--min-nbr-coast-m` | 任意 | 近傍加重平均の最小海岸距離[m]（同上） |
| `--min-nbr-terrain-weight` | 任意 | `nbr_terrain_used_weight` の最小値（地形結合が薄い行の除外） |

既定の説明変数（`--features` 未指定時）:

```text
diff_terrain_r40px_ridge_height_p10
diff_terrain_r20px_ridge_height_p10
diff_terrain_r10px_ridge_height_p10
diff_terrain_r5px_ridge_height_p10
diff_terrain_r3px_ridge_height_p10
diff_terrain_r3px_tpi_p50
diff_terrain_r5px_tpi_p50
diff_terrain_slope_deg_3x3
loo_wmean_altW
loo_wmean_dist_m
```

※ 既定特徴量は `--radii-px 3,5,10,20,40` で抽出した `extract_dem_terrain.py` 出力を `--terrain` 結合した station.tsv を前提とする。列がない場合はエラー終了するので、`--features` で実在する列を指定する。

---

## 使用例

### 1. 既定特徴量での評価

```bat
python tools\fit_stnbr_residual.py ^
  --station C:\AMT\Result\20260504\stnbr_20230112_terrain_nbr_jpn_station.tsv ^
  --out C:\AMT\Result\20260504\stnbr_20230112_resid_fit
```

### 2. 特徴量を明示

```bat
python tools\fit_stnbr_residual.py ^
  --station C:\AMT\Result\20260504\stnbr_20230112_terrain_nbr_jpn_station.tsv ^
  --features diff_terrain_r40px_ridge_height_p10,diff_terrain_r20px_ridge_height_p10 ^
  --out C:\AMT\Result\20260504\stnbr_20230112_resid_fit
```

### 3. 内陸（海岸20km以上）に絞って単一特徴量で推定

```bat
python tools\fit_stnbr_residual.py ^
  --station C:\AMT\Result\20260504\hok_stnbr12_terrain_nbr_jpn_station.tsv ^
  --features diff_terrain_r40px_ridge_height_p10 ^
  --min-target-coast-m 20000 ^
  --out C:\AMT\Result\20260504\hok_stnbr12_resid_fit_r40_inland20k
```

### 4. 季節×時刻帯別の係数を出す

```bat
python tools\fit_stnbr_residual.py ^
  --station C:\AMT\Result\20260504\hok_stnbr_all_station.tsv ^
  --features diff_terrain_r2000m_ridge_height_p10 ^
  --by season_hour ^
  --out C:\AMT\Result\20260504\hok_resid_fit_season
```

---

## 依存

```bat
pip install numpy
```

## 注意点

- `--by` のグループキーは `datetime` 列の文字列位置（`YYYYMMDD_HH` 形式の先頭から年4桁・月2桁・8〜10文字目が時）から導出する。`analyze_stnbr.py` 出力の datetime 形式が前提。
- `cv_rmse_improve_ratio` が小さい（目安: 数%未満）特徴量は、見かけの当てはまり（fit_rmse）が良くても過学習の可能性が高い。採否は必ずCV列で判断する。
- `--aggregate station_mean` は同一観測点の複数時刻を平均してから回帰する。系統誤差（地形要因）の抽出にはこちらが安定し、時刻変動要因の評価には `rows` を使う。
- 出力TSVはUTF-8（BOMなし）・LF改行。
