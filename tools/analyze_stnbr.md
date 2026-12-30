# analyze_stnbr.py 仕様

`MODE=ST_NBR_EVAL` で出力した観測点近傍ダンプ（`*_stnbr_YYYYMMDD_HH.tsv`）を、地点単位・近傍ペア単位に集計する。

LOOCV残差（補間誤差）と近傍構造特徴量の関係を定量化し、地形補正（`TERRAIN_CORR`）の係数検討や補間が苦手な観測点の特定に使う。

地形特徴量との結合 → 残差回帰までのワークフロー:

```text
AMT本体 MODE=ST_NBR_EVAL
  └→ StNbrDump\YYYY\*_stnbr_YYYYMMDD_HH.tsv
       └→ analyze_stnbr.py（本スクリプト）        … 地点・ペア集計
            ├→ extract_dem_terrain.py の出力TSVを --terrain で結合可
            └→ fit_stnbr_residual.py               … 残差回帰・補正式候補評価
```

---

## 入力

### ST_NBR_DUMP TSV（必須、複数指定・ワイルドカード可）

`*_stnbr_YYYYMMDD_HH.tsv`。1行 = 対象観測点 × 近傍観測点。
主に参照する列: `datetime` / `target_id` / `target_name` / `target_lat` / `target_lon` / `target_x` / `target_y` / `obs_temp` / `interp_temp` / `loocv_temp` / `nbr_id` / `rank` / `dist_m` / `alt_diff_m` / `altW` / `weight_norm_all` / `weight_norm_loocv` / `contrib_loocv` / `used_loocv` / `is_self` / `self_rank` / `nbr_coast_m` 等。

文字コードは utf-8-sig / utf-8 / cp932 を自動判別する。

### 月次統計TSV（任意、--stdat）

`stdat_stat.py` が作成した月次TSV。`(ID, 年月)` で結合し、観測点の月間LOOCV統計（`stdat_全体_loocv_mean` 等の代表列）を station 行へ付加する。

### 地形特徴量TSV（任意、--terrain）

`extract_dem_terrain.py` が作成した地形特徴TSV。`target_id` で結合し、以下を付加する。

| 列グループ | 内容 |
|---|---|
| `terrain_<特徴量>` | 対象観測点側の地形特徴量 |
| `nbr_terrain_used_count` / `nbr_terrain_used_weight` | 地形特徴量が結合できた近傍点の数・重み合計 |
| `nbr_terrain_wmean_<特徴量>` | 近傍点側特徴量のLOOCV重み加重平均 |
| `diff_terrain_<特徴量>` | 対象点 − 近傍加重平均（`fit_stnbr_residual.py` の主要説明変数） |

---

## 出力

`--out` で指定したプレフィックスに3ファイルを出力する。

### `<out>_station.tsv`

1行 = 日時 × 対象観測点。主な列:

| 列 | 内容 |
|---|---|
| `obs_temp` / `interp_temp` / `loocv_temp` | 実測値／通常補間値／LOOCV補間値 |
| `loocv_diff` | LOOCV残差（`loocv_temp - obs_temp`）。本分析の目的変数 |
| `abs_loocv_diff` / `interp_diff` | 残差絶対値／通常補間残差 |
| `target_alt` / `target_mesh_alt` / `target_alt_diff` | 観測点標高／メッシュ標高／その差 |
| `target_coast_m` | 観測点海岸距離 |
| `self_weight_all` / `self_rank` | 通常補間での自己点重み・自己点順位 |
| `neighbor_count` / `loo_used_count` | 近傍点数／LOOCVで使用された近傍点数 |
| `loo_effective_n` | 有効近傍点数 `1 / Σw²`（重み集中度。小さいほど少数点支配） |
| `loo_weight_max` | LOOCV最大重み |
| `loo_wmean_*` | LOOCV重み加重平均の近傍特徴（距離・標高・標高差・altW・観測気温・補正後気温・海岸距離） |
| `loo_wrms_dist_m` / `loo_min_dist_m` / `loo_max_weight_dist_m` | 距離の加重RMS／最小距離／最大重み点の距離 |

`--stdat` / `--terrain` 指定時は上記に結合列が追加される。

### `<out>_pair.tsv`

1行 = 対象観測点 × 近傍観測点（全時刻の平均）。

| 列 | 内容 |
|---|---|
| `n_time` / `n_used_loocv` | 出現時刻数／LOOCV使用時刻数 |
| `mean_rank` / `mean_dist_m` / `mean_alt_diff_m` / `mean_altW` | 順位・距離・標高差・高度補正項の平均 |
| `mean_weight_norm_loocv` / `mean_contrib_loocv` | LOOCV正規化重み・寄与量の平均 |
| `mean_nbr_obs_temp` | 近傍観測気温の平均 |

### `<out>_summary.txt`

- LOOCV残差の統計（mean / MAE / RMSE / p10 / p50 / p90）
- 各特徴量と `loocv_diff` の Pearson / Spearman 相関（`--terrain` 結合列含む）
- 時刻間相関（複数時刻入力時。同一観測点の残差が時刻間でどれだけ持続するか）
- 残差の正側・負側ワースト10地点

---

## 引数

| 引数 | 必須 | 内容 |
|---|---|---|
| `--stnbr` | 必須 | `*_stnbr_YYYYMMDD_HH.tsv`。複数指定・ワイルドカード可 |
| `--stdat` | 任意 | 月次統計TSV。指定時は代表列を結合 |
| `--terrain` | 任意 | `extract_dem_terrain.py` の出力TSV。指定時は `target_id` で結合 |
| `--out` | 必須 | 出力プレフィックス |

---

## 使用例

### 1. 特定日3時刻の集計

```bat
python tools\analyze_stnbr.py ^
  --stnbr C:\AMT\Result\20260504\GNT250_stnbr_20230112_21.tsv ^
          C:\AMT\Result\20260504\GNT250_stnbr_20230112_22.tsv ^
          C:\AMT\Result\20260504\GNT250_stnbr_20230112_23.tsv ^
  --out C:\AMT\Result\20260504\stnbr_20230112
```

### 2. ワイルドカード指定 + 地形特徴量結合

```bat
python tools\analyze_stnbr.py ^
  --stnbr C:\AMT\Result\20260504\GNT250_stnbr_20230112_*.tsv ^
  --terrain C:\AMT\Result\20260504\gnt50_terrain_opt.tsv ^
  --out C:\AMT\Result\20260504\stnbr_20230112_terrain
```

### 3. 月次統計と結合

```bat
python tools\analyze_stnbr.py ^
  --stnbr C:\AMT\Result\20260504\GNT250_stnbr_20230112_*.tsv ^
  --stdat C:\AMT\Result\20260504\GNT050D1_2023-2023_1_stdat.tsv ^
  --out C:\AMT\Result\20260504\stnbr_20230112
```

---

## 注意点

- 集計のグループキーは `(datetime, target_id)`。同一日時のTSVを重複して入力すると二重計上になる（入力パスは重複除去されるが、内容重複は検出しない）。
- `loo_effective_n` は正規化重みの2乗和の逆数。近傍16点が均等なら16、1点支配なら1に近づく。
- summary の相関は単変量。多変量での補正式評価は `fit_stnbr_residual.py` を使う。
- 出力TSVはUTF-8（BOMなし）・LF改行。Excelで開く場合はインポート時にUTF-8を明示する。
