# make_area_merge.py

AMT 解析出力 (pass 分割) を全エリア統合月別 TSV に変換するスクリプト。

---

## 目的

AMT 本体は最大 32 エリアを 1 pass で処理するため、188 エリアを対象とする北海道解析では
P01〜P06 の 6 回に分けて実行される。
このスクリプトは各 pass の出力ファイルを統合し、年月 × エリア形式の月別 TSV として
`01_merge/` ディレクトリに再構成する。

---

## 使用法

```bat
python tools\make_area_merge.py ^
    <入力ディレクトリ> ^
    <出力ディレクトリ> ^
    <ファイルプレフィックス>
```

### 引数

| 番号 | 説明 | 例 |
|---|---|---|
| 1 | データ格納先フルパス (AMT 出力) | `C:\AMT_RES\20260515_北海道_1979-2025_冬\` |
| 2 | データ出力先フルパス (01_merge) | `C:\AMT_ANALYZE1\01_merge\` |
| 3 | ファイルプレフィックス | `HOK250_ALLMUNI_P` |

### 実行例

```bat
python tools\make_area_merge.py ^
    C:\AMT\Result\20260515_北海道_1979-2025_冬\ ^
    C:\AMT\Result\01_merge\ ^
    HOK250_ALLMUNI_P
```

テスト用出力先:

```bat
python tools\make_area_merge.py ^
    C:\AMT\Result\20260515_北海道_1979-2025_冬\ ^
    C:\AMT\Result\01_merge\ ^
    HOK250_ALLMUNI_P
```

---

## 自動検出ルール

| 項目 | 検出方法 |
|---|---|
| pass 番号 | `{prefix}(\d+)_*_prob_lo_monthly.txt` にマッチするファイルから抽出 |
| 日付範囲文字列 | 同上ファイル名の `prefix番号_` と `_prob_lo_monthly` の間の部分 |
| 出力ベース名 | プレフィックスの最初の `_` 区切り要素 + 日付範囲 (例: `HOK250_1979-2025_1-2-3-12`) |

---

## 依存関係

### 必須

| ライブラリ | 用途 |
|---|---|
| `netCDF4` | temp_stat_hourly.nc / temp_hist_hourly.nc の読み込み |
| `numpy` | NC ファイルの配列演算 |

起動時に両方を読み込めるか調べ、どちらかがなければ、何も出力せずにエラーで終了する（終了コード 1）。
導入は `pip install numpy netCDF4`、Ubuntu では `sudo apt install python3-numpy python3-netcdf4`。

### 入力ファイル

入力ディレクトリに以下が必要:

```
hok_allmuni_manifest.tsv          ← エリア・pass 対応表
{prefix}{nn}_{date_range}_threshold_lo_stat_monthly.txt
{prefix}{nn}_{date_range}_threshold_hi_stat_monthly.txt
{prefix}{nn}_{date_range}_prob_lo_monthly.txt
{prefix}{nn}_{date_range}_prob_hi_monthly.txt
{prefix}{nn}_{date_range}_prob_lo_histgram.txt
{prefix}{nn}_{date_range}_prob_hi_histgram.txt
{prefix}{nn}_{date_range}_temp_stat_hourly.nc
{prefix}{nn}_{date_range}_temp_hist_hourly.nc
```

`{nn}` は 01, 02, ... の pass 番号。

---

## 出力ディレクトリ構成

```
<出力ディレクトリ>/
├── meta/
│   ├── {base}_area_order.tsv
│   ├── {base}_area_land_mesh_count.tsv
│   └── {base}_merge_source_manifest.tsv
├── temp/
│   ├── {base}_temp_avg_monthly.tsv
│   ├── {base}_temp_min_monthly.tsv
│   ├── {base}_temp_max_monthly.tsv
│   ├── {base}_temp_p05_monthly.tsv
│   ├── {base}_temp_p10_monthly.tsv
│   ├── {base}_temp_median_monthly.tsv
│   ├── {base}_temp_p90_monthly.tsv
│   └── {base}_temp_p95_monthly.tsv
├── threshold/
│   └── {base}_threshold_{lo|hi}_{thr}_{metric}_monthly.tsv
├── prob/
│   └── {base}_prob_{lo|hi}_{thr}_{metric}_monthly.tsv
└── prob_hist/
    └── {base}_prob_{lo|hi}_{thr}_{metric}_monthly.tsv
```

`{base}` は `HOK250_1979-2025_1-2-3-12` 形式の出力ベース名。

---

## 出力ファイル詳細

### TSV 共通形式

- 文字コード: UTF-8 (BOMなし)
- 改行: CR+LF
- 区切り: タブ
- 先頭行: `year\tmonth\t全域\t<area1>\t<area2>\t...`
- エリア列順: 全域 → マニフェスト pass 順 → 各 pass 内 area_no 順

### temp/ ファイル

| ファイル名 | 内容 | 元データ |
|---|---|---|
| `temp_avg` | 月内全時刻の平均気温の平均 | temp_stat_hourly.nc `avg` 変数 |
| `temp_min` | 月内最低気温 | temp_stat_hourly.nc `temp_min` 変数 |
| `temp_max` | 月内最高気温 | temp_stat_hourly.nc `temp_max` 変数 |
| `temp_p05` | 気温分布の 5 パーセンタイル | temp_hist_hourly.nc `count` 変数 (月合算) |
| `temp_p10` | 気温分布の 10 パーセンタイル | 同上 |
| `temp_median` | 気温分布の中央値 | 同上 |
| `temp_p90` | 気温分布の 90 パーセンタイル | 同上 |
| `temp_p95` | 気温分布の 95 パーセンタイル | 同上 |

temp_p05〜temp_p95 は、時刻別ヒストグラム (0.1℃ BIN) を月単位で合算して
再構成した分位点であり、連続値の厳密な分位点ではなく 0.1℃ 刻みの近似値。

### threshold/ ファイル

出力対象閾値（列位置は入力ファイルの閾値見出しから求める。入力にない閾値は空欄になる）:

| 方向 | 閾値ラベル | 温度 |
|---|---|---|
| lo | m25, m20, m15, m10, m05, 000 | -25, -20, -15, -10, -5, 0℃ |
| hi | p05 | +5℃ |

メトリクス:

| メトリクス名 | 内容 |
|---|---|
| `exist_steps` | 月内で閾値面が存在した時刻数 |
| `area_mean_mesh` | 月内平均の該当メッシュ数 |
| `area_max_mesh` | 月内最大の該当メッシュ数 |
| `appear_count` | 閾値面の出現回数 |
| `disappear_count` | 閾値面の消滅回数 |
| `area_mean_ratio` | area_mean_mesh / land_pixels × 100 (%) |
| `area_max_ratio` | area_max_mesh / land_pixels × 100 (%) |

### prob/ ファイル

出力対象閾値は threshold と同じ。

メトリクス:

| メトリクス名 | 内容 |
|---|---|
| `positive_area_count` | 月内確率が正のメッシュ数 |
| `positive_area_ratio` | 月内確率が正の面積比率 (%) |
| `prob_max` | エリア内最大の閾値成立確率 (%) |
| `prob_mean` | エリア内平均の閾値成立確率 (%) |

### prob_hist/ ファイル

出力対象閾値: 全 10 閾値 (m30, m25, m20, m15, m10, m05, 000, p05, p10, p15)

メトリクス:

| メトリクス名 | 内容 |
|---|---|
| `hist_eq_00_area_ratio` | 閾値成立確率が 0% の面積比率 |
| `hist_gt_00_area_ratio` | 閾値成立確率が 0% より大きい面積比率 |
| `hist_gt_05_area_ratio` | 閾値成立確率が 5% より大きい面積比率 (BIN 10 以上) |
| `hist_gt_10_area_ratio` | 閾値成立確率が 10% より大きい面積比率 (BIN 15 以上) |
| `hist_gt_20_area_ratio` | 閾値成立確率が 20% より大きい面積比率 (BIN 25 以上) |
| `hist_gt_50_area_ratio` | 閾値成立確率が 50% より大きい面積比率 (BIN 55 以上) |
| `hist_p50_prob` | エリア内確率分布の中央値 (5% 刻み近似) |
| `hist_p90_prob` | エリア内確率分布の 90 パーセンタイル (5% 刻み近似) |

AMT 内部の BIN 定義: val=0 → BIN 0、0<val≤5% → BIN 5、5<val≤10% → BIN 10。
`hist_gt_05_area_ratio` は BIN 10 以上の合計 (prob > 5% に相当)。
`hist_p50_prob` / `hist_p90_prob` は各 BIN の下限値 (k-5)% を代表値として使用。

---

## meta/ ファイル詳細

### area_order.tsv

| カラム | 内容 |
|---|---|
| `column_no` | TSV 内でのエリア列番号 (1 始まり) |
| `jis` | 市町村 JIS コード (全域は空) |
| `area` | エリア名 |
| `pass` | 元の pass 番号 (全域は 0) |
| `cfg` | 元の cfg ファイル名 |
| `file_key_st` | 元のファイルキー (例: HOK250_ALLMUNI_P01) |
| `area_no` | pass 内のエリア番号 |

### area_land_mesh_count.tsv

| カラム | 内容 |
|---|---|
| `area` | エリア名 |
| `land_pixels` | 陸地メッシュ数 (temp_stat_hourly.nc から取得) |

### merge_source_manifest.tsv

| カラム | 内容 |
|---|---|
| `kind` | `manifest` / `source` |
| `path` | 元ファイルのフルパス |

---

## 全域の扱い

全域スロットは全 pass のファイルに存在するが、先頭 pass (P01) の値のみを採用する。
後続 pass の全域列は無視される。

---

## 日本語パスの対応

`netCDF4` が日本語を含むパスを直接開けない場合、
Windows API `GetShortPathNameW` で 8.3 形式の短縮パスに変換してリトライする。

---

## 注意事項

- temp_hist 処理は月単位でバッチ読み込みするため、
  1 月分のチャンク (≈100MB) のメモリを使用する。
- 出力先ディレクトリは存在しない場合に自動作成される。
- 出力 TSV の浮動小数点は小数点以下 4 桁で統一する。
