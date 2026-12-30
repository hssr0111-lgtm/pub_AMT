# cnv_thist_nc2tsv.py 仕様

`temp_hist_hourly.nc` から気温ヒストグラム（比率%／カウント）のTSVファイルを作成する。

hourly / daily / monthly / total の4モードに対応し、AMT C++ 本体の直接出力（`OutputTempHist{Hour,Day,Mth,All}` のTXT）と数値的に完全一致するよう設計している。

ビン定義定数は `AMTCore.h` と厳密一致必須（`TEMP_HIST_MIN=-50` / `TEMP_HIST_MAX=50` / `TEMP_HIST_RES=0.1` / `TEMP_HIST_BINS=1000` / `THIST_BINS=200`）。定数変更時は AnalCore.cpp / HourlyStatNetCDF.h / 本スクリプトの3者連動更新が必要。

---

## 入力

### temp_hist_hourly.nc（必須）

| 変数 | 内容 |
|---|---|
| `time` | Unix秒、UTC |
| `area_name` | エリア名。idx=0が全域、idx=1以降がエリア0～31 |
| `count` | 0.1℃ビン別ヒストグラム（time × area × 1000ビン） |

以下のグローバル属性を出力条件の既定値として参照する（同名引数で上書き可）。

| 属性 | 対応引数 | 属性なし時の既定 |
|---|---|---|
| `output_bin_min` | `--min` | -30 |
| `output_bin_max` | `--max` | 15 |
| `output_bin_width` | `--bin` | 1 |
| `count_flag` | `--fg_cnt` | 0 |
| `num_decimals` | `--num_dec` | 1 |

---

## 出力

NCファイル格納先配下に `TempHist` フォルダを作成し、TSVを出力する。

```text
<ncファイル格納先>\TempHist\
```

ファイル名:

```text
<ncファイル名（_hourlyを除く）>_<mode>[_<フィルタートークン>][_<出力条件トークン>].tsv
```

フィルタートークン（指定した場合のみ付与）:

| 条件 | トークン例 |
|---|---|
| `--ym` 指定 | `ym199901` |
| `--date` 指定 | `date19990101` |
| `--years` 指定 | `y1999` |
| `--months` 指定 | `m1_2_3` |
| `--days` 指定 | `d15` |
| `--hours` 指定 | `h22` |
| `--step` 指定（>1） | `step6` |
| `--area` 指定 | `a0_1` |

出力条件トークン（NC属性でなく引数で明示した場合のみ付与）:

| 条件 | トークン例 |
|---|---|
| `--min` | `min-30` |
| `--max` | `max15` |
| `--bin` | `bin5` |
| `--fg_cnt` | `cnt1` |
| `--num_dec` | `dec2` |

ファイル名トークンでは `/` を `_` に置換する。その他、Windowsファイル名で使用できない文字も `_` に置換する。

文字コードはUTF-8、改行はCR+LF。

---

## TSVフォーマット

### ヘッダ行（3行）

**行1:** モード名と出力bin幅

```text
Temperature Histogram monthly (bin=1)
```

**行2:** ブロック種別（比率 % ／ `--fg_cnt 1` 時はカウントも）

**行3:** 列名（時刻列 + `bin(°C)` + エリア名 × ブロック数）

| mode | 時刻列 |
|---|---|
| hourly | 日時・年・月・日・時（5列） |
| daily | 日時・年・月・日（4列） |
| monthly | 日時・年・月（3列） |
| total | 期間（1列） |

### データ行

1行 = 1集計期間 × 1出力bin。出力binごとに、エリア別の比率%（および `--fg_cnt 1` 時はカウント）を出力する。

- 比率% = `そのbinのカウント ÷ 出力範囲内の総カウント × 100`。C++ `HsRound(value, num_dec+1)` と同一の丸め（float32演算・半値切り上げ）を行う
- bin ラベルは `+5` / `-20` のような符号付き整数（出力binの下限気温）
- **最初の出力bin は範囲下限以下をすべて含み、最後の出力bin は範囲上限以上をすべて含む**（C++ TXT出力と同じ端の扱い）

total の期間列は `YYYY-YYYY_M-M-...`（抽出後の開始年-終了年_月リスト）。

---

## 引数

| 引数 | 必須 | 内容 |
|---|---|---|
| `--nc` | 必須 | 入力 `temp_hist_hourly.nc` |
| `--mode` | 必須 | hourly/daily/monthly/total。`/` 区切りで複数指定可 |
| `--min` | 任意 | 出力bin最低気温[℃]。未指定はNC属性 `output_bin_min` |
| `--max` | 任意 | 出力bin最高気温[℃]。未指定はNC属性 `output_bin_max` |
| `--bin` | 任意 | 出力bin幅[℃]。未指定はNC属性 `output_bin_width` |
| `--fg_cnt` | 任意 | カウント列出力（0/1）。未指定はNC属性 `count_flag` |
| `--num_dec` | 任意 | 比率の小数点以下桁数（1または2）。未指定はNC属性 `num_decimals` |
| `--area` | 任意 | 出力エリア index。`0`、`0/1/2`、`0,5`（範囲）、`all`。未指定はall |
| `--years` | 任意 | 対象年。例: `1999/2001`（列挙）または `1999,2001`（範囲） |
| `--months` | 任意 | 対象月 |
| `--days` | 任意 | 対象日 |
| `--date` | 任意 | 対象日付。例: `20230112` または `20230112,20230120` |
| `--ym` | 任意 | 対象年月。例: `202301` または `202301,202312` |
| `--hours` | 任意 | 対象時刻。例: `22`、`0/6/12/18`、`9,17` |
| `--step` | 任意 | 抽出後の時刻間引き。既定: 1 |

時刻絞り込みの書式は `cnv_tstat_nc2tsv.py` と共通（`/`=列挙、`,`=範囲）。`--date` 指定時は `--years/--months/--days` より優先、次に `--ym` を優先する。

### 出力範囲の制約

- `--min` < `--max`、かつ `(--max - --min)` が `--bin` で割り切れること
- `--min`/`--max` は -50～50 の範囲内
- 出力bin数（`(max-min)/bin + 1`）は101以下（既存TXT互換）

---

## mode

| mode | 集計単位 | 内容 |
|---|---|---|
| hourly | 1時刻 | NCの時刻別ヒストグラムをそのまま出力 |
| daily | 1日 | 同一日の時刻別ヒストグラムを累積 |
| monthly | 1月 | 同一月の時刻別ヒストグラムを累積 |
| total | 全期間 | 抽出された全時刻を1行群に累積 |

いずれも0.1℃ビン（1000ビン）を5ビンごとに0.5℃ビン（200ビン）へ集約してから、出力bin幅へ再集約する（C++ の `pTHist*Buf` と同じ経路）。

複数モードは `/` で同時指定できる。

```bat
--mode daily/monthly/total
```

NCの `count` 変数は256時刻単位のチャンクで読み込むため、長期間NCでもメモリ消費は一定。

---

## 使用例

以下では入力ファイルを次とする。

```bat
set NC=C:\AMT\Result\20260510C\HOK250_1999-2001_1-2_temp_hist_hourly.nc
```

### 1. monthly 出力（NC属性のbin条件をそのまま使用）

```bat
python tools\cnv_thist_nc2tsv.py --nc %NC% --mode monthly
```

### 2. daily / monthly を同時出力、bin範囲指定

```bat
python tools\cnv_thist_nc2tsv.py --nc %NC% --mode daily/monthly --min -30 --max 15
```

### 3. 特定日・22時のみの hourly

```bat
python tools\cnv_thist_nc2tsv.py ^
  --nc %NC% ^
  --mode hourly ^
  --date 19990112 ^
  --hours 22
```

### 4. カウント列付き・2桁比率で total

```bat
python tools\cnv_thist_nc2tsv.py --nc %NC% --mode total --fg_cnt 1 --num_dec 2
```

### 5. 全域のみ・5℃binで monthly

```bat
python tools\cnv_thist_nc2tsv.py --nc %NC% --mode monthly --area 0 --bin 5
```

---

## 注意点

### C++ 直接出力との一致

集計式（時間→日→月→全期間の累積ヒストグラム合算）・丸め（`hs_round` = C++ `HsRound` のfloat32再現）・カラム順序を AnalCore.cpp / Output.cpp と一致させており、同条件のC++ TXT出力とバイト一致する。カラム名・順序・書式は変更不可（回帰検証の同期点）。

### Windows日本語パス

`cnv_bcen_nc2gpx.py` と同様に、日本語を含むパスを `GetShortPathNameW()` で8.3形式に変換してからNCを開く。変換できない場合はASCIIのみの一時フォルダへコピーして読み込む。出力先は常に元のNCファイル配下の `TempHist` のまま。
