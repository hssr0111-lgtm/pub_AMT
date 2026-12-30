# cnv_tstat_nc2tsv.py 仕様

`temp_stat_hourly.nc` から気温統計（平均・最小・最大・中央値）のTSVファイルを作成する。

hourly / daily / monthly / total の4モードに対応し、エリア・期間・時刻・桁数の絞り込みが可能。C++ 本体の直接出力（TXT）と数値的に一致するよう設計している。

---

## 入力

### temp_stat_hourly.nc（必須）

| 変数 | 内容 |
|---|---|
| `time` | Unix秒、UTC |
| `entity_name` | エリア名。idx=0が全域、idx=1以降がエリア0～31 |
| `avg` | エリア内平均気温（float32） |
| `temp_min` | エリア内最低気温（float32） |
| `temp_max` | エリア内最高気温（float32） |
| `median` | エリア内中央値（float32）。hourlyモードで使用 |

グローバル属性 `num_decimals` を出力桁数の既定値として参照する（`--num_dec` で上書き可）。

### temp_hist_hourly.nc（daily / monthly / total モード時に自動ロード）

`temp_stat_hourly.nc` と同じディレクトリに配置し、ファイル名の `_temp_stat_` を `_temp_hist_` に置換したパスを自動検索する。

| 変数 | 内容 |
|---|---|
| `count` | 0.1℃ビン別ヒストグラム（uint、1000ビン） |

daily / monthly / total の中央値はこのNCから0.5℃ビン（200ビン）に集約して計算する。

読み込み時には `temp_stat_hourly.nc` と `temp_hist_hourly.nc` の `time`、エリア数、エリア名、`count` 形状を検証する。対応しないファイルの組み合わせはエラー終了する。

---

## 出力

NCファイル格納先配下に `TempStat` フォルダを作成し、TSVを出力する。

```text
<ncファイル格納先>\TempStat\
```

ファイル名:

```text
<ncファイル名（_hourlyを除く）>_<mode>[_<フィルタートークン>].tsv
```

例:

```text
HOK250_1999-2001_1-2_temp_stat_monthly.tsv
HOK250_1999-2001_1-2_temp_stat_hourly_m1999_dec2.tsv
HOK250_1999-2001_1-2_temp_stat_total_a0_1.tsv
```

フィルタートークン（指定した場合のみ付与）:

| 条件 | トークン例 |
|---|---|
| `--ym` 指定 | `ym199901` |
| `--date` 指定 | `date19990101` |
| `--years` 指定 | `y1999` |
| `--months` 指定 | `m1_2_3` |
| `--days` 指定 | `d15` |
| `--step` 指定（>1） | `step6` |
| `--area` 指定 | `a0_1_2` |
| `--num_dec` 明示指定 | `dec2` |

ファイル名トークンでは `/` を `_`、`,` を `-` に置換する。
これにより `--days 1/15`（列挙）と `--days 1,15`（範囲指定）のような条件をファイル名上も区別できる。
その他、Windowsファイル名で使用できない文字は `_` に置換する。

---

## TSVフォーマット

### ヘッダ行（3行）

**行1:** モード名

```text
Temperature Stat hourly
```

**行2:** エリア名グループヘッダ（4統計列ごとにエリア名）

```text
[時刻列タブ]	全域			エリア名1			エリア名2	...
```

**行3:** 列名

```text
日時	年	月	日	時	avg	min	max	median	avg	min	max	median	...
```

時刻列の構成はモードごとに異なる。

| mode | 時刻列 |
|---|---|
| hourly | 日時・年・月・日・時（5列） |
| daily | 日時・年・月・日（4列） |
| monthly | 日時・年・月（3列） |
| total | 期間（1列） |

### データ行

各行: `<時刻列>\t<avg>\t<min>\t<max>\t<median>` × エリア数

日時フォーマット:

| mode | 日時列フォーマット |
|---|---|
| hourly | `YYYY/MM/DD HH:00` |
| daily | `YYYY/MM/DD` |
| monthly | `YYYY/MM` |
| total | `YYYY-YYYY_M-M-...`（開始年-終了年_月リスト） |

値が存在しないエリア（NaN）は4列とも空文字で出力する。

---

## 引数

| 引数 | 必須 | 内容 |
|---|---|---|
| `--nc` | 必須 | 入力 `temp_stat_hourly.nc` |
| `--mode` | 任意 | hourly/daily/monthly/total。`/` 区切りで複数指定可。既定: `hourly` |
| `--area` | 任意 | 出力エリア index。未指定は全エリア（全域+全エリア） |
| `--years` | 任意 | 対象年 |
| `--months` | 任意 | 対象月 |
| `--days` | 任意 | 対象日 |
| `--date` | 任意 | 対象日付 |
| `--ym` | 任意 | 対象年月 |
| `--hours` | 任意 | 対象時刻 |
| `--num_dec` | 任意 | 出力小数桁数（1または2）。未指定時はNC属性 `num_decimals` を使用 |
| `--step` | 任意 | 時刻抽出後の間引き。既定: 1（間引きなし） |

`--ym` と `--years/--months/--days` は排他ではないが、`--ym` が指定された場合はym条件を優先する。

---

## mode

### hourly

1時間ごとのNCデータをそのまま出力する。

- avg / min / max: NCの `avg` / `temp_min` / `temp_max` から読み込む
- median: NCの `median` 変数から読み込む（変数が存在しない場合は空）

### daily

同一日の時刻別データを集約する。

- avg: 当日の時間別avgの平均
- min: 当日の時間別minの最小値
- max: 当日の時間別maxの最大値
- median: `temp_hist_hourly.nc` の当日累積ヒストグラムから計算

### monthly

同一月の時刻別データを集約する。

- avg: 当月の時間別avgの平均
- min: 当月の時間別minの最小値
- max: 当月の時間別maxの最大値
- median: `temp_hist_hourly.nc` の当月累積ヒストグラムから計算

### total

対象期間全体を1行に集約する。

- avg: 全時刻のavgの平均
- min: 全時刻のminの最小値
- max: 全時刻のmaxの最大値
- median: `temp_hist_hourly.nc` の全期間累積ヒストグラムから計算

複数モードは `/` で同時指定できる。

```bat
--mode daily/monthly/total
```

---

## 時刻絞り込み

### 年指定（--years）

```bat
--years 1999/2001
```

範囲指定（カンマ区切り）:

```bat
--years 1999,2001
```

1999年・2000年・2001年が対象になる。

### 月指定（--months）

```bat
--months 1/2/3
```

範囲指定:

```bat
--months 1,3
```

1月・2月・3月が対象になる。

### 日指定（--days）

```bat
--days 1/15
```

範囲指定:

```bat
--days 1,15
```

### 日付指定（--date）

特定日:

```bat
--date 19990112
```

範囲指定:

```bat
--date 19990112,19990120
```

### 年月指定（--ym）

特定年月:

```bat
--ym 199901
```

範囲指定:

```bat
--ym 199901,199912
```

### 時刻指定（--hours）

特定時刻:

```bat
--hours 22
```

複数指定:

```bat
--hours 0/6/12/18
```

範囲指定:

```bat
--hours 9,17
```

`hourly` では指定時刻のみを出力し、`daily/monthly/total` では指定時刻だけを集計対象にする。

### 時刻間引き（--step）

絞り込み後のデータをN件ごとに出力する。

```bat
--step 6
```

---

## エリア指定（--area）

エリアインデックス（NCの entity インデックス）で指定する。

| index | 内容 |
|---|---|
| 0 | 全域 |
| 1～32 | エリア0～31 |

単独:

```bat
--area 0
```

複数指定:

```bat
--area 0/1/2
```

範囲指定:

```bat
--area 0,5
```

未指定または `all`:

```bat
--area all
```

全エリア（全域+エリア0～31）を出力する（既定）。

---

## 数値丸め

### avg / min / max

C++ `HsRound(value, nDec+1)` と同一の処理を行う。

```
scale = 10^(num_dec)
number = float32(value) × scale  ※float32 × double → double → float32
number = round(number)            ※半値切り上げ（正負両方向とも0から遠い方向）
number = number / scale           ※float32 / double → double → float32
```

出力時は `f"{result:.{num_dec}f}"` で整形する。

### median

hourlyモードはNCの `median` 変数を float32 のまま `f"{value:.{num_dec}f}"` で整形する（HsRound なし）。

daily / monthly / total の中央値は 0.5℃ビンの累積ヒストグラムから以下の式で計算する。

```
中央値 = TEMP_HIST_MIN + (b + 0.5) × THIST_RES
TEMP_HIST_MIN = -50.0℃
THIST_RES     = 0.5℃
```

C++ の float32 演算と一致するよう `np.float32` で計算する。

---

## 中央値の計算詳細（daily / monthly / total）

0.1℃ビン（1000ビン）のヒストグラムを5ビンごとに集約し、0.5℃ビン（200ビン）の `thist` を生成する。

総カウント数の過半数に達する最初のビン `b` を二分探索で求め、中央値を計算する。

```python
halves = (total + 1) // 2
b = searchsorted(cumsum, halves)
median = TEMP_HIST_MIN + float32(b + 0.5) * THIST_RES
```

カウント総数がゼロのエリアは NaN を出力する（median 列を空文字にする）。

---

## 使用例

以下では入力ファイルを次とする。

```bat
set NC=C:\AMT\Result\20260510C\HOK250_1999-2001_1-2_temp_stat_hourly.nc
```

### 1. hourly（既定）

```bat
python tools\cnv_tstat_nc2tsv.py --nc %NC%
```

### 2. monthly 出力

```bat
python tools\cnv_tstat_nc2tsv.py --nc %NC% --mode monthly
```

### 3. daily / monthly / total を同時出力

```bat
python tools\cnv_tstat_nc2tsv.py --nc %NC% --mode daily/monthly/total
```

### 4. 特定月のhourly

```bat
python tools\cnv_tstat_nc2tsv.py --nc %NC% --mode hourly --months 1
```

### 5. 特定年月のhourly

```bat
python tools\cnv_tstat_nc2tsv.py --nc %NC% --mode hourly --ym 199901
```

### 6. 特定年月のdaily / monthly

```bat
python tools\cnv_tstat_nc2tsv.py ^
  --nc %NC% ^
  --mode daily/monthly ^
  --ym 199901
```

### 7. 2桁指定で出力（NC属性上書き）

```bat
python tools\cnv_tstat_nc2tsv.py --nc %NC% --mode hourly --num_dec 2
```

### 8. 全域のみ抽出

```bat
python tools\cnv_tstat_nc2tsv.py --nc %NC% --mode monthly --area 0
```

### 9. 複数エリア指定

```bat
python tools\cnv_tstat_nc2tsv.py --nc %NC% --mode monthly --area 0/1/2
```

### 10. hourlyを6時間おきに間引き

```bat
python tools\cnv_tstat_nc2tsv.py --nc %NC% --mode hourly --step 6
```

### 11. 特定年・月範囲・total

```bat
python tools\cnv_tstat_nc2tsv.py ^
  --nc %NC% ^
  --mode total ^
  --years 1999,2001 ^
  --months 1/2/3
```

### 12. 22時のみのmonthly

```bat
python tools\cnv_tstat_nc2tsv.py ^
  --nc %NC% ^
  --mode monthly ^
  --hours 22
```

---

## 注意点

### C++ 直接出力との数値差異

C++ 直接出力（TXT）との一致状況:

| モード | 差異 |
|---|---|
| hourly avg/min/max | `-0.00` vs `0.00` の符号のみ差異が僅かに発生する場合あり（実質ゼロ）|
| hourly median | NCのmedian変数をそのまま使用するため一致 |
| monthly/total avg | 完全一致（HOK250D2 1999-2001年1-2月 実績） |
| monthly/total min/max | Multi並列処理（PARALLEL_SLICES）を使用した場合、NC書込み値と C++ 内部バッファが微妙に異なるため 0.1℃ 程度の差異が稀に発生する場合あり |
| monthly/total median | ヒストグラムから再計算するため完全一致 |

### Windows日本語パス

`cnv_bcen_nc2gpx.py` と同様に、日本語を含むパスを `GetShortPathNameW()` で8.3形式に変換してからNCを開く。変換できない場合はASCIIのみの一時フォルダへコピーして読み込む。

INFO例:

```text
INFO: NetCDFライブラリが元パスを直接開けないため、一時ASCIIパスで読み込みます: C:\Users\...\Temp\amt_nc_xxxxx\input.nc
```

出力先は常に元のNCファイル配下の `TempStat` のまま。

### daily モードの中央値

daily の中央値は `temp_hist_hourly.nc` から計算するため正確。C++ が直接出力するdaily TXTは内部バッファ蓄積のタイミング上ずれが生じる場合があり、NCファイル再計算値を正値とする。

### --num_dec の既定値

NC属性 `num_decimals` が存在しない場合は 1 を使用する。

`--num_dec` を明示指定した場合、出力ファイル名に `dec{n}` トークンが付与されるため既存ファイルと衝突しない。
