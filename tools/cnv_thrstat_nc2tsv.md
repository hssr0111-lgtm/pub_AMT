# cnv_thrstat_nc2tsv.py

`threshold_stat_hourly.nc` を TSV に変換し、必要に応じて日別・月別・全期間に集約します。

## 基本

```bat
python tools\cnv_thrstat_nc2tsv.py ^
  --nc <threshold_stat_hourly.nc> ^
  --mode hourly/daily/monthly/total
```

出力先は NetCDF と同じフォルダ配下の `ThresholdStat` です。

## 主な引数

| 引数 | 内容 |
|---|---|
| `--nc` | 入力 `threshold_stat_hourly.nc` |
| `--mode` | `hourly` / `daily` / `monthly` / `total`。`/` 区切りで複数指定可 |
| `--threshold` | 閾値指定。`-20/-15/-10` は個別指定、`-20,-10` は範囲指定 |
| `--area` | entity index 指定。全域は `0`。未指定は全entity |
| `--fg_cnt` | hourlyでピクセル数列を出すか。未指定は `1` |
| `--num_dec` | ratioの小数点以下桁数。未指定はNetCDF属性 `num_decimals` |
| `--years` | 年指定。例: `1999/2000` または `1999,2001` |
| `--months` | 月指定。例: `1/2/3/12` または `1,3` |
| `--days` | 日指定。例: `15` または `1,10` |
| `--date` | 日付指定。例: `20230112` または `20230112,20230120` |
| `--ym` | 年月指定。例: `202301` または `202301,202312` |
| `--hours` | 時刻指定。例: `22`、`0/6/12/18`、`9,17` |
| `--step` | 抽出後の時刻間引き。既定は `1` |

## hourly出力

NetCDF内の `ratio_c*` と `cnt_c*` を時刻ごとに横持ちで出力します。

列:

```text
日時, 年, 月, 日, 時, ratio_<閾値>_<エリア>..., cnt_<閾値>_<エリア>...
```

`--fg_cnt 0` の場合、`cnt_*` 列は出力しません。

## daily/monthly/total出力

各閾値・各エリアごとに1行で集約します。

列:

```text
集計, 年, 月, 日, 時刻数, 閾値, エリア,
ratio_avg, ratio_min, ratio_max,
cnt_avg, cnt_min, cnt_max, cnt_sum, exist_steps
```

| 列 | 内容 |
|---|---|
| `ratio_avg/min/max` | 面積率[%]の平均・最小・最大 |
| `cnt_avg/min/max` | ピクセル数の平均・最小・最大 |
| `cnt_sum` | ピクセル時数。時間積分的な面積規模の評価に使う |
| `exist_steps` | `cnt > 0` だった時刻数 |

## 使用例

### すべての閾値・エリアを日別/月別に変換

```bat
python tools\cnv_thrstat_nc2tsv.py ^
  --nc C:\AMT\Result\20260511A\HOK250P1C_1999-1999_1_threshold_stat_hourly.nc ^
  --mode daily/monthly
```

### 夜22時だけを日別・月別・全期間で集約

```bat
python tools\cnv_thrstat_nc2tsv.py ^
  --nc C:\AMT\Result\20260511A\HOK250P1C_1999-1999_1_threshold_stat_hourly.nc ^
  --mode daily/monthly/total ^
  --hours 22
```

### 閾値を複数指定し、全域とエリア1のみ出力

```bat
python tools\cnv_thrstat_nc2tsv.py ^
  --nc C:\AMT\Result\20260511A\HOK250P1C_1999-1999_1_threshold_stat_hourly.nc ^
  --mode hourly/daily ^
  --threshold -20/-15/-10 ^
  --area 0/1
```

### 閾値範囲を指定

```bat
python tools\cnv_thrstat_nc2tsv.py ^
  --nc C:\AMT\Result\20260511A\HOK250P1C_1999-1999_1_threshold_stat_hourly.nc ^
  --mode monthly ^
  --threshold -20,-10
```

範囲指定は、NetCDFに存在する閾値のうち指定範囲内のものだけを対象にします。

## 注意

`threshold_stat_hourly.nc` は `T < 閾値` 側の時系列統計です。`threshold_hi_stat_monthly.txt` 相当の `T > 閾値` は、現時点ではこのNetCDFから厳密復元しません。
