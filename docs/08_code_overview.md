# コードの説明

ソースを読む、直す人のための案内。

## 1. 構成

| ファイル | 内容 |
|---|---|
| `src/amt.cpp` | `main`、実行モードごとの処理、評価のモード |
| `src/AMTCore.h` | 構造体と定数、関数の宣言。最初に読む |
| `src/AnalConfig.cpp` | 設定ファイルの読込みと検査 |
| `src/AnalCore.cpp` | DEM とアメダスの読込み、海岸からの距離、観測点の表、区域、集計 |
| `src/Interpolation.cpp` | 重みの計算と補間 |
| `src/OpticalFlow.cpp` | 気温の場の動き |
| `src/Output.cpp` | 統計のテキスト、PNG の絵作り |
| `src/OutputRaster.cpp`、`WriteGeoTIFF.h` | GeoTIFF と GeoPackage |
| `src/HsOutputPNG.cpp` | PNG の書出し（libpng と、並列の zlib） |
| `src/HourlyStatNetCDF.h`、`LogStDatNetCDF.h` | NetCDF |
| `src/WriteGRD.h`、`TMD.h`、`Nifsq8.cpp` | 独自のバイナリーと、処理時間の記録 |
| `src/HsCommon.h` | 文字列、INI、ログ、画像の文字 |
| `src/ConvMatrix.h`、`palettes.h`、`Constants.h` | 等温線の抽出、色、定数 |
| `src_ext/stb_truetype.h` | フォントの描画（第三者） |

`tools/` は利用者向けの Python とバッチ、`scripts/` は開発用。

## 2. 処理の流れ

```mermaid
flowchart TD
    A[設定を読む LoadConfig] --> B[DEM を読む InitDEM]
    B --> C[海岸からの距離 CalcCoastDist]
    C --> D{MODE}
    D -->|CONTINUOUS| E[月ごとに区切る RunContinuous]
    D -->|MULTI_YEAR| F[年と月で繰り返す RunMultiYear]
    D -->|評価など| G[RunEvalInterp など]
    E --> H[1か月の処理 RunOneMonth]
    F --> H
    H --> I[月末の統計、確率の出力 FlushMonth]
    I --> J[全期間の出力 FlushRunFinalOutputs]
```

`RunOneMonth` の中:

1. `SetupForMonth`: その月のアメダスを読み、陸のメッシュごとに近くの観測点（最大16点）を選んで、重みを作る。月の初めに1回だけ行う。
2. 1時間ごとに繰り返す。
   - `RunOneMonthPrepareStep`: 結果の置き場を回す。日が変われば日別の統計を出す。
   - `RunOneMonthInterpolateStep`: 補間して、等温線を取り出す。
   - `RunOneMonthOutputStep`: 集計、画像、フロー、GIS。

2つの標準のモードの違いは、月の間のつながり。`CONTINUOUS` は前の月の最後の時刻を引き継ぎ、`MULTI_YEAR` は月ごとに始めからになる。

## 3. 補間の計算

メッシュ p の気温は、近くの観測点 i の、標高を補正した気温の重み付き平均。

```
T(p) = Σ w_i × ( T_i + Γ × (z_p − z_i) + 地形の補正 ) ÷ Σ w_i
```

| 記号 | 内容 |
|---|---|
| `w_i` | 距離で決まる重み。Barnes は `exp(−d² / κ)`、`κ = (観測点の平均の間隔)² × BARNES_KAPPA_FAC`。海岸からの距離の違いで下げる |
| `Γ` | 気温減率 [℃/m] |
| `z_p`、`z_i` | メッシュと観測点の標高 |

重みと標高の補正は、月の中で変わらないか、時間帯だけで変わる。先に計算しておき（`pNbrW`、`pNbrAltW`）、1時間ごとの計算を、掛け算と足し算だけにしている。欠測の点は、その時刻だけ重みを0にする。

## 4. データの持ち方

引数の順は、`DataDEM`（標高）→ `DataAMeDAS`（観測値）→ `DataAnal`（作業場と結果）→ `DataFlow`（フロー）にそろえてある。

| 考え方 | 内容 |
|---|---|
| 陸だけを詰める | 陸のメッシュに通し番号を振り（`pLandToFull`）、計算はその配列で行う |
| 配列を項目ごとに分ける | SIMD で読みやすいように、項目ごとの配列にする。先頭は64バイトにそろえる |
| 結果は `int16` | 気温の500倍（0.002℃刻み）。1時刻ずつ場所を回して使う |
| 等温線はビット | 1メッシュ16ビットで、16の閾値を持つ |
| 観測点の表に整数の版がある | いちばん大きい配列なので、`USE_NBR_FLOAT` で小さくできる |

`nullptr` が正しい状態の配列が多い（設定で使わないもの）。使う前に、設定か NULL を確かめる。

## 5. 速くする工夫

- **複数の時刻を同時に計算する**（`PARALLEL_SLICES`）。観測点の表を1回読む間に最大8時刻を計算する。日の境目と時間帯の境目で区切る。
- **AVX-512** で16メッシュをまとめて計算する。集計と等温線の抽出も同じ。
- **OpenMP** で行、または区間に分ける。等温線の重心は閾値ごとに分ける。
- **数えたものを使い回す**。確率は、同時に計算した時刻の分を数えてから1回だけ足す。「閾値以上」は、有効な回数から「閾値を下回る」を引いて求める。同じ等温線に着いた地点は、重心を計算し直さない。
- **同じ区域のファイルは1回だけ読む**。全部の区域を1回の走査で振り分ける。
- **PNG を同時に作る**（`ENGINE = 1`）。同時に計算した時刻の画像を区間に分け、まとめて並列に圧縮する。1枚分がそろったら、メモリからファイルへ1回で書く。
- **時間のかかる NetCDF は裏で書く**。時別のヒストグラムだけ、月末に別のスレッドへ任せる。netCDF は同時に1つのスレッドからしか使えないので、`s_mtxNetCDF` で順番を守る。書けなかったときのエラーは、次の月末か最後に出る。

実測は [04](04_performance.md)。

## 6. 数値を変えるときに守ること

- 本体のテキストと、NetCDF を `tools/` で変換したテキストは、同じ数値にする。四捨五入は、出す桁の1つ下で行う。
- `PARALLEL_SLICES` が1でも8でも、結果を変えない。
- ヒストグラムの刻みなどの定数は、`AMTCore.h`、`HourlyStatNetCDF.h`、`tools/cnv_thist_nc2tsv.py` で同じ値にする。
- GRD のファイルは毎回バイト列が変わる。比べるときは、展開した値かテキストと NetCDF で比べる。

字下げはタブ（幅4）。関数には、機能、引数、戻り値、備考を書いた見出しのコメントを付ける。

## 7. 変更の例

| したいこと | 直す所 |
|---|---|
| 設定を増やす | `AMTCore.h` の `ConfigCore`、`AnalConfig.cpp` の `InitConfigCore`（既定）と `LoadConfigCore`（読込み）、`docs/05_config.md` |
| 補間方法を増やす | `AMTCore.h` の `INTERP_*`、`Interpolation.cpp` の `CalcWeight` |
| 統計を増やす | `AnalCore.cpp`（集計）、`Output.cpp`（テキスト）、`HourlyStatNetCDF.h`（NetCDF）、`tools/` の変換 |

ビルドは [03の2章](03_build.md#2-ビルドする)。自動の試験はない。変更の前後で同じ設定を実行し、テキスト、NetCDF、画像を比べる。
