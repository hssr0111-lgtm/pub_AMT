# AMT の文書

AMT は、アメダスの観測気温と標高データから、1時間ごとの気温のメッシュを作り、統計を取るプログラム。この文書は、版 0.5.0.0 の内容。

| 文書 | 内容 | 読む人 |
|---|---|---|
| [01_user_guide.md](01_user_guide.md) | できること、最初の実行、結果の見方 | 利用者 |
| [02_special_features.md](02_special_features.md) | 補間方法の比較、パラメーター探し、等温線の動き、標高と地形の補正、後処理の道具 | 利用者 |
| [03_build.md](03_build.md) | ビルドと、DEM、アメダス、行政区域のデータの準備 | 利用者、開発者 |
| [04_performance.md](04_performance.md) | 処理時間とメモリの実測 | 利用者 |
| [05_config.md](05_config.md) | 設定の一覧 | 利用者 |
| [06_cfg_editor.md](06_cfg_editor.md) | 設定ファイルをブラウザーの画面で編集する方法（画像つき） | 利用者 |
| [07_output.md](07_output.md) | 出力するファイルと列の意味 | 利用者 |
| [08_code_overview.md](08_code_overview.md) | ソースの構成と処理の流れ | 開発者 |

設定の見本は [sample/](../sample/) にある。`[PATH]` と `[AREA]` のパスを直して使う。文字のエディターのほか、ブラウザーで動く[設定エディター](06_cfg_editor.md)でも編集できる。

| 見本 | 内容 |
|---|---|
| [hokkaido_250m.cfg](../sample/hokkaido_250m.cfg) | 最初の実行用。北海道 250m の1日分、区域4、気温の画像あり |
| [hok.cfg](../sample/hok.cfg) | 北海道 250m の複数年（1999～2001年の1月）。区域32、等温線の重心16地点、画像なし |
| [jpn.cfg](../sample/jpn.cfg) | 日本全国 250m の複数年（1999～2001年の1月）。区域31（富山、長野、群馬、栃木）、重心16地点。メモリを約11GB使う |
| [hokkaido_all_areas/](../sample/hokkaido_all_areas/README.md) | 北海道の全188市区町村を、32ずつ6回に分けて解析し、1つの表にまとめる。続けて実行するスクリプト（コマンドプロンプト、PowerShell、bash）つき |

地域ごとの DEM の切り出しの例は [MakeDEM.md](../MakeDEM.md) にある。
