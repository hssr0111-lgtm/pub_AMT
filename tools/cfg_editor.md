# cfg_editor.html

AMT の設定ファイル（`.cfg`）を、ブラウザーの画面で編集する道具。HTML ファイル1つで動き、通信はしない。Edge か Chrome で開いて使う。

使い方は、画面の画像つきの[設定エディターの説明](../docs/06_cfg_editor.md)にある。

## 項目を増やすとき（開発者向け）

AMT に設定のキーを加えたときは、`cfg_editor.html` の「項目の定義」（`SCHEMA`）にも加える。加えていないキーは「AMT が読まないキー」と表示されるが、消えることはない。範囲や既定値は、`src/AnalConfig.cpp` に合わせる。

画面を変えたときは、`docs/img/cfg_*.png` も撮り直す。
