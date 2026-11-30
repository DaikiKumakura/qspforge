# 開発環境の使い方（この PC）

## 環境

- Windows 11、R 4.5.3（`C:\Program Files\R\R-4.5.3\bin`）、Rtools45（`C:\rtools45`）
- R 4.5.1 は一部のファイルが無く（`R.exe` なし）使えない。**R 4.5.3 を使うこと**
- 12 コア。`MAKEFLAGS=-j12` でコンパイルが並列になる
- 追加パッケージ: `decor` は未導入のため `devtools::load_all()` は使わず、インストールしてからテストする
- rxode2 5.1.8、nlmixr2 は導入済み（比較用）。mrgsolve は未導入

## 作業の流れ（`R CMD INSTALL` 経由）

1. `Rscript tools/gen-makevars.R`（`src/` のファイルを追加/削除したら必ず実行。`src/Makevars` と `Makevars.win` を生成）
2. `Rscript -e 'roxygen2::roxygenise(load_code = "source")'`（`NAMESPACE` と `man/` を更新。`devtools` の読込は使わない）
3. `MAKEFLAGS=-j12 R CMD INSTALL --no-multiarch --library=<ライブラリ> .`
4. `R_LIBS=<ライブラリ> Rscript -e "testthat::test_dir('tests/testthat', package='qspforge', load_package='installed', reporter='summary')"`

新しいネイティブ関数は `src/init.cpp` に手で登録する（`QSP_CALL`）。コード生成はしない。

R CMD check:

```sh
R CMD build --no-manual .
R CMD check --no-manual qspforge_0.0.0.9000.tar.gz
```

最後に R CMD check が Status OK だったのは M1 の時点（Windows）。現在の作業ツリーでは未実行。

## ベンチマーク

`tools/bench/` に、rxode2 との比較で使ったベンチマークを保存しています。セッション中に使った元のスクリプトは一時フォルダごと消えたため、同じ内容を整理して書き直したものです。2026-11-30 に4本とも実行し、`vs-rxode2.R` の測定上の不具合2つ（タイマーの分解能、rxode2 のキャッシュ）を直しました。結果と 7.1 の記録との比較は `docs/session-log.md` §7.1a にあります。

- `vs-rxode2.R`: モデル定義から最初の結果まで、1 回の実行（best of 40）、精度、依存数・インストールサイズ
- `population.R`: 1000 人の集団を 1/4/12 コアで実行、スレッド数による結果の一致、rxode2 との比較、準備と積分の時間の内訳
- `equal-accuracy.R`: 同じ許容誤差での速度と誤差の比較
- `model-size.R`: 種の数を変えたときの 1 回の実行時間

`qspforge` と `rxode2` を事前にインストールしておくこと。集団の実行は内部関数 `qspforge:::qsp_simulate_many` を使う。

## 参考: ファイルの構成

- `R/`: 公開 API と内部関数（`engine.R` がコンパイル済みモデルのキャッシュ）
- `src/expression/`: 式の parser・型/単位検査・記号微分・命令列
- `src/model/`: コンパイル済みモデル（`compiled_model.*`）、入力の変換
- `src/solver/`: CVODES/IDAS の駆動（`simulator.cpp`）、確率的シミュレーション（`stochastic.cpp`）、共通部（`runtime.cpp`）、入口（`simulate_entries.cpp`）
- `src/util/`: SHA-256、乱数（Philox）、数値の書式
- `inst/examples/`: 参照モデル（`tools/make-reference.R` で生成）
- `tests/testthat/reference/`: 数値参照解（R07〜R09）
- Claude のメモリ（Claude Code の自動記憶）: `C:\Users\daiki\.claude\projects\C--Users-daiki-Desktop-codex-qspforge\memory\`（プロジェクトの経緯、方針、採用性の見直し）
