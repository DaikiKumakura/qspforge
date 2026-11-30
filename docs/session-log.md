# qspforge 開発セッション記録（2026-10-05 〜 2026-11-29）

このファイルは、チャットを削除しても作業を再開できるように、やり取りと経緯を時系列でまとめたものです。現在の状態と次の作業は `docs/progress.md`、判断の理由は `docs/analysis-log.md`、環境の使い方は `docs/dev-workflow.md` を参照してください。

## 1. 依頼の始まり

ユーザーが、R パッケージ `qspforge` の要求仕様書 v0.1（SimBiology 同等以上の QSP 総合環境。M0〜M6 の逐次開発、SUNDIALS 7.9.0、独自式言語、常時単位検査、JSON モデル形式、SBML、NLME、GUI など）を貼り付け、次を依頼しました。

1. 設計書を完全に書く
2. タスクを項目化する

守るべき指示:

- **Contributor に Claude を絶対に入れない**（commit の co-author 表記、DESCRIPTION、docs など。`CLAUDE.md` にも記載）
- 会話は日本語、コード・コメント・commit メッセージは英語
- `git commit` / `push` は指示されたときだけ

## 2. 設計書とタスク一覧

- `docs/design/`（README と 01〜07 の 8 ファイル）を作成。v0.1 の曖昧な箇所を決定事項（D-001〜D-196）として確定し、変更点 13 件を README に記録
- `docs/tasks.md` に 143 タスク（M-pre、M0〜M6）を作成
- 未決事項 Q-01〜Q-11 は「推奨案で確定」の指示で確定（CRAN 非対象、libSBML 同梱、共変量・複数回 NCA は v1.1、単位付きリテラルなし など）

**注意:** この設計書は「検証・来歴・SBML・Studio を含む SimBiology 同等」の方針で書かれていて、後述の方針転換（§6）により一部が古くなっています（`docs/progress.md` の「設計書の改訂が必要な箇所」を参照）。

## 3. M0（パッケージ基盤）

- R パッケージの骨格（Apache-2.0、cpp11）、エラー class 8 種、CI workflow（R-CMD-check 4 OS、strict-build、coverage、sanitizers）
- SUNDIALS 7.9.0 を `src/vendor/sundials/` に同梱（CVODES・IDAS・KINSOL と必要最小限の部品。CVODE/IDA は同名関数の衝突で同梱せず）
- `abort`・`printf`・`stdout` を R 向けに差し替える shim（`src/sundials-config/qspforge_sundials_shim.h`）
- Windows で R CMD check が Status OK
- **GitHub リポジトリが無いので CI は一度も実行していない**

## 4. M1（決定論コア）— main にマージ済み

- 単位系、式言語（独自 parser・型/単位検査・記号微分）、モデル構築 API、`dose()`・`variant()`、`validate()`、`simulate()`（CVODES/IDAS、event、rule、DAE、動的コンパートメント）、`.qsp.json` の読み書き
- 参照モデル R01〜R16 と、解析解または独立に計算した参照解との照合（誤差指標 ≤ 1e-6）
- vignette 5 本
- commit: `2ea7a07`、`5ebc95e`（main）

## 5. M2

- **確率的シミュレーション**（SSA、explicit/implicit tau-leaping、Philox 乱数）: 完成。commit `b234141`（ブランチ `m2-stochastic`）
- **SBML 読込・書出し**: libSBML 5.21.2 と expat 2.9.0 を同梱して実装。16 参照モデルが SBML を経由して結果が完全一致。**ブランチ `wip-sbml-libsbml`（commit `f4a2a5c`）に退避**。既知の問題: 適合性テストのスクリプトが、シミュレーションまたは比較の段階でセグメンテーション違反（取り込みだけでは再現しない）、R CMD check の WARNING/NOTE（同梱コード由来）、インストールのコンパイルが数分

## 6. 方針転換（最重要）

### 6.1 採用性の見直し（ユーザー依頼）

アカデミアやメガファーマの臨床薬理担当が「わざわざ使う」ものになっているかを見直すよう依頼されました。測定した結果:

- 1 回の `simulate()` は 28〜38 ms で、ソルバーは 0.2〜1 ms。残りは R 側の検証と仕様組立ての繰り返し
- 厳格な単位チェックが裸のリテラル（`1 + 0.1 * X`、SBML の `time >= 2`）を拒否し、実在モデルを取り込めない
- 同梱した libSBML が「軽量」と衝突

### 6.2 ユーザーの決定

- 「**検証や管理や品質確認系は一切いらない。あくまでも計算などが全て簡単にできるような代物で、高精度かつ軽量で高速なもの。**」
- SBML は「A: 同梱を外す」で進める
- 「**既存のベンダー製品や既存のパッケージではなく、わざわざ使うような代物を作れ**」（繰り返し強調）

## 7. 方針転換後の作業（未コミット、ブランチ `m2-stochastic` の作業ツリー）

- ネイティブ側: 「モデルを 1 回コンパイルして何度でも実行」（`qspforge_compile_` / `qspforge_run_` / `qspforge_run_many_`）。`run_many` は複数スレッドで集団を並列実行し、スレッド数が違っても結果は完全一致
- R 側: `R/engine.R` にコンパイル済みモデルのキャッシュ（モデルの内容をキーにする）
- **来歴（provenance）とモデルハッシュを削除**（結果オブジェクトから `provenance`、`diagnostics` の一部、`qsp_model_hash`）
- vignette `reproducibility.Rmd` を削除、関連するテスト・vignette を更新

### 7.1 rxode2 との実測比較（Windows、R 4.5.3、TMDD モデル）

| 項目 | qspforge | rxode2 |
|---|---|---|
| モデル定義から最初の結果まで | 0.5 秒 | 32.5 秒（C のコンパイル） |
| 1000 人（rtol 1e-8、1 コア） | 約 1.0 秒、誤差 5.7e-7 | 約 1.2 秒、誤差 2.4e-7 |
| 1000 人（12 コア） | 0.14 秒（1 コアと完全一致） | — |
| 依存パッケージ | 4 | 23 |

注: 直列の速度は「同等」であって、勝ってはいません。勝っているのはコンパイル待ちがないこと、依存の軽さ、スレッド数に依存しない再現性です。

## 8. 中断時点

- ユーザーが「このチャットを終了・削除する」ため、記録の保存を依頼 → このファイル群
- 全テストはパス。ただし直前に追加したテスト 1 件が、テスト側の誤り（行列要素の名前が残り `CL.CL` になる。`unname()` が必要）で失敗している。詳細は `docs/progress.md`
