# 現状と次の一手（2026-11-29 時点）

## 方針（ユーザー決定。変更しないこと）

- **計算が簡単にできて、高精度・軽量・高速**であること
- **検証・管理・品質確認・来歴・ハッシュ・適合性テストを目的とする機能は作らない**（コード自体のユニットテストは通常どおり書く）
- 既存の製品・パッケージ（NONMEM、Monolix、nlmixr2、Pumas、mrgsolve、rxode2、SimBiology、Simcyp、PK-Sim）を使い続ける理由より、**わざわざこちらを選ぶ理由**を持つこと
- Contributor に Claude を入れない。commit / push は指示されたときだけ

## Git の状態

| ブランチ | 内容 |
|---|---|
| `main` | M0 + M1（commit `2ea7a07`、`5ebc95e`） |
| `m2-stochastic` | main + 確率的シミュレーション（`b234141`）。**現在のブランチ。作業ツリーに未コミットの変更が多数あり（下記）** |
| `wip-sbml-libsbml` | SBML 取込・書出し + libSBML/expat 同梱（`f4a2a5c`）。方針転換により退避（削除しない） |
| `m1-reference` | main に統合済み（不要なら削除可） |

`CLAUDE.md` は意図的に commit していない（未追跡）。

### 未コミットの変更（`m2-stochastic` の作業ツリー）

- 新規: `R/engine.R`（コンパイル済みモデルのキャッシュ、`qsp_simulate_many`）
- 変更: `src/solver/*`（`RunInputs`、compile/run/run_many の入口）、`src/model/spec.*`、`src/model/compiled_model.h`、`R/simulate.R`、`R/result.R`（来歴の削除）、`R/json.R`（ハッシュの削除）、`tools/gen-makevars.R`（`-pthread`）、テスト、vignette
- 削除: `vignettes/reproducibility.Rmd`

## 直近のテスト状況

`R_LIBS=<rlib> Rscript` によるテストで、最後の全体実行は 1 件を除きパス。失敗している 1 件は新規追加のテスト `native batch runs agree with single runs ...`（`tests/testthat/test-simulate.R`）。

- 原因: テスト側の誤り。`ov[i, "CL"]` は名前付きの値で、`c(CL = ov[i, "CL"])` の名前が `CL.CL` になる
- 修正: `c(CL = unname(ov[i, "CL"]))`、`c(central = unname(ov[i, "central"]))` にする
- 修正後に全体を再実行して、パスすることを確認してから commit する

## 次の作業（優先順）

1. 上記のテスト修正 → 全テスト → commit（`m2-stochastic`）
2. **単位チェックを「関門」から外す**: 変数同士の不一致（`mg + h`）は従来どおりエラー、裸の数値リテラルは通す（隣の量の単位を採用）。`validate()` の厳格モードは任意にする（品質確認機能としては扱わない）。SBML の `time >= 2` や `1 + 0.1 * X` が通ること
3. **使いやすい公開 API**: 集団シミュレーション（`population()` と `simulate(population)`、`qsp_simulate_many` を土台に）、標準モデルの 1 行生成（1〜3 コンパートメント、経口吸収、TMDD、間接反応など）、短いモデル記述（テキスト）、結果を tidy な長い形式で取れる `as.data.frame`
4. **速さの追加改善**: 解析的な線形 PK の閉形式解（誤差ゼロ、速い）、大規模モデル向けの疎なヤコビ行列（現在は dense。500 種で 1 回 3 秒）、1 回ごとの SUNDIALS 準備の再利用
5. **推定・感度**: 解析的な勾配を使う `fit()`、`sensitivity()`（CVODES）。NLME は nlmixr2 への委譲にするか、範囲から外すかを決める
6. 設計書とタスク一覧の改訂（下記）
7. 配布方法の判断（CRAN に載せるか。企業の R 環境は CRAN/Posit のスナップショットが前提。現状は GitHub のみ）
8. GitHub リポジトリを作って push し、4 OS の CI を初めて実行する（push はユーザーの指示が必要）
9. SBML をどう扱うか（軽い任意機能として別パッケージにするか、`wip-sbml-libsbml` から必要部分だけ戻すか）

## 設計書の改訂が必要な箇所（`docs/design/`、`docs/tasks.md`）

方針転換により、次の記述は古くなっています（まだ直していません）。

- 来歴（provenance）・モデル SHA-256・正規化 JSON によるハッシュ（03 §3.11、05 §5.2、07 など）→ 削除。`.qsp.json` は「読みやすい決定的な保存形式」として残す
- 「常時単位検査・OFF なし」（02 §2.10、D-022、Q-11）→ 見直し（上記 2）
- SBML（05 §5.3、D-196、タスク T2-SBM-*）→ 同梱をやめた
- 相互検証・適合性テスト・SimBiology 対応表・Studio（GUI）の位置づけ（05 §5.7、07 §7.6、§7.11、M5、M6）→ 範囲外または後回し
- コンパイル 1 回・実行多数の仕組み（06 §6.2）→ 実装済みの内容を反映

## 測定済みの強みと弱み（rxode2 との比較。詳細は `docs/session-log.md` §7.1）

- 強み: モデル定義から結果まで 0.5 秒（rxode2 は 32.5 秒）、依存 4 個（rxode2 は 23）、スレッド数が違っても結果が完全一致、既定設定の精度が高い
- 弱み: 直列の速度は rxode2 と同等止まり、大規模モデル（dense ヤコビ行列）、共変量とデータ駆動の投与（NONMEM 形式）が未設計、CRAN に載せないこと
