# 07. Quality, Testing, Release

## 7.1 Test policy

- 全公開 API に testthat test（正常系・全 error 分岐）。
- 全 error 条件は class まで検証する（`expect_error(class = "qspforge_unit_error")`）。message 文言は snapshot test。
- 再利用 C++ 部品（parser、unit、sha256、philox、JCS 数値整形、qnorm）は R 経由の unit test に加え、公開 test vector で検証。
- 乱数を使う test は seed 固定。
- coverage 目標: R 90%、C++ 85%（covr）。

## 7.2 Reference models

`inst/examples/` に `.qsp.json`、`tests/testthat/reference/` に数値 reference 解（CSV）と SHA-256 manifest を置き、生成 script は `tools/make-reference.R` とする（R CMD check 時に test から読めるよう tests/testthat 配下に置く）。

| # | model | reference |
|---|---|---|
| R01 | 1-compartment IV bolus | analytic `C = D/V·exp(−k t)`（反復投与は重ね合わせ） |
| R02 | 1-compartment infusion | analytic（infusion 中・後） |
| R03 | 2-compartment PK | analytic（bi-exponential） |
| R04 | first-order absorption（depot + reaction） | analytic（Bateman） |
| R05 | Michaelis–Menten elimination | analytic（Lambert W） |
| R06 | receptor-ligand binding | analytic（閉鎖系は Riccati 型で解析解をもつ。平衡条件も確認） |
| R07 | TMDD（full） | 高精度数値解 |
| R08 | indirect response（Type I–IV） | 高精度数値解 |
| R09 | tumor growth inhibition（Simeoni 型） | 高精度数値解 |
| R10 | dynamic compartment（V が ODE で変化、concentration basis） | analytic（構成した厳密解） |
| R11 | assignment rule model | analytic |
| R12 | event model（状態依存 trigger + 時刻 trigger） | analytic（区間ごと解析解と event 時刻） |
| R13 | DAE model（代数制約付き） | analytic |
| R14 | stochastic birth–death | 理論平均・分散（§7.4） |
| R15 | UX 受入例（§1.5） | analytic |
| R16 | 初期化順序（§3.3 の各段階が観測できる model） | 期待値の手計算表 |

高精度数値解は次の 2 つを独立に計算し、§7.3 の指標で互いに 1e-9 以内、かつ RK4 の Richardson 誤差推定が 1e-11 以下のときだけ採用する（2026-10-08 改訂。旧案の deSolve `radau` は新規依存の追加を避けるため不採用。deSolve は将来 Suggests として追加照合に使ってよい）:

1. qspforge（rtol = 1e-12, atol = 1e-14）
2. モデル式を `tools/make-reference.R` 内に R で別途手書きし、固定刻みの古典的 RK4 を刻み h と h/2 で解いて Richardson 外挿した値（SUNDIALS にも qspforge の式処理にも依存しない）

CSV には (2) の値を 17 有効桁で書き、生成物の SHA-256 を `tests/testthat/reference/MANIFEST` に記録する。

## 7.3 Numerical acceptance criteria

誤差指標（output ごと）:

```text
e = max_t |y(t) − y_ref(t)| / max(|y_ref(t)|, 1e-3 · max_t |y_ref(t)|)
```

- 通常 model（既定 tolerance rtol = 1e-8, atol = 1e-10）: `e <= 1e-6`。
- reference 解の誤差が solver tolerance より大きい疑いがある場合は reference test を再設計する（tolerance を緩めて合格させない）。
- 「プロットが似ている」で合格としない。
- event 時刻: analytic 時刻との差 `<= 1e-6 · max(1, t)`（2026-10-05 改訂。旧基準 1e-8 は既定 rtol = 1e-8 と整合しない: 状態依存 event の時刻誤差は「状態の大域誤差 / 交差時の傾き」で決まり、実測で相対 7.6e-8 程度になるため。時刻 trigger は tstop で厳密に停止するので誤差 0）。

## 7.4 Stochastic test

- R14: N = 10000 realization（population 経由）で時刻 t の平均・分散が理論値の 99.9% 信頼区間内（多重比較は時刻数で Bonferroni 補正）。
- SSA / tau の分布比較は SBML Test Suite stochastic case の手順（平均・標準偏差の z 検定）に従う。
- 同 seed での bit 再現、`cores` 違いでの bit 一致。

## 7.5 その他の必須 test

- `write → read → write` byte 一致、hash 安定性（固定 model の hash 値を golden として保持）。（2026-11-30 改訂: hash 安定性 test は model hash の廃止とともに不要。byte 一致は維持）
- 最適化あり/なしの bit 一致（§6.4）。
- adjoint vs forward 感度一致、forward 感度 vs 有限差分（相対 1e-5）。
- fit: 既知 parameter で生成した無ノイズ data から推定値が真値と相対 1e-6 一致、ノイズ data で SE が Monte Carlo SD と整合（探索的 test、nightly）。
- Sobol: Ishigami 関数相当 model で解析値と CI 内一致。Morris: 既知の線形 model で μ* が係数と一致。
- safety test（§6.9）。

## 7.6 Cross-backend validation

> **2026-11-30 改訂:** 相互検証・適合性テストを目的とする機能は作らない。README §0.0 参照。

R01–R11, R15 について qspforge native / rxode2 / mrgsolve を同一 tolerance（rtol 1e-8, atol 1e-10）で実行し、§7.3 の指標で `e <= 1e-5` を要求。超過したら release 禁止。backend 非対応 model（event, DAE）は対象外として表に明記。CI では optional job（backend package を install した環境）で実行。

## 7.7 CI

GitHub Actions（r-lib/actions）。

| job | 環境 |
|---|---|
| R CMD check | Windows x86-64, Linux x86-64 (Ubuntu), macOS arm64 × R release / R 4.4（macOS x86-64 は 2026-12-06 に除外: GitHub の runner が割り当てられない。CRAN 側の検査に任せる） |
| sanitizers | Linux, ASan + UBSan（nightly） |
| coverage | Linux, covr |
| reference | 全 reference test |
| backends | rxode2, mrgsolve, nlmixr2, PKNCA 導入環境（cross-backend, NLME, NCA） |
| sbml-suite | SBML Test Suite（M2 以降） |
| studio | shinytest2（M5 以降） |
| benchmark | 定期実行、結果を artifact として保存 |

`R CMD check` は ERROR / WARNING / NOTE 0（NOTE は理由を `cran-comments.md` に記録した既知のもののみ許容）。

## 7.8 Performance benchmark（Q-08、暫定値）

基準機: GitHub Actions ubuntu-latest、単一 core。

| benchmark | 暫定閾値 |
|---|---|
| R07 TMDD 168 h、出力 0.1 h 刻み、1 run | < 50 ms（compile 込み < 200 ms） |
| R03 2-cmt PK population 1000 subjects × 7 dose | < 5 s（cores = 1）、cores = 4 で < 2 s |
| 50-state QSP model 1 run | < 500 ms |
| fit: R04、50 観測、3 parameter | < 2 s |

mrgsolve / rxode2 との相対比較も記録する（閾値ではなく報告）。

## 7.9 Versioning

- Semantic Versioning。0.x.y = development、1.x.y = stable。
- package version と model schema version は独立（例: package 1.4.0 / schema 1.1）。
- 1.x 内で既存 model file を読めなくする変更は禁止。schema 変更時は migration を提供。
- `NEWS.md` に全変更を記録。

## 7.10 Milestones

> **2026-11-30 改訂:** M2 の SBML 部分、M5（Studio）、M6 の parity・SBML 適合の条件は範囲外。M2 の確率的シミュレーション（SSA、explicit/implicit tau）は実装済み（branch `m2-stochastic`）。README §0.0 参照。

並行開発しない。各 milestone の全 test 合格前に次へ進まない（MUST）。

| M | 内容 | 完了条件 |
|---|---|---|
| M0 Foundation | package skeleton, CI（4 OS）, license, coding standard, error classes, versioning, SUNDIALS vendoring と最小 build | 空 package が全 OS で check 通過、SUNDIALS が link され version を返す |
| M1 Deterministic core | qsp_model, 全 component, units, expression, validation, dose, variant, CVODE, IDA, events, qsp_result, JSON save/load, hash, provenance, plot（result/model）, UX 受入 | R01–R13, R15, R16 合格 |
| M2 Standards & stochastic | SBML import/export, SBML Test Suite, SSA, explicit tau, implicit tau | R14 合格、SBML suite 失敗 0 |
| M3 Analysis | least squares, ML, local/adjoint sensitivity, Sobol, Morris, MPGSA, NCA | §7.5 該当 test 合格 |
| M4 Population | population, Monte Carlo, nlmixr2 adapter（FO, FOCE, FOCEI, SAEM, Laplace, AGQ）, virtual population 基盤, cross-backend | §7.6 合格 |
| M5 Studio | 6 tab, table editor, network 図, script 書出し | shinytest2 合格 |
| M6 v1.0 | parity 表完成、SBML 適合完了、全 CI、reference 完了、文書完成、benchmark、license review | 全条件 |

## 7.11 SimBiology parity（v1.0 受入）

> **2026-11-30 改訂:** **範囲外**。目標は SimBiology との機能同等ではなく、選ぶ理由（簡単・高精度・軽量・高速）を持つこと。README §0.0 参照。

SimBiology R2026b を baseline とし、以下を全て「実装済み・test 済み」で満たす: QSP/PBPK/PKPD modeling、compartment/species/parameter、reaction、rules、events、dose、variants、deterministic ODE、DAE、SSA、tau-leaping、parameter estimation、NLME、NCA、local sensitivity、global sensitivity、Monte Carlo、population simulation、SBML、GUI model builder、GUI analysis、batch execution（population data.frame による sweep / `Rscript` 実行）、standalone R execution（`Rscript` で GUI なし実行）。

上位要件（SimBiology を上回る項目）: adjoint sensitivity、full calculation provenance、model SHA-256、canonical JSON model format、open-source native engine、solver diagnostics exposure、parallel reproducibility、explicit unit checking、no proprietary project format、optional interchangeable backends、将来の SED-ML / PEtab / OMEX 対応。

parity 表は `docs/parity.md` に機能ごとの対応 API・test file・既知の差異を記載する。

## 7.12 Documentation

- 全 export 関数の roxygen2 文書（全引数・返り値・error 条件・例）。
- vignettes: `getting-started`, `model-building`, `units`, `dosing-and-events`, `fitting`, `sensitivity`, `population`, `sbml`, `reproducibility`（provenance と hash）, `studio`。
- pkgdown site。

## 7.13 Definition of Done

各機能は以下の全てを満たして完成とする（いずれか欠ければ未完成）:

```text
API implemented
+ validation implemented
+ error behavior implemented
+ unit tests implemented
+ reference test implemented
+ documentation implemented
+ cross-platform CI passed
```
