# 06. Architecture

## 6.1 Package 構成

1 つの R package `qspforge`（複数 package に分割しない）。

```text
qspforge/
├── DESCRIPTION, NAMESPACE, LICENSE.md, NEWS.md, README.md, inst/COPYRIGHTS
├── R/
│   ├── model.R          qsp_model, print/summary/as.data.frame.qsp_model
│   ├── component.R      add_compartment, add_species, add_state, add_parameter, add_observable
│   ├── reaction.R       add_reaction, reaction 文字列 parser
│   ├── equation.R       add_ode
│   ├── rule.R           add_rule
│   ├── event.R          add_event
│   ├── dose.R           dose, schedule 展開
│   ├── variant.R        variant
│   ├── validate.R       validate generic / method, issue 収集
│   ├── simulate.R       simulate.qsp_model, simulate.qsp_population
│   ├── fit.R            fit.qsp_model, error model, nlmixr2 adapter 呼出し
│   ├── sensitivity.R    sensitivity
│   ├── population.R     population, [.qsp_population
│   ├── nca.R            nca
│   ├── io.R             read_model, write_model, JSON 検査, migration
│   ├── result.R         qsp_result 等の constructor と S3 method（provenance は 2026-11-30 に廃止）
│   ├── plot.R           plot methods
│   ├── conditions.R     error class constructor（内部）
│   ├── backend-*.R      rxode2 / mrgsolve / nlmixr2 / PKNCA adapter（内部）
│   ├── studio.R         qspforge_studio（2026-11-30: 範囲外・後回し）
│   └── qspforge-package.R
├── src/
│   ├── model/        正規化済み model 表現、compile（unit 係数挿入、dynamic volume 展開）
│   ├── expression/   lexer, parser, 型検査, 記号微分, 最適化, 評価器
│   ├── units/        unit parser, 次元代数
│   ├── solver/       CVODE/CVODES/IDA/IDAS/KINSOL driver
│   ├── events/       dose schedule, root 関数, cascade
│   ├── stochastic/   SSA, tau-leaping
│   ├── util/         sha256, jcs 数値整形, philox, qnorm
│   ├── vendor/       sundials/（7.9.0）。libsbml/, expat/ は同梱しない（2026-11-30 改訂）
│   └── init.cpp      cpp11 登録
├── inst/schema/, inst/examples/（reference model の .qsp.json）, inst/studio/
├── tests/testthat/, tests/reference/（reference 解 CSV と生成 script）
├── vignettes/
└── tools/            reference 解生成・vendor 更新 script（.Rbuildignore）
```

内部 directory 名（model, expression, solver …）をユーザー向け機能名として公開しない。

## 6.2 R / C++ の責務

| 層 | 責務 |
|---|---|
| R | 引数検査、qsp_model 構築、validate の orchestration と issue 整形、dose 展開、result 組立、plot、I/O、optional backend adapter、compile 済み model のキャッシュ（`R/engine.R`） |
| C++ | expression parse・型/unit 検査、model compile、数値積分、event、stochastic、感度、RNG、SHA-256（キャッシュの鍵）、JCS 数値整形、複数 run の thread 並列 |

- ODE solver の内部 loop から R callback を呼ばない（MUST NOT）。
- R → C++ の呼出しは 1 解析につき「compile 1 回 + solve 1 回」（fit 等の反復では compile 済み handle を external pointer で保持し solve を繰り返す）。
- （2026-11-30 改訂・実装済み）compile 済み handle は R 側でキャッシュする。鍵は (model, outputs, infusion を受ける species) の直列化の SHA-256、上限 32 件で古いものから捨てる。parameter 値・初期値・dose・times は run ごとに渡し、再 compile しない。複数 run（`qsp_simulate_many()`）は 1 回の native 呼出しで thread 並列に実行し、結果は thread 数によらず一致する。
- 同じ式を time step ごとに parse しない（MUST NOT）。

```text
R: qsp_model + dose + variant
 → validate (R orchestrates, C++ parses/unit-checks)
 → compile (C++): normalized model → instruction list
 → solve (C++ + SUNDIALS): complete simulation
 → R: qsp_result (values, diagnostics, provenance)
```

## 6.3 Binding（D-190）

cpp11（MIT、header-only）を LinkingTo で使用。Rcpp は使わない（license を Apache-2.0 本体と整合させるため）。C++ 例外は binding 境界で catch し、R 側で該当 `qspforge_*` condition に変換する（例外 class → condition class の対応表を `src/errors.h` に一元化）。

## 6.4 Expression engine

1. **lexer/parser**: 手書き再帰下降 parser（§2.11 文法）。位置情報（列番号）付き AST。
2. **解決**: symbol を component 種別に解決し、species concentration は `amount / volume` に展開。
3. **型・unit 検査**: 各 node の型（numeric/boolean）と次元・scale 係数を計算。scale 差は換算係数 node を挿入し、記録（diagnostics `unit_conversions`）。
4. **正規化**: reaction・ODE（concentration basis、dynamic volume）を amount ODE 系 `dA/dt = f(A, p, t)` と代数系に展開。
5. **最適化**（v0.1 §49）: constant folding、定数 parameter caching（run ごとに一度評価）、依存解析、共通部分式の共有（hash-consing による CSE）、Jacobian の sparse 依存検出。最適化は結果を変えてはならず、test で「最適化あり/なし」の出力が bit 一致することを確認する（浮動小数点の結合順序を変える代数的書き換え — 例 `(a+b)+c → a+(b+c)` — は行わない）。
6. **instruction list**: SSA 形式の register 命令列。評価器は単純な switch loop。
7. **記号微分（D-193）**: 命令列から ∂f/∂x（Jacobian）・∂f/∂p（感度）・∂V/∂t を生成し、同じ最適化を通す。区分関数の微分規約: `abs'(a) = a >= 0 ? da : -da`（0 では +1）、`min(a,b)' = a < b ? da : db`、`max(a,b)' = a > b ? da : db`（同値では b 側）、`piecewise` は選ばれた分岐の微分、`floor`/`ceiling`/比較/論理は 0。微分式の構築時は厳密な 0・1 の項を省く（微分の定義の一部であり最適化フラグに依存しない）。
8. **exactness**: 最適化で適用する書き換えは全 IEEE double で厳密なもの（全定数の畳み込み、`x*1`, `1*x`, `x/1`, `x-0`, `-(-x)`, 定数条件の select）に限る。`x+0`（`-0+0=+0`）や `x*0`（`Inf*0=NaN`）は書き換えない。

## 6.5 Solver driver

- SUNDIALS 7.9.0 を `src/vendor/sundials/` に固定。必要 module のみ（CVODES、IDAS、KINSOL — CVODE/IDA は同梱しない（D-194）、nvector serial、sunmatrix dense、sunlinsol dense、sunnonlinsol newton/fixedpoint）を `Makevars` で直接 compile（CMake 不要）。`sundials_config.h` は手書きで固定（`SUNDIALS_DOUBLE_PRECISION`、`SUNDIALS_INT64_T`）。
- version 自動更新しない。更新は `tools/update-sundials.R` で行い、全 reference test を再実行し、本書を改訂する。
- `SUNContext` は solve ごとに生成・破棄（thread 間で共有しない）。
- SUNDIALS の error handler を差し替え、stderr 出力をせず error message を回収して `qspforge_solver_error` に格納。

## 6.6 依存関係

| 種別 | package | license | 用途 |
|---|---|---|---|
| Depends | R (>= 4.4.0) | | |
| Imports | stats, graphics, grDevices, utils, tools | base | |
| Imports | jsonlite | MIT | JSON parse（canonical 出力は自前） |
| Imports | generics | MIT | `fit` generic |
| LinkingTo | cpp11 | MIT | binding |
| Suggests | testthat (>= 3.0), withr | MIT | test |
| Suggests | nlmixr2, nlmixr2est, rxode2 | GPL-3 系 | NLME / backend |
| Suggests | mrgsolve | GPL-2+ | backend |
| Suggests | PKNCA | AGPL-3 | NCA |
| Suggests | shiny, DT, visNetwork, shinytest2 | GPL-3 / GPL-3 / MIT / MIT | Studio（2026-11-30: 後回し。現在の DESCRIPTION には無い） |
| Suggests | jsonvalidate | MIT | schema test |
| Suggests | deSolve | GPL-2+ | reference 解生成（tools/ と test の照合のみ） |
| Suggests | knitr, rmarkdown | GPL-3 | vignette |
| 同梱 | SUNDIALS 7.9.0 | BSD-3-Clause | solver |
| 同梱（Q-02） | ~~libSBML, expat~~（2026-11-30 改訂: 同梱しない） | LGPL-2.1, MIT | SBML |

上記以外の依存追加は本書改訂を要する。SHA-256（D-191）・Philox・JCS は自前実装（依存なし）。

## 6.7 License

- qspforge original source: Apache License 2.0（第一候補、公開前に第三者 license review）。
- `inst/COPYRIGHTS`（R の慣例、DESCRIPTION `Copyright:` から参照）に同梱物（SUNDIALS BSD-3 NOTICE、libSBML LGPL-2.1、expat MIT）と optional package の license を列挙。Apache-2.0 全文は repository の `LICENSE.md`。
- GPL / AGPL component の source を copy しない（MUST NOT）。
- 「ライセンスフリー」とは書かない。「proprietary commercial license を必要としない open-source software」と表現する。
- DESCRIPTION の `Authors@R` には人間の著作者のみを記載し、AI assistant を author / contributor / copyright holder に含めない（Q-10）。

## 6.8 Clean-room

MathWorks / SimBiology の source code、private API、binary reverse engineering 結果、proprietary asset、UI asset を使用しない（MUST NOT）。SimBiology は feature baseline・数値比較・workflow 参照のみに用いる。SimBiology の数値比較結果を test 資産として同梱する場合は、公開ドキュメントの例題から各自が生成した数値のみとし、生成手順を記録する。

## 6.9 Safety

禁止（MUST NOT）: `eval(parse())`、任意 `source()`、自動 package install、simulation 中の network access、model file に埋め込まれた code の実行、unit 換算失敗の黙殺、parameter の暗黙生成、欠損値の暗黙代入。外部 model file を読み込んでも任意 R code が実行されないことを test で確認する（R code を文字列として埋め込んだ JSON / SBML を読み、副作用が無いこと）。

## 6.10 Coding standard

- R: tidyverse style、`<-`、`|>`、`TRUE`/`FALSE`、`seq_len()`/`seq_along()`、`air format`。export 関数は roxygen2 で文書化。
- C++: C++17、`clang-format`（Google style ベース、`.clang-format` 同梱）、例外は `qspforge::Error` 階層のみ、生 `new`/`delete` 禁止（RAII）、SUNDIALS object は RAII wrapper で管理。
- warning 0（`-Wall -Wextra -pedantic`）で compile すること。
- 公開 API の引数名変更は semver の major 変更扱い。
