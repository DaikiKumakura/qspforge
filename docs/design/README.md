# QSPForge Software Requirements and Architecture Specification v1.0

Status: **Approved**（2026-10-05、未決事項 Q-01〜Q-11 を推奨案で確定。§0.6・§0.7 参照）
Date: 2026-10-05
Base: QSPForge Requirements Specification v0.1（ユーザー提供）

---

## 0.1 文書の位置づけ

本書群は R package **`qspforge`** を第三者が実装するための要求仕様・設計仕様である。
v0.1 の要求をすべて引き継ぎ、v0.1 で未定義・曖昧・矛盾していた箇所を **決定事項（Decision, `D-xxx`）** として確定させたものである。

| File | 内容 |
|---|---|
| `README.md`（本書） | 規約、v0.1 からの変更点、決定事項一覧、未決事項 |
| `01-principles-and-api.md` | 目的・設計原則・公開 API 一覧・ユーザー可視語彙 |
| `02-model-semantics.md` | model object、identifier、各 component、unit system、expression language、validation、error |
| `03-simulation.md` | simulate API、初期化順序、dose/event 処理、solver、result、provenance、RNG、stochastic |
| `04-analysis.md` | fit（native / NLME）、sensitivity（local / adjoint / global）、population、NCA |
| `05-io-interop-gui.md` | native JSON format、hash、SBML、optional backend、open formats、plot、Studio |
| `06-architecture.md` | repository 構造、R/C++ 分担、native engine 内部設計、依存関係、license |
| `07-quality-and-release.md` | test policy、reference models、数値受入基準、CI、versioning、milestones、DoD |

タスク分解は `docs/tasks.md` に置く。

## 0.2 規範語

- **MUST / MUST NOT**: 必須。違反は bug。
- **SHOULD**: 強く推奨。従わない場合は理由を `docs/design/` に記録する。
- **MAY**: 任意。

本書で定義されていない挙動を実装者が推測して実装してはならない（MUST NOT）。
未定義・矛盾・多義的な入力を受け取った場合、推測・自動修正・都合のよい値の選択・黙殺をせず、**明確な error を返す**（MUST）。
仕様変更が必要な場合は、コード変更前に本書を改訂する（MUST）。

## 0.3 用語

| 用語 | 意味 |
|---|---|
| component | compartment / species / state / parameter / reaction / ODE / rule / event / observable の総称 |
| symbol | expression 中に現れる identifier |
| quantity | symbol が表す数値量（volume, concentration, amount, state value, parameter value） |
| amount unit | species の物質量の unit（質量・物質量・item のいずれかの次元） |
| model time unit | `qsp_model(time_unit=)` で宣言した時間 unit。全ての時刻・期間の数値はこの unit で解釈する |
| discontinuity | dose・event・負値補正により state が不連続に変化する時刻 |
| run | 1 つの parameter set・dose・variant での 1 回の simulation |
| subject | population 内の 1 個体。run の単位 |

## 0.4 v0.1 からの変更点（Change log）

v0.1 の本文と本書が異なる箇所は以下だけである。理由は各 Decision を参照。

| # | v0.1 | v0.2 | Decision |
|---|---|---|---|
| C-01 | `add_reaction(model, reaction, rate, ...)` | 第 2 引数に必須 `id` を追加（v0.1 §8「すべての component は id を持つ」との矛盾解消） | D-010 |
| C-02 | `add_rule(model, type, target = NULL, expression)` | `target` を全 type で必須化（algebraic rule の代数変数を明示） | D-030 |
| C-03 | `add_species(...)` | `boundary = FALSE` 引数を追加（SBML boundaryCondition と定常供給種のため） | D-012 |
| C-04 | `dose(..., on_change = "continue")` | `on_change` を削除（v0.1 に意味の定義がない）。重複 infusion は常に加算 | D-050 |
| C-05 | `simulate(...)` | `backend = "qspforge"` 引数を追加（v0.1 §43 との整合） | D-060 |
| C-06 | `sensitivity(model, parameters, outputs, times, method, scale)` | `dose`, `variant`, `bounds`, `seed`, `control` を追加（global 法の範囲・試行数、dose 下の感度に必要） | D-120 |
| C-07 | `fit(...)` | `random = NULL` を追加（NLME の random effect 指定が v0.1 に存在しない） | D-110 |
| C-08 | `population(model, n, parameters, ...)` | `parameters` に data.frame（行 = subject）を許可。`n` は分布指定時のみ必須 | D-130 |
| C-09 | `read_model(path)` / `write_model(model, path)` | `format = "qsp_json"` を明示既定値に。`write_model` に `overwrite = FALSE` 追加 | D-150 |
| C-10 | v0.1 §18 の例 `trigger = "Drug > 10"` | 無次元 literal と次元量の比較は unit error。例は parameter を用いる形に修正 | D-022 |
| C-11 | `simulate`, `fit` を新規 generic として定義 | `simulate` は `stats::simulate` の S3 method、`fit` は `generics::fit` の S3 method として実装（他 package との masking 回避） | D-001 |
| C-12 | 「semantic model hash」 | 「model content hash」と呼ぶ。canonical JSON（`metadata` を除く）の SHA-256 と厳密定義 | D-151 |
| C-13 | §37 / §38 で seed は「global seed + subject ID」 | Philox の key / counter 配置を bit レベルで定義 | D-090 |

上記以外の v0.1 要求は変更しない。

## 0.5 決定事項索引

各 Decision の本文は該当ファイルにある。ここでは索引のみ。

| ID | 要旨 | 所在 |
|---|---|---|
| D-001 | `simulate`/`fit` は既存 generic の method とする | 01 |
| D-002 | `validate` は qspforge 独自 generic（`shiny::validate` と衝突するため内部では常に `qspforge::validate` 修飾） | 01 |
| D-003 | `add_*` は値 semantics（copy を返す）。add 時は局所検査、参照解決は `validate()` | 02 |
| D-010 | reaction は必須 `id` を持つ。ODE / rule は target で識別 | 02 |
| D-011 | species の `unit` は `initial` の unit。amount/concentration unit の導出規則 | 02 |
| D-012 | `boundary` species | 02 |
| D-013 | assignment target としての species 記法（`X` = concentration, `amount(X)` = amount） | 02 |
| D-014 | dynamic compartment は compartment を ODE / rule の target にすることで表現 | 02 |
| D-020 | unit 文法と unit 表 | 02 |
| D-021 | 内部計算は宣言 unit で行い、unit 換算は compile 時の定数係数として挿入 | 02 |
| D-022 | numeric literal の次元規則（0 は次元多相、bare literal RHS は target unit、他は無次元） | 02 |
| D-023 | expression 文法・優先順位・型（numeric / boolean） | 02 |
| D-030 | rule の target 必須、algebraic rule の意味 | 02 |
| D-031 | variant と initial rule が同一 target を持つ場合は error | 02 |
| D-040 | event の静的衝突判定、priority 順、cascade の数え方 | 02/03 |
| D-041 | trigger 中の `==` / `!=` は禁止 | 02 |
| D-042 | t=0 で trigger が真なら t=0 で発火（t<0 は false とみなす） | 03 |
| D-050 | dose の単位・時刻・F・lag・infusion 重複の意味 | 02/03 |
| D-051 | dose 時刻・event 時刻の出力は事後値（右連続） | 03 |
| D-060 | `backend` 引数 | 03 |
| D-061 | `times` は昇順・重複不可・非負。積分は常に t=0 から | 03 |
| D-062 | `cores` は複数 run 時のみ計算に影響（単一 run では記録のみ） | 03 |
| D-063 | solver 内部設定（max steps 等）は固定値で provenance に記録 | 03 |
| D-070 | 負値補正の実装方式（one-step mode + reinit） | 03 |
| D-080 | result の行構造（population 時は `subject` 列） | 03 |
| D-090 | Philox4x32-10 の key/counter/uniform 変換 | 03 |
| D-100 | stochastic solver の対象 model 制約（item unit、整数、ODE 不可） | 03 |
| D-110 | fit の data 規則、error model 定義、初期値、SE 算出 | 04 |
| D-111 | NLME は `random` 指定で log-normal ETA。covariate は v1.1 | 04 |
| D-120 | sensitivity の API 拡張、adjoint は単一 output・単一時刻 | 04 |
| D-121 | 状態依存 trigger を持つ model の local/adjoint 感度は v1.0 では error | 04 |
| D-122 | global sensitivity の推定量（Saltelli/Jansen、Morris、MPGSA） | 04 |
| D-130 | population の分布指定、Gaussian copula 相関、data.frame 入力 | 04 |
| D-140 | NCA は single-dose のみ v1.0、PKNCA 呼び出し | 04 |
| D-150 | read/write の format 既定値と overwrite | 05 |
| D-151 | canonical JSON = RFC 8785 (JCS)、hash 対象 | 05 |
| D-152 | 保存ファイルは sorted-key・2-space indent・LF の決定的 pretty 形式 | 05 |
| D-160 | SBML 取込時の symbol 書き換え規則 | 05 |
| D-170 | plot は base graphics で実装（ggplot2 非依存） | 05 |
| D-180 | Studio は shiny + DT + visNetwork（全て Suggests） | 05 |
| D-190 | C++ binding は cpp11（MIT）。Rcpp は使わない | 06 |
| D-191 | SHA-256 は自前 C++ 実装（NIST test vector で検証） | 06 |
| D-192 | 並列は `std::thread`（OpenMP 不使用） | 06 |
| D-193 | Jacobian は tape の記号微分による解析 Jacobian、dense LU | 06 |
| D-194 | CVODE/IDA は同梱せず CVODES/IDAS のみ同梱 | README §0.7 |
| D-195 | SUNDIALS は Makevars で直接 compile、config header 手書き固定 | README §0.7 |

## 0.6 確定済み事項（旧・未決事項）

2026-10-05、ユーザー指示「推奨案で確定」により以下を確定した。

| ID | 論点 | 確定内容 |
|---|---|---|
| Q-01 | 配布チャネル | CRAN を目標にしない。GitHub + r-universe で配布する |
| Q-02 | libSBML の組み込み | `src/vendor/` に libSBML（core のみ）+ expat を同梱し静的リンク（M2 で実施）。LGPL-2.1 の再リンク要件は全 source 公開で満たす。M6 の license review 対象 |
| Q-03 | unit を持たない SBML model | `read_model(..., format = "sbml")` は unit 欠落要素があれば `qspforge_unit_error`。SBML Test Suite は「unit 完備な case」と「test harness が unit 表を補う case」に分けて合格率を報告する |
| Q-04 | component 削除・置換の公開 API | v1.0 では追加しない。Studio は内部関数で編集する |
| Q-05 | NLME covariate | v1.1 へ延期 |
| Q-06 | multiple-dose NCA | v1.1 へ延期 |
| Q-07 | virtual population の acceptance アルゴリズム | v1.0 は subset・結合・data.frame 入出力のみ。v1.1 へ延期 |
| Q-08 | performance benchmark 閾値 | `07` §7.8 の値を採用する |
| Q-09 | SUNDIALS 7.9.0 | 実在を確認: GitHub release `v7.9.0`（2026-09-03 公開）、`sundials-7.9.0.tar.gz` の SHA-256 = `13f898a27b48fe3449483f9e438a800ed545abf93bc2e2ceec2d1e00ae8db5ef` |
| Q-10 | 著作者表記 | `Authors@R`: Daiki Kumakura（aut, cre, cph）, email kmkr.daiki@gmail.com（family name は git config の user.name より）。**AI assistant は author / contributor / copyright holder に含めない** |
| Q-11 | unit 付き literal | v1.0 では導入しない（D-022） |

## 0.7 v1.0 承認時の追加決定

| ID | 決定 | 理由 |
|---|---|---|
| D-194 | SUNDIALS の CVODE と IDA は同梱しない。CVODES と IDAS（上位互換）だけを同梱し、感度なしの積分にも使う。本書中の「CVODE」「IDA」は、それぞれ CVODES・IDAS の感度なし利用を指す。`solver` の値（`cvode_bdf`, `cvode_adams`, `ida`）は変更しない | CVODE と CVODES、IDA と IDAS は同じ C 関数名（`CVodeCreate` 等）を定義しており、1 つの共有ライブラリに両方をリンクできない |
| D-195 | SUNDIALS は `src/vendor/sundials/` に必要なファイルだけを置き、CMake を使わず `Makevars` で compile する。`sundials_config.h` は手書きで固定する（倍精度、`sunindextype` = int64、MPI・GPU・LAPACK・Fortran なし、profiling・logging なし）。同梱 module は core, CVODES, IDAS, KINSOL, nvector serial, sunmatrix dense/band/sparse, sunlinsol dense/band, sunnonlinsol newton/fixedpoint（band/sparse は CVODES/IDAS/KINSOL の線形 solver interface が参照するため同梱。qspforge 自身は dense のみ使用）。`sundials_profiler.c` は profiling 無効のため compile しない。vendored C file は `-include sundials-config/qspforge_sundials_shim.h` 付きで compile し、`abort` を R error、`printf`/`puts` を R console、`stdout`/`stderr` を破棄 stream に差し替える（R package の compiled code 規約。vendored file 自体は無改変） | 06 §6.5 の具体化 |
| D-196 | M2 で libSBML 5.21.2 と expat 2.9.0 を同梱する。package extension・libxml2/Xerces・圧縮・`SBMLExternalValidator`（外部 program を起動するため）は除外。設定 header は手書き（`src/libsbml-config/`）、vendored file は無改変。expat の hash salt は `XML_POOR_ENTROPY`（user が選んだ file のみ読み、network 入力を扱わないため） | 05 §5.3、Q-02 の具体化 |
