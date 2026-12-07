# QSPForge Task Breakdown

Base: `docs/design/` v1.0（2026-10-05 承認）
規則:

- milestone は順番に進める。前 milestone の全タスク完了（全 test 合格）前に次 milestone のタスクに着手しない（設計 07 §7.10）。
- 各実装タスクの完了条件には共通して **Definition of Done**（設計 07 §7.13: API・validation・error 挙動・unit test・reference test・文書・全 OS CI）を含む。表の「完了条件」はそれに加える個別条件。
- 仕様にない挙動が必要になったら、実装を止めて設計書を改訂するタスクを起票する。
- ID 形式: `T<milestone>-<area>-<番号>`。依存欄の ID が全て完了するまで着手しない。
- 状態: `[ ]` 未着手 / `[~]` 作業中 / `[x]` 完了

---

## M-pre. 仕様確定（実装前）

| 状態 | ID | タスク | 仕様 | 依存 | 完了条件 |
|---|---|---|---|---|---|
| [x] | TP-01 | 配布チャネル決定（CRAN 目標か） | README Q-01 | – | 決定を README §0.6 に記録、設計書の該当箇所を改訂 |
| [x] | TP-02 | libSBML 組込み方式の決定 | Q-02 | TP-01 | 06 §6.5/§6.6 を確定 |
| [x] | TP-03 | 単位欠落 SBML の扱い決定 | Q-03 | – | 05 §5.3.2 を確定 |
| [x] | TP-04 | component 削除・置換 API の要否決定 | Q-04 | – | 01 §1.3 / 05 §5.7 を確定 |
| [x] | TP-05 | v1.1 延期項目の承認（covariate, multiple-dose NCA, vpop 選択） | Q-05〜07 | – | parity 判定方針を 07 §7.11 に記録 |
| [x] | TP-06 | benchmark 閾値の承認 | Q-08 | – | 07 §7.8 から「暫定」を外す |
| [x] | TP-07 | 著作者・maintainer 表記の決定（AI を含めない） | Q-10 | – | DESCRIPTION 用 `Authors@R` 文字列が確定 |
| [x] | TP-08 | unit-annotated literal 不採用の承認 | Q-11 | – | D-022 確定 |
| [x] | TP-09 | 設計書 v0.2 → v1.0（凍結） | README | TP-01〜08 | Status を Approved に変更、変更履歴を記載 |

---

## M0. Package foundation

| 状態 | ID | タスク | 仕様 | 依存 | 完了条件 |
|---|---|---|---|---|---|
| [x] | T0-PKG-01 | git repository 初期化、`.gitignore`、`.Rbuildignore` | 06 §6.1 | TP-09 | commit に AI attribution trailer を含めない運用を `CONTRIBUTING.md` に明記 |
| [x] | T0-PKG-02 | package skeleton（DESCRIPTION, NAMESPACE, `R/qspforge-package.R`、R >= 4.4.0、Imports/LinkingTo/Suggests） | 06 §6.6 | T0-PKG-01, TP-07 | `R CMD build` 成功、`Authors@R` に人間のみ |
| [x] | T0-PKG-03 | LICENSE（Apache-2.0、`LICENSE.md`）、`inst/COPYRIGHTS`（同梱物 notice） | 06 §6.7 | T0-PKG-02 | SUNDIALS BSD-3 NOTICE を保持 |
| [x] | T0-PKG-04 | coding standard: `air.toml`、`.clang-format`、`CONTRIBUTING.md`、`-Wall -Wextra -pedantic` | 06 §6.10 | T0-PKG-02 | format check が CI で動く |
| [x] | T0-PKG-05 | versioning: version 0.0.0.9000、`NEWS.md`、schema version 定数 `"1.0"` | 07 §7.9 | T0-PKG-02 | `packageVersion` と内部 schema 定数が分離 |
| [x] | T0-ERR-01 | error class constructor（`R/conditions.R`）: 8 class + `qspforge_warning`、field `component/component_id/suggestion/issues` | 02 §2.17 | T0-PKG-02 | 全 class の継承順序を test |
| [x] | T0-CPP-01 | cpp11 binding 骨格（`src/init.cpp`）、C++ 例外 → R condition 変換表（`src/errors.h`） | 06 §6.3 | T0-ERR-01 | C++ から投げた各例外が対応 class で捕捉できる test |
| [x] | T0-SUN-01 | SUNDIALS 7.9.0 取得、SHA-256 記録、必要 module のみ `src/vendor/` へ配置 | 06 §6.5, Q-09 | T0-PKG-03 | `VERSION` に version と tarball hash |
| [x] | T0-SUN-02 | `Makevars`/`Makevars.win` で SUNDIALS を直接 compile、手書き `sundials_config.h` | 06 §6.5 | T0-SUN-01, T0-CPP-01 | 内部関数 `.sundials_version()` が `"7.9.0"` を返す |
| [x] | T0-SUN-03 | `tools/update-sundials.R`（更新手順 script） | 06 §6.5 | T0-SUN-02 | 手順が README に記載 |
| [x] | T0-CI-01 | GitHub Actions: R CMD check（Win/Linux/macOS arm64 × R release/4.4。2026-12-06 全 6 job 緑） | 07 §7.7 | T0-SUN-02 | 全 job 緑、NOTE 0 |
| [~] | T0-CI-02 | coverage job（covr）、sanitizer job（nightly） | 07 §7.7 | T0-CI-01 | job 動作 |
| [~] | T0-DOC-01 | roxygen2 / pkgdown 設定、README 骨子 | 07 §7.12 | T0-PKG-02 | pkgdown build 成功 |

**M0 完了条件**: 空 package が 4 OS で check 通過、SUNDIALS link 済み、error class test 合格。

M0 状況（2026-10-05）: Windows x86-64 / R 4.5.1 で `R CMD check --no-manual` Status OK（0 ERROR / 0 WARNING / 0 NOTE、testthat 79 PASS）。CI workflow（R-CMD-check 4 OS × 2 R、strict-build、coverage、sanitizers）は作成済みだが、GitHub remote 未作成のため未実行。format check（air / clang-format）は local に tool が無く未検証。pkgdown build 未実行。

---

## M1. Deterministic modeling core

### M1-A. 基盤ユーティリティ（C++）

| 状態 | ID | タスク | 仕様 | 依存 | 完了条件 |
|---|---|---|---|---|---|
| [x] | T1-UTL-01 | SHA-256 実装 | D-191 | M0 | NIST test vector 全一致 |
| [x] | T1-UTL-02 | 数値の最短往復表現 + ECMAScript 整形（JCS 用） | 05 §5.2 | M0 | RFC 8785 test vector 一致 |
| [x] | T1-UTL-03 | Philox4x32-10 + uniform 変換 + qnorm（AS241） | 03 §3.13 | M0 | 公開 test vector 一致、qnorm が R と 1e-15 以内 |

### M1-B. Units

| 状態 | ID | タスク | 仕様 | 依存 | 完了条件 |
|---|---|---|---|---|---|
| [x] | T1-UNT-01 | unit lexer/parser（文法、`mm3`=`mm^3`、括弧、左結合） | 02 §2.10 | M0 | 全 unit 表と複合例（mg/L, L/nmol/h, mg/kg/day）を parse、不正文字列は `qspforge_unit_error` |
| [x] | T1-UNT-02 | 次元代数（基本次元: mass, substance, item, length, time）と scale 係数 | 02 §2.10 | T1-UNT-01 | 換算係数 test（mg→ug 等）、mass↔mol・item↔mol 換算不可 |
| [x] | T1-UNT-03 | 次元カテゴリ判定（amount / volume / time / concentration） | 02 §2.3–2.4 | T1-UNT-02 | test |

### M1-C. Expression language

| 状態 | ID | タスク | 仕様 | 依存 | 完了条件 |
|---|---|---|---|---|---|
| [x] | T1-EXP-01 | lexer + 再帰下降 parser（優先順位、右結合 `^`、非結合比較、列番号付き error） | 02 §2.11 | M0 | 文法網羅 test、`eval(parse())` 不使用を grep test |
| [x] | T1-EXP-02 | function 表（arity 検査、piecewise otherwise 必須、`amount()` 引数検査） | 02 §2.11 | T1-EXP-01 | 各誤用が `qspforge_expression_error` |
| [x] | T1-EXP-03 | 型検査（numeric/boolean） | D-023 | T1-EXP-01 | 混在が error |
| [x] | T1-EXP-04 | symbol 解決（component 種別、予約語、observable 参照制限） | 02 §2.11 | T1-EXP-01 | unknown symbol を全列挙 |
| [x] | T1-EXP-05 | unit 検査 + 換算係数挿入 + literal 規則（0 多相、bare literal、他無次元） | 02 §2.10, D-022 | T1-EXP-04, T1-UNT-02 | `mg + h` error、`Drug > 10` error（suggestion 付き）、`x > 0` OK |
| [x] | T1-EXP-06 | instruction list 化と評価器 | 06 §6.4 | T1-EXP-05 | AST 直接評価と一致 |
| [x] | T1-EXP-07 | 最適化（constant folding, 定数 caching, CSE, 依存解析, sparse 検出） | 06 §6.4 | T1-EXP-06 | 最適化有無で bit 一致 |
| [x] | T1-EXP-08 | 記号微分（∂/∂x, ∂/∂p, ∂/∂t、区分関数の規則） | D-193 | T1-EXP-06 | 有限差分と相対 1e-6 一致 |

### M1-D. Model 構築 API（R）

| 状態 | ID | タスク | 仕様 | 依存 | 完了条件 |
|---|---|---|---|---|---|
| [x] | T1-MOD-01 | `qsp_model()`、field 構造、print/summary/as.data.frame | 02 §2.1 | T1-UNT-03 | time_unit 次元検査 |
| [x] | T1-MOD-02 | identifier 検査・予約語・一意性（add 時局所検査） | 02 §2.2, D-003 | T1-MOD-01 | 不正 id・重複が即 error |
| [x] | T1-MOD-03 | `add_compartment()` | 02 §2.3 | T1-MOD-02 | volume > 0、体積次元 |
| [x] | T1-MOD-04 | `add_species()`（initial_type、unit 導出、boundary、nonnegative） | 02 §2.4, D-011, D-012 | T1-MOD-03 | amount/concentration unit 導出 test |
| [x] | T1-MOD-05 | `add_state()`、`add_parameter()` | 02 §2.5–2.6 | T1-MOD-02 | unit 未指定 error |
| [x] | T1-MOD-06 | `add_reaction()`（構文 parser、係数、空辺、`->`/`<->` と rate 引数の排他、rate_basis） | 02 §2.7 | T1-MOD-04, T1-EXP-01 | 全誤用 error |
| [x] | T1-MOD-07 | `add_ode()`（basis 規則） | 02 §2.8 | T1-MOD-04 | species で basis 欠落 error |
| [x] | T1-MOD-08 | `add_rule()`（3 type、target 必須） | 02 §2.9, D-030 | T1-MOD-05 | test |
| [x] | T1-MOD-09 | `add_event()`（`==`/`!=` 禁止、assignments 形式、SBML 属性の内部保持） | 02 §2.12, D-041 | T1-MOD-05 | test |
| [x] | T1-MOD-10 | `add_observable()` | 02 §2.15 | T1-MOD-05 | test |
| [x] | T1-MOD-11 | `plot.qsp_model()`（network 図、base graphics、決定的 layout） | 05 §5.6 | T1-MOD-06 | layout 座標が決定的であることを test（画像比較は OS 差があるため行わない） |

### M1-E. Scenario objects

| 状態 | ID | タスク | 仕様 | 依存 | 完了条件 |
|---|---|---|---|---|---|
| [x] | T1-SCN-01 | `dose()`（bolus/infusion 排他、n・interval、F、lag、範囲検査）、print/as.data.frame（展開 schedule） | 02 §2.13, D-050 | T1-UNT-03 | `n=7, interval=24` → 0..144 |
| [x] | T1-SCN-02 | `variant()`、print/as.data.frame | 02 §2.14 | T1-MOD-01 | test |
| [x] | T1-SCN-03 | dose/variant の model 照合（target 種別、unit 次元、未知 id、assignment target 禁止、D-031） | 02 §2.13–2.14 | T1-SCN-01, T1-SCN-02 | test |

### M1-F. Validation

| 状態 | ID | タスク | 仕様 | 依存 | 完了条件 |
|---|---|---|---|---|---|
| [x] | T1-VAL-01 | `validate()` generic と issue 収集・一括 error（`$issues`） | 02 §2.16, D-002 | T1-MOD-10 | 複数 issue を一度に報告 |
| [x] | T1-VAL-02 | 構造検査（missing compartment, invalid stoichiometry, reaction 参加者種別, concentration basis の compartment 一致, amount 次元一致） | 02 §2.7 | T1-VAL-01 | 各 issue の test |
| [x] | T1-VAL-03 | 方程式重複・assignment 循環・initial rule 循環・observable 循環 | 02 §2.8–2.9 | T1-VAL-01 | test |
| [x] | T1-VAL-04 | 全式の unit 検査（rate、rhs、rule、event、observable、dynamic volume） | 02 §2.10 | T1-VAL-01, T1-EXP-05 | test |
| [x] | T1-VAL-05 | event 静的衝突（同 priority で target 共有） | D-040 | T1-VAL-01 | test |
| [x] | T1-VAL-06 | algebraic 系の整合（変数数＝式数、構造的特異） | 02 §2.9 | T1-VAL-01 | test |
| [x] | T1-VAL-07 | notes（assignment target の宣言値不使用等） | 03 §3.10 | T1-VAL-01 | test |

### M1-G. Compile と solver

| 状態 | ID | タスク | 仕様 | 依存 | 完了条件 |
|---|---|---|---|---|---|
| [x] | T1-CMP-01 | 正規化: species amount ODE 系（reaction × V、concentration basis 変換、dynamic volume の dV/dt、boundary） | 06 §6.4, 02 §2.7–2.8 | M1-C, M1-F | 手計算 RHS と一致 |
| [x] | T1-CMP-02 | 初期化処理（§3.3 の 1–5、species 初期 amount 計算） | 03 §3.3 | T1-CMP-01 | R16 一部 |
| [x] | T1-SOL-01 | CVODE driver（BDF/Adams、one-step mode、`tstop`、解析 Jacobian、RAII、error handler 差替え） | 03 §3.2, 06 §6.5 | T1-CMP-01, T1-EXP-08 | R01 合格 |
| [x] | T1-SOL-02 | 負値補正と記録 | 03 §3.7, D-070 | T1-SOL-01 | 補正件数記録・閾値超過 error の test |
| [x] | T1-SOL-03 | IDA driver（IDACalcIC、DAE 整合化） | 03 §3.2 | T1-SOL-01 | R13 合格 |
| [x] | T1-SOL-04 | dose 処理（bolus、infusion 開始/終了、F、lag、重複加算、skipped 記録） | 03 §3.4, §3.6 | T1-SOL-01, T1-SCN-03 | R01, R02 反復投与合格 |
| [x] | T1-EVT-01 | trigger の root 関数化、時刻 trigger の既知不連続時刻化、t=0 規則 | 03 §3.5.1, D-042 | T1-SOL-01 | test |
| [x] | T1-EVT-02 | cascade（priority、同時適用、delay 予約、trigger 時点値、persistent、上限 1000） | 03 §3.5.2 | T1-EVT-01 | R12 合格、1001 回で `qspforge_event_error` |
| [x] | T1-SOL-05 | 不連続時刻の処理順（dose → rules → event → reinit）と右連続出力 | 03 §3.4, D-051 | T1-SOL-04, T1-EVT-02 | R16 合格 |
| [x] | T1-SOL-06 | solver 選択規則と固定設定の記録 | 03 §3.2, D-063 | T1-SOL-03 | `auto` 判定 test |

### M1-H. simulate, result, provenance

> **2026-11-30 改訂:** T1-RES-03（provenance）と T1-IO-03 の model content hash は実装後に**廃止**し、コードから削除した。JCS による決定的な保存形式は残る。design/README §0.0 参照。

| 状態 | ID | タスク | 仕様 | 依存 | 完了条件 |
|---|---|---|---|---|---|
| [x] | T1-SIM-01 | `simulate.qsp_model()` 引数検査（times/end/step 排他、昇順、outputs、nsim、seed、cores、backend） | 03 §3.1, D-001, D-061, D-062 | M1-G | `end/step` が `seq()` と完全一致 |
| [x] | T1-SIM-02 | 既定出力と `amount(X)` / parameter / compartment 出力 | 03 §3.8 | T1-SIM-01 | test |
| [x] | T1-RES-01 | `qsp_result` constructor、print/summary/as.data.frame（wide、unit 属性） | 03 §3.9 | T1-SIM-01 | test |
| [x] | T1-RES-02 | diagnostics 全 field | 03 §3.10 | T1-RES-01 | 全 field 存在 test |
| [x] | T1-RES-03 | provenance 共通 schema と再現性比較 helper（timestamp/call 除外） | 03 §3.11 | T1-RES-01, T1-IO-03 | 同一入力で provenance 一致 |
| [x] | T1-RES-04 | `plot.qsp_result()`（panel、軸ラベル・unit、Okabe–Ito、未知引数 error） | 05 §5.6 | T1-RES-01 | snapshot test |

### M1-I. Native I/O

| 状態 | ID | タスク | 仕様 | 依存 | 完了条件 |
|---|---|---|---|---|---|
| [x] | T1-IO-01 | JSON Schema 1.0 作成（`inst/schema/`） | 05 §5.1.2 | T1-MOD-10 | jsonvalidate で examples 合格 |
| [x] | T1-IO-02 | `write_model()`（validate、決定的 pretty 出力、原子的書込み、overwrite） | 05 §5.1.1, D-150, D-152 | T1-IO-01, T1-UTL-02 | byte 一致 round trip |
| [x] | T1-IO-03 | JCS 化と model content hash | D-151 | T1-UTL-01, T1-UTL-02 | golden hash 一致、metadata 変更で hash 不変 |
| [x] | T1-IO-04 | `read_model()`（UTF-8 検査、未知/欠落/重複 key、型、JSON Pointer 付き error、拡張子規則） | 05 §5.1.1–5.1.2 | T1-IO-01 | 不正 file 群の test |
| [x] | T1-IO-05 | schema migration 枠組み（新しい schema は error） | 05 §5.1.3 | T1-IO-04 | test |
| [x] | T1-IO-06 | safety test（code 埋込み file を読んでも副作用なし） | 06 §6.9 | T1-IO-04 | test |

### M1-J. Reference と受入

| 状態 | ID | タスク | 仕様 | 依存 | 完了条件 |
|---|---|---|---|---|---|
| [x] | T1-REF-01 | `tools/make-reference.R`（analytic 解 + deSolve/qspforge 二重生成、hash 記録） | 07 §7.2 | T1-SIM-01 | 生成物と hash がコミット済み |
| [x] | T1-REF-02 | R01–R05 reference model と test | 07 §7.2–7.3 | T1-REF-01 | e ≤ 1e-6 |
| [x] | T1-REF-03 | R06–R09 reference model と test | 07 §7.2–7.3 | T1-REF-01 | e ≤ 1e-6 |
| [x] | T1-REF-04 | R10–R13 reference model と test | 07 §7.2–7.3 | T1-REF-01 | e ≤ 1e-6、event 時刻誤差基準 |
| [x] | T1-REF-05 | R15 UX 受入、R16 初期化順序 | 01 §1.5, 03 §3.3 | T1-REF-01 | 合格 |
| [x] | T1-DOC-01 | vignettes: getting-started, model-building, units, dosing-and-events, reproducibility | 07 §7.12 | T1-REF-05 | 全 vignette build |

**M1 完了条件**: R01–R13, R15, R16 合格、4 OS CI 緑、全 M1 機能が DoD 充足。

M1 状況（2026-10-08）: 63/63 タスク完了（ローカル）。Windows x86-64 / R 4.5.3 で vignette 再構築を含む `R CMD check --no-manual` Status OK、testthat 1119 PASS。reference model R01–R13, R15, R16 は全出力で誤差指標 ≤ 1e-6。**未達: 4 OS CI 緑**（GitHub remote 未作成のため CI 未実行）。この 1 条件を満たすまで M1 は「ローカル完了」扱いとし、M2 には進まない。

---

## M2. Standards and stochastic simulation

> **2026-11-30 改訂:** T2-SBM-* と T2-DOC-01 の SBML 部分は同梱をやめたため**中止**（branch `wip-sbml-libsbml` に退避）。M2 の完了条件から SBML Test Suite を外す。確率的シミュレーションは実装済み。design/README §0.0 参照。
>
> **2026-12-06 改訂（本人決定）:** SBML を**読み込み限定**で再開。libSBML は同梱せず、Suggests の xml2 で SBML core（L2/L3）の部分集合を読む（`read_model(format = "sbml")`、`R/sbml.R`）。既定は `unit_check = "report"`（SBML 実装と同じく換算せず、単位の矛盾は validate の notes に出す）。BIOMD0000000765（TMDD）を libRoadRunner 2.11.0 と比較して相対差 < 1e-6（test-sbml.R）。ほかに 788・521・238 も相対差 ≤ 5e-5 で一致（490 は fast reaction のため libRoadRunner 側が非対応）。T2-SBM-01 は不要、T2-SBM-02 は xml2 方式で実装、書き出し（T2-SBM-04）と Test Suite（T2-SBM-05）は未着手。
>
> **2026-12-07 改訂（本人決定、完成の定義）:** 範囲は「単位検査つき QSP シミュレーションツール」。母集団推定は範囲外（README に明記）。完成条件：(1) 全 OS の CI が緑。(2) TMDD 1000 人の集団シミュレーションが 1 スレッドで mrgsolve の 1.5 倍以内、並列で mrgsolve より速い。(3) SBML Test Suite で対応ケースの失敗 0、非対応は理由付き。書き出しは往復の相対差 1e-10 以内。
> 状況（同日）：(3) は T2-SBM-04（`write_model(format = "sbml")`、往復差は系列最大値の 1e-10 未満）と T2-SBM-05（`validation/sbml-test-suite`：合格 848、理由付き停止 924、対象外 50、失敗 1＝00978、同一時刻に同じイベントが複数回発火する場合）。(2) は未達：並列では 0.24 s 対 mrgsolve 0.36 s で達成。1 スレッドは同条件 15 回交互計測で中央値 2.46 倍（IQR 2.35–2.53）。時間の大半は CVODE 内部（ステップ数 602、式評価は小さい）で、ソルバー差し替えなしに 1.5 倍以内は困難。基準の見直しを本人に相談中。

> 2026-10-08: ユーザー指示により、M1 の「4 OS CI 緑」が未確認（GitHub remote 未作成）のまま M2 に着手した（設計 07 §7.10 の順序規則からの明示的な例外）。CI 実行後に M1 側で失敗が出た場合は M2 より優先して修正する。

| 状態 | ID | タスク | 仕様 | 依存 | 完了条件 |
|---|---|---|---|---|---|
| [x] | T2-STO-01 | stochastic 対象 model 制約の validation | 03 §3.12.1, D-100 | M1 | 違反ごとの test |
| [x] | T2-STO-02 | propensity 評価（basis 換算、負値 error） | 03 §3.12.2 | T2-STO-01 | test |
| [x] | T2-STO-03 | SSA direct method（Philox purpose=2、event・assignment rule・bolus 対応） | 03 §3.12.3 | T2-STO-02 | R14 合格 |
| [x] | T2-STO-04 | explicit tau-leaping（Cao 2006） | 03 §3.12.4 | T2-STO-03 | 平均・分散 test |
| [x] | T2-STO-05 | implicit tau-leaping（Rathinam 2003、KINSOL） | 03 §3.12.5 | T2-STO-04 | 平均・分散 test |
| [x] | T2-STO-06 | seed 再現性・stream 独立性 test | 03 §3.13, 07 §7.4 | T2-STO-03 | bit 再現 |
| [ ] | T2-SBM-01 | libSBML（+expat）組込み・build（全 OS） | 05 §5.3.1, TP-02 | M1 | 4 OS build、license notice 追加 |
| [ ] | T2-SBM-02 | SBML 取込写像（species, hasOnlySubstanceUnits 書換え, local parameter 改名, rules, events, unitDefinition, function definition 展開, 非対応要素 error） | 05 §5.3.2, D-160 | T2-SBM-01 | 要素別 test、import_report |
| [ ] | T2-SBM-03 | L2/L3V1 → L3V2 変換 | 05 §5.3.1 | T2-SBM-02 | test |
| [ ] | T2-SBM-04 | SBML 書出し（rate × V、`<->`、unitDefinition） | 05 §5.3.3 | T2-SBM-02 | round trip 相対 1e-10 |
| [ ] | T2-SBM-05 | SBML Test Suite 同梱（version 固定・hash）と CI job、conformance CSV | 05 §5.3.4 | T2-SBM-04, T2-STO-05 | 失敗 0（非対応は理由タグ付き） |
| [ ] | T2-DOC-01 | vignette: sbml、stochastic の説明 | 07 §7.12 | T2-SBM-05 | build |

**M2 完了条件**: R14 合格、SBML Test Suite 失敗 0、4 OS CI 緑。

---

## M3. Analysis

| 状態 | ID | タスク | 仕様 | 依存 | 完了条件 |
|---|---|---|---|---|---|
| [ ] | T3-SEN-01 | CVODES forward sensitivity（解析 RHS、SensErrCon、reset 写像） | 04 §4.3 | M2 | 有限差分と相対 1e-5 |
| [ ] | T3-SEN-02 | IDAS forward sensitivity | 04 §4.3 | T3-SEN-01 | DAE model で同上 |
| [ ] | T3-SEN-03 | `sensitivity(method="local")` API（scale、NA 記録、未使用引数 error、D-121） | 04 §4.3, D-120, D-121 | T3-SEN-01 | test |
| [ ] | T3-SEN-04 | CVODES/IDAS adjoint（checkpoint、単一 output・時刻制約） | 04 §4.4 | T3-SEN-02 | forward と相対 1e-6 |
| [ ] | T3-SEN-05 | `qsp_sensitivity` class、print/summary/plot/as.data.frame | 04 §4.3 | T3-SEN-03 | test |
| [ ] | T3-GSA-01 | sampling 基盤（uniform/log_uniform、Philox purpose=3、並列評価、失敗試料の扱い） | 04 §4.5 | T3-SEN-05 | cores 違いで bit 一致 |
| [ ] | T3-GSA-02 | Sobol（Saltelli/Jansen、bootstrap CI） | 04 §4.5, D-122 | T3-GSA-01 | Ishigami 相当 test |
| [ ] | T3-GSA-03 | Morris（Campolongo μ*、μ、σ） | 04 §4.5 | T3-GSA-01 | 線形 model test |
| [ ] | T3-GSA-04 | MPGSA（classifier 式、KS 統計量、p_adjust="none" 明記） | 04 §4.5 | T3-GSA-01 | test |
| [ ] | T3-FIT-01 | fit data 検査（列規則、censored 判定、unit 換算、id、dose の subject 対応） | 04 §4.1.1–4.1.3 | M2 | 全誤用 error |
| [ ] | T3-FIT-02 | least_squares（additive / lognormal、weight、解析 gradient、nlminb、control key 検査） | 04 §4.1.4–4.1.5 | T3-FIT-01, T3-SEN-03 | 無ノイズ data で真値と相対 1e-6 |
| [ ] | T3-FIT-03 | maximum_likelihood（4 error model、M3、error parameter 初期値規則） | 04 §4.1.4 | T3-FIT-02 | 同上 + M3 test |
| [ ] | T3-FIT-04 | 共分散・SE・Wald CI・特異/bound 診断 | 04 §4.1.6 | T3-FIT-03 | test |
| [ ] | T3-FIT-05 | `qsp_fit` class と S3（coef, vcov, residuals, fitted, logLik, AIC/BIC, plot） | 04 §4.1.7 | T3-FIT-04 | test |
| [ ] | T3-NCA-01 | `nca()`（PKNCA 呼出し、route 規則、固定出力 parameter、未導入 error） | 04 §4.7, D-140 | M2 | R01/R02/R04 シミュレーションデータで analytic 値と一致 |
| [ ] | T3-DOC-01 | vignettes: fitting, sensitivity | 07 §7.12 | T3-FIT-05, T3-GSA-04 | build |

**M3 完了条件**: 07 §7.5 該当 test 合格、4 OS CI 緑。

---

## M4. Population pharmacometrics

| 状態 | ID | タスク | 仕様 | 依存 | 完了条件 |
|---|---|---|---|---|---|
| [ ] | T4-POP-01 | `population()` 分布指定検査・生成（5 分布、Philox purpose=1） | 04 §4.6.1, D-130 | M3 | 生成値の分布 test |
| [ ] | T4-POP-02 | Gaussian copula 相関（Cholesky、正定値検査） | 04 §4.6.2 | T4-POP-01 | 潜在正規相関の test |
| [ ] | T4-POP-03 | data.frame 入力（sweep / batch / 外部 vpop） | 04 §4.6.1(b) | T4-POP-01 | test |
| [ ] | T4-POP-04 | `qsp_population` class、`[`、print/summary/plot/as.data.frame | 04 §4.6.3 | T4-POP-01 | test |
| [ ] | T4-POP-05 | `simulate.qsp_population()`（thread pool、subject 別 dose、割込み、失敗 subject 報告） | 04 §4.6.4, 03 §3.14 | T4-POP-04 | cores=1 と 4 で bit 一致 |
| [ ] | T4-POP-06 | population result の plot（percentile 帯） | 05 §5.6 | T4-POP-05 | snapshot |
| [ ] | T4-BKD-01 | 正規化 ODE → backend 構文変換器と非対応要素検出 | 05 §5.5.2 | M3 | 非対応 model が `qspforge_backend_error` |
| [ ] | T4-BKD-02 | rxode2 backend（simulate） | 05 §5.5 | T4-BKD-01 | R01–R11, R15 で e ≤ 1e-5 |
| [ ] | T4-BKD-03 | mrgsolve backend（simulate） | 05 §5.5 | T4-BKD-01 | 同上 |
| [ ] | T4-BKD-04 | cross-backend CI job と結果表 | 07 §7.6 | T4-BKD-02, T4-BKD-03 | 超過 0 |
| [ ] | T4-NLM-01 | nlmixr2 adapter（data 変換 EVID/AMT/RATE、error model 対応、random → ETA） | 04 §4.2, D-111 | T4-BKD-02 | FOCEI で simulated data の真値回復（探索的 test） |
| [ ] | T4-NLM-02 | 6 method（fo, foce, focei, saem, laplace, agq）の結線と qsp_fit 追加 field | 04 §4.2 | T4-NLM-01 | 各 method の smoke + 収束 test |
| [ ] | T4-NLM-03 | 未導入時 error 文言と自動 install 禁止の test | 04 §4.2 | T4-NLM-01 | test |
| [ ] | T4-MC-01 | Monte Carlo workflow（population + simulate の集約 summary、R14 N=10000） | 07 §7.4 | T4-POP-05 | 統計 test |
| [ ] | T4-DOC-01 | vignette: population | 07 §7.12 | T4-NLM-02 | build |

**M4 完了条件**: §7.6 合格、全 NLME method test 合格、4 OS CI 緑。

---

## M5. QSPForge Studio

> **2026-11-30 改訂:** 範囲外または後回し。design/README §0.0 参照。

| 状態 | ID | タスク | 仕様 | 依存 | 完了条件 |
|---|---|---|---|---|---|
| [ ] | T5-STU-01 | 内部 component 置換・削除関数（非 export、TP-04 次第で公開） | 05 §5.7, Q-04 | M4 | unit test |
| [ ] | T5-STU-02 | `qspforge_studio()` 骨格、6 tab、単一 reactiveVal 状態、Suggests 検査 | 05 §5.7 | T5-STU-01 | 起動 test |
| [ ] | T5-STU-03 | Model tab: 11 table editor、編集ごと validate 表示 | 05 §5.7 | T5-STU-02 | shinytest2 |
| [ ] | T5-STU-04 | reaction network 図（visNetwork） | 05 §5.7 | T5-STU-03 | shinytest2 |
| [ ] | T5-STU-05 | Simulate / Fit / Sensitivity / Population tab（公開 API 呼出しのみ） | 05 §5.7 | T5-STU-03 | shinytest2 |
| [ ] | T5-STU-06 | Results tab と保存（.qsp.json、CSV、再現 R script） | 05 §5.7 | T5-STU-05 | 書出し script を `Rscript` で実行し同一結果 |
| [ ] | T5-STU-07 | 内部用語非表示の検査（UI 文字列 grep test） | 01 §1.2.1 | T5-STU-05 | test |
| [ ] | T5-DOC-01 | vignette: studio | 07 §7.12 | T5-STU-06 | build |

**M5 完了条件**: shinytest2 合格、4 OS CI 緑。

---

## M6. v1.0 release

> **2026-11-30 改訂:** T6-REL-01（SimBiology parity 表）は範囲外。v1.0 の条件は方針転換に合わせて見直す（未着手）。design/README §0.0 参照。

| 状態 | ID | タスク | 仕様 | 依存 | 完了条件 |
|---|---|---|---|---|---|
| [ ] | T6-REL-01 | `docs/parity.md` 完成（機能 → API・test file・既知差異） | 07 §7.11 | M5 | 全行「済」 |
| [ ] | T6-REL-02 | performance benchmark 実施・閾値判定 | 07 §7.8 | M5, TP-06 | 全閾値達成、結果保存 |
| [ ] | T6-REL-03 | 文書完成（全 roxygen、全 vignette、pkgdown） | 07 §7.12 | M5 | R CMD check NOTE 0 |
| [ ] | T6-REL-04 | 第三者 license review | 06 §6.7 | M5 | review 記録 |
| [ ] | T6-REL-05 | clean-room 確認（同梱資産の出所記録） | 06 §6.8 | M5 | 記録 |
| [ ] | T6-REL-06 | coverage 目標（R 90% / C++ 85%）確認 | 07 §7.1 | M5 | 達成 |
| [ ] | T6-REL-07 | version 1.0.0、NEWS、tag（user 指示時のみ push） | 07 §7.9 | T6-REL-01〜06 | release 作成 |

**M6 完了条件**: 設計 07 §7.10 M6 の全条件。

---

## v1.1 backlog（v1.0 範囲外）

- SED-ML / PEtab / OMEX 対応（05 §5.4）
- NLME covariate model（Q-05）
- multiple-dose NCA（Q-06）
- virtual population acceptance アルゴリズム（Q-07）
- 準乱数列（Sobol sequence）サンプリング（04 §4.5）
- 状態依存 event を持つ model の感度（D-121）
- atol の state 別指定
