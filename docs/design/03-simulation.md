# 03. Simulation

## 3.1 API

```r
simulate(model, times = NULL, end = NULL, step = NULL, dose = NULL,
         variant = NULL, outputs = NULL, solver = "auto",
         rtol = 1e-8, atol = 1e-10, seed = 1, cores = 1,
         backend = "qspforge", nsim = NULL)
```

`stats::simulate` の S3 method `simulate.qsp_model` として実装する（D-001）。

### 3.1.1 引数規則

| 引数 | 規則 |
|---|---|
| `times` | 有限 numeric、長さ >= 1、`>= 0`、厳密に昇順、重複不可（**D-061**）。並べ替え・重複除去を自動で行わない。違反は `qspforge_error` |
| `end`, `step` | 両方指定必須（片方のみは error）。`end > 0`、`step > 0`。`times = seq(0, end, by = step)` と完全に同義（R の `seq()` をそのまま呼ぶ） |
| `times` と `end/step` | 排他。両方指定は error。どちらも未指定も error（既定の時間範囲は持たない） |
| `dose` | `NULL`、`qsp_dose`、または `qsp_dose` のみからなる list |
| `variant` | `NULL`、`qsp_variant`、または `qsp_variant` のみからなる list（左→右適用、§2.14） |
| `outputs` | `NULL`（既定出力 §3.8）または character。要素は species id（concentration）、`amount(<species>)`、state id、parameter id、compartment id、observable id。未知名は error。重複は error |
| `solver` | `"auto"`, `"cvode_bdf"`, `"cvode_adams"`, `"ida"`, `"ssa"`, `"tau_explicit"`, `"tau_implicit"` |
| `rtol` | 正の有限 numeric(1)、`< 1` |
| `atol` | 正の有限 numeric(1)。v1.0 は scalar のみ。atol は各 state の内部 amount unit（§2.4 D-011）/ state unit で適用される |
| `seed` | 整数値 numeric(1)、`0 <= seed <= 2^31 - 1` |
| `cores` | 整数 >= 1。**D-062**: 複数 run（population、§4.6）でのみ計算に影響する。単一 run では計算に影響せず provenance に記録する（文書化された挙動） |
| `backend` | `"qspforge"`（既定）, `"rxode2"`, `"mrgsolve"`（§5.5） |
| `nsim` | §1.4 参照 |

### 3.1.2 時刻の範囲

- 積分は常に t = 0 から開始する（`times` に 0 が含まれなくても）。出力は要求された時刻のみ。
- dose 時刻・event 時刻が最終出力時刻を超える場合、その投与・event は実行されない。この事実（件数と時刻）は `diagnostics$skipped_doses` に記録する。

## 3.2 Solver 選択

| `solver` | 条件 | 使用 |
|---|---|---|
| `"auto"` | algebraic rule なし | CVODE BDF + Newton + dense LU |
| `"auto"` | algebraic rule あり | IDA |
| `"cvode_bdf"` | algebraic rule ありなら error | CVODE BDF |
| `"cvode_adams"` | algebraic rule ありなら error | CVODE Adams-Moulton + Newton + dense LU（2026-12-01 に fixed-point 反復から変更。小さな非硬い model で速い） |
| `"ida"` | 常に可 | IDA（ODE も DAE 形式 `F = y' - f` として解く） |
| `"ssa"`, `"tau_explicit"`, `"tau_implicit"` | §3.12 の制約 | stochastic |

stiff / non-stiff を推測して solver を切り替えてはならない（MUST NOT）。

### 3.2.1 固定 solver 設定（D-063）

ユーザー公開しない。（2026-11-30 改訂: provenance は廃止したため記録しない。README §0.0）

| 設定 | 値 |
|---|---|
| CVODE/IDA max steps（出力区間あたり） | 100000（one-step mode で駆動するため、出力時刻の間の内部 step 数を driver が数えて超過時に `qspforge_solver_error`） |
| max order | CVODE BDF 5、Adams 12、IDA 5（SUNDIALS 既定） |
| 初期 step | SUNDIALS 既定（自動） |
| max step size | 無制限（dose / event 時刻は `tstop` で厳密に止まる） |
| 線形 solver | dense direct（SUNDIALS SUNLinSol_Dense） |
| Jacobian | 解析 Jacobian（§6.4） |
| root finding | CVODE/IDA の rootfinding（状態依存 trigger のみ） |

## 3.3 初期化順序（t = 0）

以下の順序で実行する（MUST、reference test `test-init-order.R` で固定）。

```text
1. base values        : model の宣言値（compartment volume, species initial→amount, state initial, parameter value）
2. variants           : 左→右に適用
3. population values  : population simulation 時のみ、subject の parameter 値を適用（§4.6）
4. initial rules      : topological 順に評価・代入
5. assignment rules   : topological 順に評価
   (DAE)              : IDACalcIC で代数変数の整合初期値を計算
6. dose at t = 0      : time + lag = 0 の bolus を加算、infusion を開始
   → assignment rules 再評価（+ DAE 整合化）
7. event evaluation   : trigger を評価（t<0 では false とみなす。D-042）
8. event cascade      : §3.5
9. output             : t = 0 が times に含まれる場合、ここでの値を出力
```

v0.1 §26 の 8 段階に「population values」を 2 と 4 の間に挿入した（`simulate.qsp_population` は `variant` を受け付けないため（§4.6.4）、段階 2 と 3 が同じ target を競合することはない）。

species の初期 amount は step 2–4 完了後の volume と concentration から計算する（initial rule が volume を変える場合も整合する）。

## 3.4 Discontinuity 処理

dose 時刻、時刻 trigger、event delay 実行時刻は事前に計算できる「既知不連続時刻」として `tstop` で厳密に停止する。状態依存 trigger は root finding で検出する。

各不連続時刻 t_d での処理順序:

```text
1. 積分を t_d まで進める（左極限値を得る）
2. 当該時刻の bolus dose を加算、infusion の開始/終了を切替
3. assignment rules 再評価（+ DAE 整合化）
4. event 評価・cascade（§3.5）
5. solver を reinit（CVodeReInit / IDAReInit）
```

同一時刻に dose と event がある場合は dose が先（t = 0 の順序と一致）。

**D-051**: 出力時刻が不連続時刻と一致する場合、出力値は上記処理後の値（右連続）。左極限値は出力しない。不連続時刻の一覧は `diagnostics$discontinuities` に記録する。

## 3.5 Event 実行と cascade（D-040, D-042）

### 3.5.1 trigger 検出

- trigger 式中の各比較 `a op b` を root 関数 `g = a - b` に変換する（`&&`, `||`, `!` は boolean 合成）。root 検出時に trigger 全体を再評価し、false → true の遷移のみを発火とする。
- 時刻のみに依存する比較（`time >= c`、c が定数式）は root finding ではなく既知不連続時刻として扱う。
- t = 0 では直前の値を false とみなす（D-042）。SBML 由来で `trigger_initial_value = TRUE` の event は直前値を true とみなす。
- 比較（leaf）の真偽の決め方（2026-10-05 確定）:
  - 時刻 leaf（一方の辺が `time`（または `time` の正の定数倍）で、他方が parameter と定数だけで決まるもの）は、閾値ちょうどの時刻で切り替わるとみなす（`>` と `>=`、`<` と `<=` を区別しない）。閾値時刻は既知不連続時刻として `tstop` で停止する。
  - 状態 leaf の t = 0 での値は書かれた比較どおり（`g = lhs - rhs` が 0 なら `>=`・`<=` は真、`>`・`<` は偽）。
  - root で停止したときは、交差した leaf を交差方向から決まる「交差直後の値」にする（`>`/`>=` は上向き交差で真、`<`/`<=` は下向き交差で真）。
  - それ以外の更新では、`g != 0` なら符号で決め、`g == 0` なら前の値を保つ。
- DAE では、各 event グループの代入後に solver を再初期化して代数変数を整合させてから trigger を再評価する。

### 3.5.2 1 時刻での処理

```text
round = 0
pending = 現時刻で発火した event 集合 ∪ 現時刻に delay が満了した event 集合
while pending が空でない:
    pending を priority 降順にグループ化
    最高 priority グループ G を取り出す
    G の全 assignment 値を現在の状態で評価（delay なしのもの）／
        trigger 時に保存済みの値を用いる（delay ありのもの、use_values_from_trigger_time = TRUE）
    G の全 assignment を同時適用
    executed += |G|
    if executed > 1000: qspforge_event_error
    assignment rules 再評価（+ DAE 整合化）
    全 trigger を再評価し、false→true となった event を pending に追加
    （delay > 0 の event は pending ではなく、t + delay の予約に追加）
```

- 上限 1000 は「1 時刻で実行された event の総数」で数える。
- 同 priority で target を共有する event は validation 時点で禁止済み（§2.12）。
- `persistent = FALSE`（SBML 由来のみ）の delay event は、実行時刻に trigger が false なら取り消す。
- 実行された全 event は `diagnostics$event_log`（time, event_id, priority, round）に記録する。

## 3.6 Infusion

infusion 中の target species の amount 方程式に `+ F·amount/duration` を加える（区間 `[t_start, t_start + duration)`）。開始・終了時刻はともに既知不連続時刻。複数 infusion は加算。

## 3.7 Negative value handling（D-070）

`nonnegative = TRUE` の species（amount）・state について:

- CVODE/IDA を one-step mode（`CV_ONE_STEP` / `IDA_ONE_STEP`）で駆動し、各内部 step 受理後に検査する。出力値は `CVodeGetDky` 補間で得る。
- `x < -10 × atol` → `qspforge_solver_error`（component, time, value を含む）。
- `-10 × atol <= x < 0` → 0 に補正し solver を reinit。
- 補正回数を component 別に `diagnostics$nonnegative_corrections`（component_id, count, first_time, min_value）に必ず記録する。
- 補間出力値が `[-10×atol, 0)` の場合も 0 として出力し、同じ記録に計上する。
- RHS 評価中の試行値は補正しない（solver の収束を壊さないため）。

## 3.8 既定出力

`outputs = NULL` の場合、以下をこの順で出力する: 全 species（concentration、追加順ではなく id の辞書順 — C locale）、全 state（辞書順）、全 observable（辞書順）。parameter・compartment・amount は明示指定時のみ。

## 3.9 Result（D-080）

class `qsp_result`。fields:

| field | 内容 |
|---|---|
| `time` | numeric、行ごとの時刻 |
| `subject` | 単一 run は `NULL`。population は行ごとの subject ID（integer） |
| `values` | numeric matrix。行 = (subject,) time、列 = outputs。列名は output 名（`amount(Drug)` を含む） |
| `units` | named character（列名 → unit） |
| `outputs` | character（列名、順序は `values` と一致） |
| `diagnostics` | §3.10 |
| `provenance` | §3.11 |

`as.data.frame()` は wide format: 列 `subject`（population のみ）, `time`, 各 output。列名は output 名をそのまま用いる（`check.names = FALSE`）。unit は列属性 `attr(, "unit")` に付与する。

## 3.10 Diagnostics

| field | 内容 |
|---|---|
| `solver` | 実際に使用した solver 名 |
| `stats` | steps, rhs_evals, jac_evals, lin_setups, err_test_fails, nonlin_iters, nonlin_conv_fails, root_evals（run ごと） |
| `nonnegative_corrections` | §3.7 |
| `event_log` | §3.5 |
| `dose_log` | 実行された投与（time, target, amount_applied, type, rate, end_time） |
| `skipped_doses` | §3.1.2 |
| `discontinuities` | 時刻と原因 |
| `unit_conversions` | compile 時に挿入した換算係数（component, from, to, factor） |
| `validation_notes` | validate の notes（例: assignment target の宣言値不使用） |
| `processing` | 実行した内部処理段階の名称一覧（ユーザー語彙で: "parse", "validate", "unit check", "normalize", "optimize", "solve"） |
| `warnings` | 文字列ベクトル（空でも存在） |

## 3.11 Provenance

> **2026-11-30 改訂:** **廃止**。本節は履歴として残す。`qsp_result` に provenance は無い。README §0.0 参照。

全計算結果（`qsp_result`, `qsp_fit`, `qsp_sensitivity`, `qsp_population`, `qsp_nca`）に共通 schema で保存する（MUST）。

```text
qspforge_version, model_schema_version, model_hash (SHA-256, §5.2),
solver, sundials_version, rtol, atol, solver_settings (§3.2.1),
parameter_values (variant・initial rule 適用後の実効値),
initial_values (t=0 確定後の state 値),
variant (適用順の list), dose (展開済み schedule),
times, seed, cores, backend, backend_versions (optional backend 使用時),
r_version, os (Sys.info の sysname/release/machine), platform (R.version$platform),
timestamp (ISO 8601 UTC), call (match.call を deparse した文字列)
```

timestamp と call は再現性比較から除外する項目として明記する（`all.equal` 用 helper は内部関数）。

## 3.12 Stochastic simulation（D-100）

### 3.12.1 対象 model 制約（違反は validation error）

- `add_ode` を持たない。algebraic rule を持たない。
- reaction に参加する全 species の amount unit が `item`。初期 amount が整数。
- stoichiometric coefficient が整数。
- dose は bolus のみ、amount × F が整数（unit item）。infusion は error。
- assignment rule、initial rule、event は可。

### 3.12.2 Propensity

propensity a_j は rate 式をそのまま amount/time に換算した値（`rate_basis = "concentration"` は × V、`"amount"` はそのまま）。SBML Test Suite の慣例どおり、mass-action の組合せ補正は自動で行わない（ユーザーの rate 式が propensity そのもの）。`a_j < 0` または非有限は `qspforge_solver_error`。

### 3.12.2a チャネルと propensity の追加規則（2026-10-08 確定）

- 可逆 reaction（`<->`）は順方向（forward_rate、stoichiometry そのまま）と逆方向（reverse_rate、stoichiometry 符号反転）の 2 チャネルに分ける。
- propensity が `time` に（直接または assignment rule 経由で）依存する model は validation error（Gillespie 法は event 間で propensity が一定であることを前提とするため）。parameter の event による変更は区分一定なので可。
- 各チャネルの「次数」は reactant の係数の和とし、tau 選択（§3.12.4）の highest order of reaction（HOR）の計算に用いる。
- event の比較（leaf）は、状態が離散的に跳ぶため、反応・leap のたびに書かれた比較どおりに直接評価する（時刻 leaf は §3.5.1 と同じく閾値で切り替わる）。event は各反応（SSA）または各 leap（tau-leaping）の直後に評価する。
- 出力・dose・時刻 leaf・遅延 event の時刻（既知不連続時刻）を跨ぐ反応時刻が引かれた場合、その乱数は破棄し、時刻を不連続時刻まで進めて処理してから引き直す（指数分布の無記憶性により厳密）。
- 乱数は stream（seed, subject_id, purpose = 2）から順に消費する。標準の単一 run は subject_id = 1。Poisson 乱数は平均 λ < 30 では乗算法（Knuth）、λ >= 30 では PTRS（Hörmann 1993）で生成する。
- reacting species の amount が負になったら `qspforge_solver_error`。初期 amount（initial rule 適用後）と dose 量（F・unit 換算後）が整数でなければ `qspforge_validation_error`。

### 3.12.3 SSA

Gillespie direct method。乱数 2 本/反応（次反応時刻、反応選択）を Philox stream（purpose = 2）から取得。

### 3.12.4 Explicit tau-leaping

Cao, Gillespie & Petzold (2006) の tau 選択、ε = 0.03、critical reaction 閾値 n_c = 10、tau < 10/a_0 の場合は SSA を 100 step 実行。負の個体数が生じた場合は tau を半分にして再試行。

tau-leaping は近似法である。ε = 0.03 での実測（birth–death、kb = 1000 item/h、kd = 0.1 1/h、t = 20 h、60 run）では平均の相対誤差が explicit で +0.95%、implicit で −0.85%（SSA は統計誤差内で一致）。explicit は前進 Euler、implicit は後退 Euler と同様に符号が逆の偏りを持つ。厳密な分布が必要な場合は SSA を使う。

### 3.12.5 Implicit tau-leaping

Rathinam et al. (2003) の implicit tau 法。非線形方程式は KINSOL で解き、結果を整数丸め（Rathinam の rounding）。tau 選択は 3.12.4 と同じ規則。

固定パラメータ（ε 等）は provenance に記録する（2026-11-30 改訂: 廃止。README §0.0）。

### 3.12.6 出力と複数 realization

出力時刻 t の値は t 以前の最後の反応後の状態。単一 `simulate()` は 1 realization（subject ID = 1）。複数 realization は `population(model, n = N, parameters = list())`（全 fixed）を simulate し、subject ID ごとに独立 stream を使う。

## 3.13 Random number generation（D-090）

counter-based RNG **Philox4x32-10**（Salmon et al. 2011）を C++ で自前実装し、公開 test vector で検証する。

- key: `k0 = seed`（uint32）、`k1 = 0x51535046`（ASCII "QSPF"）。
- counter: `c0 = draw_index`（uint32、下位）、`c1 = draw_index >> 32`、`c2 = subject_id`（uint32）、`c3 = purpose`。
- purpose: 1 = population parameter、2 = stochastic simulation、3 = global sensitivity sampling、4 = bootstrap、5 = fit multistart（予約）。
- 1 回の Philox 呼出しで 128 bit → double 2 個: `u = ((x0 >> 5) * 2^26 + (x1 >> 6) + 0.5) / 2^53`（開区間 (0,1)）、同様に (x2, x3)。
- 標準正規は `u` の逆関数変換（`qnorm` 相当。C++ 実装は Wichura AS241 を用い、R の `qnorm` との一致を test する）。
- stream は (seed, subject_id, purpose) で決まり、thread 数・実行順に依存しない（MUST）。test で `cores = 1` と `cores = 4` の bit 一致を検証する。

## 3.14 並列実行

複数 run（population subject）は C++ `std::thread` pool で並列化する（D-192）。worker 内で R API を呼ばない（MUST NOT）。結果は subject ID 順に格納し、実行順に依存しない。ユーザー割込みは main thread で 0.1 秒以下の間隔で `R_CheckUserInterrupt` を確認し、検出時は全 worker を停止して `qspforge_error`（"interrupted"）を投げる。
