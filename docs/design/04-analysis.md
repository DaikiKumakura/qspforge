# 04. Analysis: fit, sensitivity, population, NCA

> **2026-11-30 改訂:** 本章の `provenance` field は廃止（README §0.0）。fit・sensitivity の範囲と NLME の扱い（nlmixr2 に委譲するか範囲外にするか）は未決で、`docs/progress.md` の次の作業 5 を参照。

## 4.1 Parameter estimation — native

```r
fit(model, data, parameters, dose = NULL, variant = NULL,
    method = "least_squares", bounds = NULL, error_model = "additive",
    random = NULL, control = list())
```

`generics::fit` の S3 method `fit.qsp_model`（D-001）。

### 4.1.1 data（D-110）

long format data.frame。

| 列 | 必須 | 規則 |
|---|---|---|
| `time` | ✓ | 有限、`>= 0` |
| `observable` | ✓ | character。simulate の `outputs` に指定可能な名前（observable / species / `amount(X)` / state） |
| `value` | ✓ | numeric。`NA` は censored 行（下記）でのみ許可 |
| `id` | | subject 識別子（character または integer）。無ければ全行を単一 subject とする |
| `unit` | | 行ごとの unit。output の unit と同次元であること（換算する）。列が無い場合、value は output の宣言 unit で記録されているものとする |
| `weight` | | 正の有限 numeric。既定 1 |
| `lloq` | | 非負 numeric または NA |

- 上記以外の列が存在したら error（covariate は v1.1、Q-05）。
- censored 行: `!is.na(lloq) & (is.na(value) | value < lloq)`。`least_squares` で censored 行があれば error（suggestion: `method = "maximum_likelihood"`）。`maximum_likelihood` では M3 法（censored likelihood `P(Y < lloq)`）。
- 同一 (id, observable, time) の重複行は許可（反復測定）。

### 4.1.2 parameters, bounds, start

- `parameters`: 推定する parameter id の character（重複・未知・assignment/algebraic target は error）。compartment volume を推定する場合も、その volume を parameter で定義して参照する（v1.0 は parameter のみ推定可）。
- `bounds`: `NULL` または `list(lower = c(<id> = ...), upper = c(...))`。名前は `parameters` の部分集合。未指定は `lower = -Inf`, `upper = Inf`。`lower < upper` 必須。開始値が範囲外なら error（clipping しない）。
- start = variant 適用後の model 値。
- 推定は自然 scale で行う（変換なし）。

### 4.1.3 dose の subject 対応

`dose` は `NULL` / `qsp_dose` / `qsp_dose` の list（全 subject 共通）、または `id` の値を名前に持つ named list（各要素は `qsp_dose` または その list）。named list の場合、data の全 id が名前に存在しなければ error、余分な名前も error。

### 4.1.4 method と error model

`method ∈ {"least_squares", "maximum_likelihood", "fo", "foce", "focei", "saem", "laplace", "agq"}`。NLME 系は §4.2。

`error_model`: character(1)（全 observable 共通）または observable 名を名前に持つ named character。値 ∈ {`additive`, `proportional`, `combined`, `lognormal`}。f = 予測値、y = 観測値。

| model | 分散 / 変換 | error parameter |
|---|---|---|
| additive | Var = a² | a > 0 |
| proportional | Var = (b·f)² | b > 0 |
| combined | Var = a² + (b·f)²（加算分散型） | a, b > 0 |
| lognormal | log y ~ N(log f, σ²)。y > 0, f > 0 必須 | σ > 0 |

- `least_squares`: 目的関数 `Σ w_i r_i²`。r = y − f（additive）または log y − log f（lognormal）。`proportional`/`combined` は error（suggestion: maximum_likelihood）。
- `maximum_likelihood`: −2 log L（weight は分散を Var/w で割る形で適用）。error parameter は構造 parameter と同時推定し、内部では log scale で最適化する。
- error parameter の初期値（決定的規則）: 開始 parameter での残差から、additive a₀ = RMS(y−f)、proportional b₀ = RMS((y−f)/f)、combined a₀ = RMS(y−f)/√2・b₀ = RMS((y−f)/f)/√2、lognormal σ₀ = RMS(log y − log f)。値が 0 の場合は error（完全一致データ）。

### 4.1.5 optimizer と control

- optimizer は `stats::nlminb` 固定。gradient は CVODES forward sensitivity（§4.3）による解析 gradient を渡す。
- `control` の許可 key: `iter_max`（既定 200）、`eval_max`（300）、`rel_tol`（1e-10）、`x_tol`（1.5e-8）、`trace`（0）。未知 key は error。
- 収束判定は nlminb の `convergence`/`message` をそのまま保存し、`convergence = 0` 以外は result を返した上で `warning`（class `qspforge_warning`）を出す。

### 4.1.6 不確実性

- least_squares: `Cov = σ̂² (JᵀWJ)⁻¹`、`σ̂² = SSR/(n − p)`、J は最適点での感度行列。`n <= p` なら Cov = NA と diagnostics 記録。
- maximum_likelihood: `Cov = H⁻¹`、H は −log L の Hessian（`stats::optimHess`、解析 gradient 使用）。
- 特異（条件数 > 1e12 または逆行列失敗）なら SE = NA、`diagnostics$covariance_status` に理由を記録。bound 上の推定値は `diagnostics$at_bound` に記録。
- 95% Wald CI を `estimates` 表に含める（`estimate ± qnorm(0.975)·SE`、自然 scale）。

### 4.1.7 qsp_fit

fields: `estimates`（data.frame: parameter, estimate, se, lower_ci, upper_ci, start, lower_bound, upper_bound, at_bound）、`error_parameters`、`standard_errors`、`covariance`、`objective`、`objective_type`（"ssr" / "-2LL"）、`convergence`、`iterations`、`predictions`（data 行と対応）、`residuals`（raw と weighted / normalized）、`n_obs`、`n_parameters`、`diagnostics`、`provenance`、`model`（推定値を反映した qsp_model）。

## 4.2 NLME — nlmixr2 adapter（D-111）

- `method ∈ {"fo","foce","focei","saem","laplace","agq"}` は nlmixr2 adapter に委譲する。`nlmixr2` は Suggests。未インストール時は `qspforge_backend_error`:
  `NLME requires package 'nlmixr2'.\nInstall it before using method='<method>'.`
  自動 install しない（MUST NOT）。
- `random`: named numeric。名前 = 個体間変動を持つ parameter（`parameters` の部分集合）、値 = ω² 初期値（> 0）。個体 parameter は `P_i = θ · exp(η_i)`、η ~ N(0, Ω)、Ω は対角（v1.0）。NLME method で `random = NULL` は error、native method で `random` 指定も error。
- data は `id` 列必須。
- adapter は qsp_model を rxode2 model 関数へ変換し（§5.5 と共通の変換器）、dose を EVID/AMT/RATE 行に展開した nlmixr2 data を作る。nlmixr2 の method 名対応: fo→"fo", foce→"foce", focei→"focei", saem→"saem", laplace→"laplace", agq→"agq"。
- error model 対応: additive→`add()`, proportional→`prop()`, combined→`add() + prop()`（combined2）, lognormal→`lnorm()`。
- 変換できない model 要素（§5.5.2）を含む場合は `qspforge_backend_error`。
- `qsp_fit` の追加 fields: `omega`, `eta`（subject ごと）, `individual_predictions`, `population_predictions`, `nlmixr2_object`（元 object、diagnostics 用）, provenance の `backend_versions` に nlmixr2 / rxode2 / nlmixr2est version。
- covariate model は v1.1（Q-05）。

## 4.3 Local sensitivity（D-120）

```r
sensitivity(model, parameters, outputs, times, method = "local",
            scale = "absolute", dose = NULL, variant = NULL,
            bounds = NULL, seed = 1, control = list())
```

共通: `parameters` は parameter id。`outputs` は simulate と同じ名前空間。`times` は §3.1.1 の規則。`method ∈ {"local","adjoint","sobol","morris","mpgsa"}`。

- method = "local": CVODES（DAE は IDAS）forward sensitivity、staggered corrector、感度方程式の RHS は解析的（記号微分 §6.4）。sensitivity も error control に含める（`CVodeSetSensErrCon(TRUE)`）。
- observable の感度は連鎖律 `dy/dp = ∂g/∂x · s + ∂g/∂p`。
- 不連続時刻（dose / 時刻 event）では reset 写像 h について `s⁺ = ∂h/∂x · s⁻ + ∂h/∂p` を適用。bolus の加算は s を変えない。
- **D-121**: 状態依存 trigger（root finding 対象）を持つ model の local/adjoint sensitivity は v1.0 では `qspforge_validation_error`（event 時刻の parameter 依存性補正は未実装と明記）。
- `scale`: `"absolute"` は ∂y/∂p、`"relative"` は `(p/y)·∂y/∂p`、y = 0 なら NA（NA の件数を diagnostics に記録）。
- `bounds`, `seed`, `control` は local で指定されたら error（未使用引数の黙殺をしない）。
- result: class `qsp_sensitivity`、`values` は array [time, output, parameter]、`as.data.frame()` は long（time, output, parameter, value）。outputs の値自体も `outputs_values` に保存。

## 4.4 Adjoint sensitivity

- method = "adjoint": `length(outputs) == 1` かつ `length(times) == 1` を要求（それ以外は error）。endpoint = y(T)。AUC 等の積分量はユーザーが state（`add_ode(target = "AUC", rhs = "Drug")`）として定義する。
- CVODES adjoint（checkpoint 間隔 100 step、Hermite 補間）／DAE は IDAS adjoint。
- 結果は gradient ベクトル（parameter 名付き）。`scale` は local と同じ。
- reference test: forward sensitivity と相対差 1e-6 以内で一致すること。

## 4.5 Global sensitivity（D-122）

- `bounds`: 必須。`list(lower = ..., upper = ...)`、名前は `parameters` と完全一致。
- `control` 共通 key: `sampling ∈ {"uniform","log_uniform"}`（既定 uniform。log_uniform は lower > 0 必須）、`cores`（既定 1）。
- サンプリングは Philox（purpose = 3）擬似乱数 Monte Carlo（準乱数列は v1.1）。
- scalar 出力: (output, time) の各組合せを独立した scalar 出力として扱う。

| method | 規則 | control key |
|---|---|---|
| sobol | Saltelli (2010) A/B/A_B^i 行列。first-order: Saltelli 2010 推定量、total: Jansen (1999) 推定量。評価回数 N(k+2)。CI は bootstrap（Philox purpose = 4） | `n`（既定 1000）, `n_boot`（既定 1000）, `conf`（0.95） |
| morris | Campolongo et al. (2007) 改良法 μ*、μ、σ。p = `levels`（既定 4）、Δ = p/(2(p−1))、trajectory 数 r | `r`（既定 20）, `levels`（4） |
| mpgsa | 試料を `classifier` で accepted/rejected に分け、各 parameter の両群の経験分布の Kolmogorov–Smirnov 統計量と p 値を報告。`length(times) == 1` 必須 | `n`（既定 1000）, `classifier`（必須、outputs を symbol とする boolean expression、§2.11 文法） |

- 多重比較補正（MPGSA の p 値）は行わず、その旨を result に明記する（`p_adjust = "none"`）。
- 1 run でも solver error が起きたら、該当試料・error message を diagnostics に記録し全体を error とする（欠損試料を黙って除外しない）。
- `seed` 既定 1、result の provenance に保存。

## 4.6 Population（D-130）

```r
population(model, n = NULL, parameters, correlations = NULL, seed = 1)
```

### 4.6.1 分布指定

`parameters` は以下のどちらか。

(a) named list。名前 = parameter id、要素 = list(dist = ..., ...)。

| dist | field（R の d/p/q 関数の引数名に一致） |
|---|---|
| `fixed` | `value` |
| `normal` | `mean`, `sd`（> 0） |
| `lognormal` | `meanlog`, `sdlog`（> 0） |
| `uniform` | `min`, `max`（min < max） |
| `truncated_normal` | `mean`, `sd`, `lower`, `upper`（lower < upper） |

未知 field・欠落 field は error。`n` 必須（整数 >= 1）。`parameters = list()` は全 subject が model 値（stochastic realization 用、§3.12.6）。

(b) data.frame。列 = parameter id（全列 numeric・有限）、行 = subject。`n` は NULL または `nrow` と一致。`correlations` は指定不可。parameter sweep・batch・外部 virtual population 取込に用いる。

### 4.6.2 相関（Gaussian copula）

`correlations` は相関行列（対称、対角 1、dimnames = 分布指定の非 fixed parameter の部分集合）。Cholesky 失敗（正定値でない）は error。標準正規 z（Philox purpose = 1, subject_id = i, draw_index = parameter 順序 index）に Cholesky 因子を掛け、各周辺分布へ変換:
normal `mean + sd·z`、lognormal `exp(meanlog + sdlog·z)`、uniform `min + Φ(z)(max−min)`、truncated_normal `mean + sd·Φ⁻¹(Φ(a) + Φ(z)(Φ(b) − Φ(a)))`（a, b は標準化境界）。
相関は copula（潜在正規）上の相関であり、uniform / truncated_normal では結果の Pearson 相関と一致しない旨を文書化する。parameter 順序は id の辞書順（C locale）で固定する。

### 4.6.3 qsp_population

fields: `model`, `parameters`（matrix n × p、列名 id）、`subject`（1..n integer）、`specification`、`seed`、`provenance`。`[`（subject index で抽出、ID は保持）を提供（Q-07）。

### 4.6.4 simulate.qsp_population

`simulate(population, times, end, step, dose, outputs, solver, rtol, atol, seed, cores, backend)`。`variant` 引数は受け付けない（model へ事前適用は不可なので、variant が必要なら parameter を population 側に含める）。subject 間は独立。dose は全 subject 共通、または subject ID を名前に持つ named list（§4.1.3 と同じ規則）。stochastic solver の場合は subject ID で stream が決まる。`cores` を変えても結果は bit 一致（MUST）。一部 subject で solver error が起きた場合は全体 error とし、失敗 subject ID と message を error に含める。

## 4.7 NCA（D-140）

```r
nca(data, dose, route)
```

- `PKNCA`（AGPL-3）は Suggests。source を copy / vendor しない。未インストール時は `qspforge_backend_error`（§4.2 と同形式）。
- `data`: long data.frame、列 `time`, `value`（必須）, `id`, `unit`（任意）。他列は error。`qsp_result` を直接は受け付けない（`as.data.frame` 後に整形する）。
- `dose`: `qsp_dose`（`n = 1` のみ。`n > 1` は error、Q-06）。全 subject 共通。
- `route ∈ {"iv_bolus","iv_infusion","extravascular"}`。iv_infusion は dose に duration/rate 必須、iv_bolus・extravascular は bolus dose 必須。不整合は error。
- 出力 parameter（固定集合）: cmax, tmax, tlast, clast, auclast, aucinf_obs, aumclast, half_life, lambda_z, r_squared_adj, cl_obs（iv）/ cl_f_obs（extravascular）, vz_obs / vz_f_obs, mrt_last。PKNCA の既定 lambda_z 点選択規則（adj. R² 基準）を用い、その設定を provenance に記録。
- result: class `qsp_nca`、`as.data.frame()` は long（id, parameter, value, unit）。
