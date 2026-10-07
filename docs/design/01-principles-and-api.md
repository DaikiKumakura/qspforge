# 01. Purpose, Principles, Public API

## 1.1 背景と目的

QSP / PBPK / PK-PD / systems biology では、mechanistic model 構築、ODE/DAE simulation、dosing、scenario/variant、parameter estimation、NLME、sensitivity、virtual population、NCA、Monte Carlo、model exchange、GUI を統合して扱う環境が必要である。MATLAB SimBiology はこれらを統合提供している。R には `rxode2`、`nlmixr2`、`mrgsolve`、`PKNCA` 等の優れた個別 tool があるが、統一された model 意味論と簡潔な API の下で扱う総合 QSP 環境は存在しない。

QSPForge の目的は、

> QSP 研究者が R 上で、mechanistic model の構築、simulation、parameter estimation、sensitivity analysis、population analysis、model exchange までを、一貫した簡単な操作で実行できるオープンな計算環境を提供すること

である。目標は SimBiology の模倣ではなく、**SimBiology と同等以上の機能 + より単純な API + より透明な計算 + 高い再現性 + 拡張可能な内部構造 + vendor lock-in の排除** である。

設計上の優先順位（MUST、変更不可）:

```text
1. correctness
2. reproducibility
3. usability
4. simplicity
5. extensibility
6. performance
7. additional features
```

performance のために correctness を犠牲にしてはならない。feature 追加のために public API を複雑化してはならない。既存 model との後方互換性を安易に破壊してはならない。

## 1.2 設計原則（変更不可）

### 1.2.1 ユーザー可視語彙

公開 API・引数名・error message・print 出力・GUI で使ってよい語彙:

```text
model compartment species state parameter reaction equation rule event observable dose variant
simulate fit sensitivity population nca validate plot result
```

公開面に出してはならない語（MUST NOT）:

```text
IR AST compiler pass runtime backend registry lowering bytecode execution graph tape
```

例外: `simulate(backend = )` の引数名と値（`"qspforge"`, `"rxode2"`, `"mrgsolve"`）は v0.1 §43 で公開が要求されているため許可する。`solver` の値（`"cvode_bdf"` 等）も同様。

error message は内部の処理段階名ではなく、ユーザーが書いた component 名・式・unit を示す（例: `Reaction 'bind': rate has unit mg/L/h but concentration/time in compartment 'central' requires nmol/L/h`）。

### 1.2.2 model class は 1 種類

ユーザーに見える model class は `qsp_model` のみ（MUST）。compile 済み表現等は内部 object であり、R 側の class 名を持たない external pointer として扱い、ユーザーに返さない。

### 1.2.3 簡単な表面 + 厳密な内部

ユーザーは compiler、solver object、backend object、configuration object、execution graph を明示的に作成しない（MUST）。内部では parse → validate → unit check → normalize → optimize → solve → diagnostics → provenance を自動実行し、何を行ったかは result の `diagnostics` / `provenance` から確認できる（MUST）。

## 1.3 公開 API（完全な一覧）

以下が v1.0 で export される関数・method の**全て**である。これ以外を export してはならない（MUST NOT）。追加は本書改訂を要する。

### 1.3.1 Model construction

```r
qsp_model(name, time_unit, description = NULL)

add_compartment(model, id, volume, unit, label = NULL)
add_species(model, id, compartment, initial, unit,
            initial_type = "concentration", label = NULL,
            nonnegative = TRUE, boundary = FALSE)
add_state(model, id, initial, unit, nonnegative = FALSE, label = NULL)
add_parameter(model, id, value, unit, label = NULL)
add_reaction(model, id, reaction, rate = NULL,
             forward_rate = NULL, reverse_rate = NULL,
             rate_basis = "concentration", label = NULL)
add_ode(model, target, rhs, basis = NULL)
add_rule(model, type, target, expression)
add_event(model, id, trigger, assignments, delay = 0, priority = 0)
add_observable(model, id, expression, unit, label = NULL)
```

### 1.3.2 Scenario objects

```r
dose(target, amount, unit, time = 0, interval = NULL, n = 1,
     rate = NULL, duration = NULL, lag = 0, bioavailability = 1)
variant(parameters = NULL, initials = NULL, compartments = NULL)
```

### 1.3.3 Analysis

```r
simulate(object, nsim = NULL, seed = 1, ...)   # stats::simulate generic
## method for qsp_model:
simulate(model, times = NULL, end = NULL, step = NULL, dose = NULL,
         variant = NULL, outputs = NULL, solver = "auto",
         rtol = 1e-8, atol = 1e-10, seed = 1, cores = 1,
         backend = "qspforge", nsim = NULL)
## method for qsp_population: 同じ引数（variant を除く。§4.6.4）

fit(object, ...)                                 # generics::fit generic
## method for qsp_model:
fit(model, data, parameters, dose = NULL, variant = NULL,
    method = "least_squares", bounds = NULL, error_model = "additive",
    random = NULL, control = list())

sensitivity(model, parameters, outputs, times, method = "local",
            scale = "absolute", dose = NULL, variant = NULL,
            bounds = NULL, seed = 1, control = list())

population(model, n = NULL, parameters, correlations = NULL, seed = 1)

nca(data, dose, route)

validate(model)
```

### 1.3.4 I/O と GUI

```r
read_model(path, format = "qsp_json")
write_model(model, path, format = "qsp_json", overwrite = FALSE)
qspforge_studio(model = NULL)
```

### 1.3.5 S3 methods

| class | print | summary | plot | as.data.frame | その他 |
|---|---|---|---|---|---|
| `qsp_model` | ✓ | ✓ | ✓（reaction network 図） | ✓（component 一覧 long table） | `simulate`, `fit` |
| `qsp_dose` | ✓ | – | – | ✓（展開済み投与 schedule） | – |
| `qsp_variant` | ✓ | – | – | ✓ | – |
| `qsp_result` | ✓ | ✓ | ✓ | ✓（wide） | – |
| `qsp_fit` | ✓ | ✓ | ✓（obs vs pred / 残差） | ✓（estimates 表） | `coef`, `vcov`, `residuals`, `fitted`, `logLik`（ML のみ）, `AIC`/`BIC`（ML のみ） |
| `qsp_sensitivity` | ✓ | ✓ | ✓ | ✓（long） | – |
| `qsp_population` | ✓ | ✓ | ✓（parameter 分布） | ✓（subject × parameter） | `simulate`, `[`（subject 抽出） |
| `qsp_nca` | ✓ | ✓ | – | ✓ | – |

`summary()` は class `summary.<class>` の object を返し、`print.summary.<class>` を持つ。

## 1.4 Generic 衝突の扱い

**D-001**: `simulate` は base R `stats::simulate(object, nsim = NULL, seed = NULL, ...)` の S3 method として実装する（新規 generic を定義して `stats::simulate` を mask してはならない）。`fit` は `generics::fit` を import して S3 method を定義し、`generics::fit` を re-export する。これにより `library(tidymodels)` 等と同時 attach しても dispatch が壊れない。

- `simulate.qsp_model` の `nsim` は stochastic solver 以外では `NULL` 以外を受けたら error（`qspforge_error`、message: `nsim is only used with stochastic solvers`）。stochastic solver でも v1.0 は `NULL` または `1` のみ許可（複数 realization は population を使う。§3.12.6）。
- `seed` の既定値は method 側で `1`（v0.1 §24）。

**D-002**: `validate` は qspforge が定義する S3 generic（`validate.qsp_model` のみ実装）。`shiny::validate` と名前が同じため、package 内部（Studio を含む）からは必ず `qspforge::validate()` と修飾して呼ぶ（MUST）。

## 1.5 UX 受入基準

以下（v0.1 §58）が修正なしで動作すること（MUST、reference test 化する）。

```r
library(qspforge)

model <- qsp_model("PK model", time_unit = "h")

model <- model |>
  add_compartment("central", volume = 3, unit = "L") |>
  add_species("Drug", compartment = "central", initial = 0, unit = "mg/L") |>
  add_parameter("CL", value = 5, unit = "L/h") |>
  add_ode(target = "Drug", rhs = "-CL / central * Drug", basis = "concentration")

regimen <- dose(target = "Drug", amount = 100, unit = "mg",
                time = 0, interval = 24, n = 7)

result <- simulate(model, dose = regimen, end = 168, step = 0.1)
plot(result)
```

unit 検査: `CL / central * Drug` = (L/h)/(L)·(mg/L) = mg/L/h、target `Drug` の concentration unit / model time unit = mg/L/h → 一致。dose unit `mg` と species amount unit（mg/L × L = mg）一致。
