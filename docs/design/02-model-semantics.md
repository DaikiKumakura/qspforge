# 02. Model Semantics

## 2.1 qsp_model object

`qsp_model(name, time_unit, description = NULL)` は class `c("qsp_model", "list")` の S3 object を返す。

| field | 型 | 規則 |
|---|---|---|
| `schema_version` | character(1) | 必須。初期値 `"1.0"` |
| `name` | character(1) | 必須、空文字不可 |
| `description` | character(1) or NULL | 任意 |
| `time_unit` | character(1) | 必須。時間次元の unit（§2.10）でなければ `qspforge_unit_error` |
| `compartments`, `species`, `states`, `parameters`, `reactions`, `events`, `observables` | named list（名前 = id） | 空 list で初期化 |
| `odes`, `rules` | named list（名前 = target） | 空 list で初期化 |
| `metadata` | named list | 自由記述。hash 対象外（§5.2） |

**D-003**: `add_*` は引数 model を変更せず、変更後の copy を返す（R の値 semantics）。add 時に行う検査は **局所検査**のみ: 引数の型・長さ、id 形式、id 重複、unit 文字列の構文、expression の構文。他 component への参照（未定義 symbol、unit 整合など）は追加順に依存しないよう `validate()` で行う。

## 2.2 Identifier

- 形式 `^[A-Za-z_][A-Za-z0-9_]*$`（MUST）。違反は `qspforge_validation_error`。
- 名前空間: compartments, species, states, parameters, reactions, events, observables の id は model 全体で一意（MUST）。
- 予約語（id に使用不可）: `time`, `pi`, および §2.11 の function 名（`exp`, `log`, ..., `amount`）、`TRUE`, `FALSE`。
- `label` は任意文字列、重複可、計算に影響しない。
- ODE と rule は target で識別する（**D-010**）。reaction は必須 `id` を持つ（C-01）。

## 2.3 Compartment

`add_compartment(model, id, volume, unit, label = NULL)`

- `volume`: 有限 numeric(1)、`> 0`（MUST）。
- `unit`: 長さ^3 次元（L, mL, uL, dL, m^3, cm^3, mm^3 等）。それ以外は `qspforge_unit_error`。
- expression 中の compartment id は volume を表す。
- **D-014 dynamic compartment**: compartment を `add_ode()`（`basis = NULL`）または assignment rule / event assignment の target にすると volume は時間変化する。それ以外は定数。volume が実行中に `<= 0` となったら `qspforge_solver_error`。event で volume を変更しても内部の species amount は保存される（concentration が変わる）。

## 2.4 Species

`add_species(model, id, compartment, initial, unit, initial_type = "concentration", label = NULL, nonnegative = TRUE, boundary = FALSE)`

- `initial_type ∈ {"concentration","amount"}`。それ以外は error。
- 内部 state は常に amount。
- **D-011 unit 規則**: `unit` は `initial` の unit である。
  - `initial_type = "amount"`: `unit` は amount 次元（質量 / 物質量 / item）。amount unit = `unit`、concentration unit = `unit / <compartment unit>`。
  - `initial_type = "concentration"`: `unit` は amount/体積 次元。concentration unit = `unit`、amount unit = `unit * <compartment unit>`（係数付きで簡約、例 nmol/L × mL = 1e-3 nmol）。
  - 初期 amount = concentration × volume(t=0)。
- 数式中の `X` は常に concentration、`amount(X)` は amount（MUST、変更不可）。
- **D-013 target 記法**: rule / event assignment / variant の target として `X` を書いた場合は concentration を設定、`amount(X)` は amount を設定する。variant `initials` は species の `initial_type`/`unit` で解釈する。
- **D-012 boundary**: `boundary = TRUE` の species は reaction に参加できるが reaction によって変化しない（rule・ODE・event・dose では変化しうる）。
- `nonnegative = TRUE` の扱いは §3.7。

## 2.5 Generic state

`add_state(model, id, initial, unit, nonnegative = FALSE, label = NULL)`。`unit` は任意次元（`"1"` 可、明示必須）。expression 中の id は state 値そのもの。reaction に参加できない（参加は validation error）。

## 2.6 Parameter

`add_parameter(model, id, value, unit, label = NULL)`。`value` は有限 numeric(1)。`unit` 必須（無次元も `"1"`）。未指定を無次元と推測しない。rule/event/ODE の target になっていない parameter は定数として扱い constant folding 対象。

## 2.7 Reaction

`add_reaction(model, id, reaction, rate = NULL, forward_rate = NULL, reverse_rate = NULL, rate_basis = "concentration", label = NULL)`

- 構文: `side ("->" | "<->") side`、`side := term ("+" term)* | 空`、`term := [coef] species_id`、`coef` は正の有限 numeric literal。`-> A`（生成）、`A ->`（消失）を許可。両辺空は error。同じ species の同一辺重複は error（係数で書く）。両辺に現れる species は正味 stoichiometry を用いる。
- 参加者は species のみ（state は error）。
- `->`: `rate` 必須、`forward_rate`/`reverse_rate` は NULL 必須。`<->`: `forward_rate`, `reverse_rate` 必須、`rate` は NULL 必須（v0.1 §15.1）。
- `rate_basis ∈ {"concentration","amount"}`。
  - `"concentration"`: 全参加者（boundary 含む）が同一 compartment c にあること。異なれば validation error（自動切替しない）。rate の unit は concentration/model time unit。species s の寄与 `dA_s/dt += ν_s · rate · V_c(t)`。
  - `"amount"`: rate の unit は amount/time。`dA_s/dt += ν_s · rate`。
- 1 reaction の全参加者の amount unit は同じ次元（質量同士、物質量同士、item 同士）でなければならない（分子量換算はしない）。同次元で scale が異なる場合は定数係数で換算。

## 2.8 Direct ODE

`add_ode(model, target, rhs, basis = NULL)`

- target が state / parameter / compartment: `basis` は NULL 必須。rhs unit = target unit / time unit。
- target が species: `basis ∈ {"concentration","amount"}` 必須。
  - amount: rhs unit = amount unit / time。
  - concentration: `dA/dt = V·dC/dt + C·dV/dt`。dV/dt は compartment の ODE rhs、または assignment rule 式の記号的時間微分（連鎖律）。dV/dt が当該 species の concentration-basis ODE に依存する循環は validation error。
- 同一 target に ODE と reaction / assignment rule / algebraic rule が重複すれば validation error。

## 2.9 Rules

`add_rule(model, type, target, expression)`、`type ∈ {"initial","assignment","algebraic"}`、**target は全 type 必須（D-030）**。

- initial: t=0 で一度評価。initial rule と assignment rule を合わせた依存グラフの topological 順で評価する（同時制約）。両種を通る循環も error。
- assignment: 常に成立。target は parameter / species / state / compartment。ODE・reaction・algebraic の target との重複は error。宣言済み初期値は使われず、`validate()` の notes に記録。循環は error。
- algebraic: `expression = 0` を target（代数変数）について解く。1 つでもあれば solver は IDA。target は ODE/reaction/assignment の target であってはならない。
- **D-031**: variant が initial rule の target を設定した場合は validation error（暗黙の上書きを作らない）。

## 2.10 Unit system（D-020, D-021）

> **2026-12-01 改訂（実装済み）:** D-022 の literal 規則を下記に改めた。変数同士の次元不一致は従来どおり error。厳格モード（OFF 切替を含む）は設けない。README §0.0 参照。

- dimensional analysis は常時有効。OFF option なし。
- 認識 unit: `kg g mg ug ng pg` / `mol mmol umol nmol pmol fmol` / `L dL mL uL` / `m cm mm` / `s min h day week` / `item` / `1`。大文字小文字区別。alias なし。
- 文法: `unit := term (("*"|"/") term)*`（左結合: `L/nmol/h` = L/(nmol·h)）、`term := symbol [("^" int) | digits] | "1" | "(" unit ")"`。`mm3` と `mm^3` は同義。affine unit（温度）は不可。
- `item` は独立次元（mol と換算しない）。質量と物質量は換算しない。
- 内部計算は各 quantity の宣言 unit で行い、換算は compile 時の定数係数として挿入する。
- 次元規則: `+ - < <= > >= min max piecewise の値` は同次元（scale 違いは換算）。`^` の指数は無次元定数（次元量の底の場合）。`exp log log10` の引数は無次元。`sqrt` は全次元指数が偶数。`floor ceiling` は無次元。`time` = model time unit、`pi` 無次元。
- **D-022 literal（2026-12-01 改訂）**: 数値だけでできた式（`10`、`-5`、`2 * 3` など。以下「数」）は、`+ - < <= > >= min max piecewise の値` で組み合わせる相手の量の unit で読む（換算係数は挿入しない）。`min`/`max`/`piecewise` では最初の数でない引数の unit を採る。数だけの組み合わせ（`2 + 3`）は無次元。式全体が数の場合は target unit（rule、event assignment、ODE 右辺、反応速度、observable のいずれも）とみなす。`*`、`/`、`^` の中の数は無次元のまま。`x * 0` のように量を含む式は数ではなく通常の次元を持つ。したがって `Drug > 10` は 10 mg/L（Drug の unit）との比較、`time >= 2` は 2 h、`1 + 0.1 * X` は X の unit を持つ。
- 無次元だが scale を持つ量（例 `mg/kg` = 1e-6）は、`exp`/`log`/`log10`/`floor`/`ceiling` の引数、および `^`/`pow` の底と指数に入る前に純粋な数（scale 1）へ換算する。

## 2.11 Expression language（D-023）

- R の `eval(parse())` 禁止。独自 parser（C++）。
- 優先順位（高→低）: `^`（右結合）> 単項 `- + !` > `* /` > `+ -` > 比較（非結合）> `&&` > `||`。`-x^2 = -(x^2)`。`^` の右辺は単項式を許す（`2^-1 = 2^(-1)`）。文法の正式定義は `src/expression/parser.h` の冒頭コメントと同一。
- 空白（space, tab）は式中で自由に使える（unit 文字列では不可）。
- 型: numeric と boolean。比較・論理演算の結果は boolean。boolean への算術、numeric への論理演算は `qspforge_expression_error`。
- literal: `[0-9]+(\.[0-9]*)?([eE][+-]?[0-9]+)?`（先頭 `.` 不可）。
- function: `exp log log10 sqrt abs floor ceiling`（1 引数）、`pow(a,b)`、`min/max`（2 引数以上）、`piecewise(v1, c1, v2, c2, ..., v_otherwise)`（otherwise 必須）、`amount(X)`（X は species id）。
- symbol 解決: compartment → volume、species → concentration、state → 値、parameter → 値、observable → observable（observable の式からのみ参照可。dynamics・rule・event からの参照は error、循環は error）。reaction / event id は参照不可。
- 評価結果が非有限なら `qspforge_solver_error`（時刻・component を含む）。判定は式全体の値に対して行い、`piecewise` の選ばれなかった分岐の中間値は対象外。
- `min`/`max` は引数のいずれかが NaN なら NaN を返す。

## 2.12 Event（D-040, D-041）

`add_event(model, id, trigger, assignments, delay = 0, priority = 0)`

- trigger は boolean 式。`==`、`!=` は使用禁止（root finding が定義できない）。
- false→true の瞬間に発火。`delay` は非負定数（model time unit）。assignment 値は trigger 時点で評価。
- assignments: named character（名前 = target、`amount(X)` 可）。同一 event 内の target 重複は error。全 assignment は同時適用。
- 静的衝突判定: 同 priority の 2 event が同じ target を持てば validation error（同時発火の可否は静的に判定できないため保守的に禁止）。
- priority は大きいほど先に実行。cascade は §3.5。
- SBML 由来属性 `trigger_initial_value`, `persistent`, `use_values_from_trigger_time` は JSON に保持（既定 FALSE/TRUE/TRUE）、`add_event` には公開しない。

## 2.13 Dose（D-050）

`dose(target, amount, unit, time = 0, interval = NULL, n = 1, rate = NULL, duration = NULL, lag = 0, bioavailability = 1)` → class `qsp_dose`。model とは分離。

- target は species id のみ（simulate 時に検査）。assignment rule / algebraic の target species への dose は error。
- `amount > 0`、`unit` は amount 次元（target の amount unit と同次元）。
- `time >= 0`、`lag >= 0`、`0 < bioavailability <= 1`、時刻量は全て model time unit の数値。
- `n` は総投与回数（整数 >= 1）。`n > 1` なら `interval > 0` 必須、`n = 1` で `interval` 指定は error。投与時刻 = `time + lag + (k-1)·interval`。
- bolus: `rate = NULL, duration = NULL`。amount × F を瞬時加算。
- infusion: `rate` か `duration` の一方のみ（両方は error）。`duration = amount/rate`、実効 rate = F × amount / duration。rate の unit は `unit` / model time unit。
- 重複する infusion は加算（`on_change` は削除、C-04）。
- 複数 regimen は `list(dose1, dose2)` で渡す。

## 2.14 Variant

`variant(parameters = NULL, initials = NULL, compartments = NULL)` → `qsp_variant`。named numeric。元 model を変更しない。未知 id は error。assignment / algebraic target への設定は error。複数 variant は左→右適用、同一値は最後を採用（provenance に適用履歴を記録）。

## 2.15 Observable

`add_observable(model, id, expression, unit, label = NULL)`。state ではなく dynamics に影響しない。式の unit と宣言 unit は同次元（scale 差は換算）。

## 2.16 Validation

`validate(model)`: 成功時は model を invisible で返す。失敗時は全 issue を収集して 1 つの `qspforge_validation_error` を投げる（`$issues` は data.frame: `class, component, component_id, message, suggestion`）。`simulate()`/`fit()`/`sensitivity()` は内部で必ず実行。

検査は 3 段階で行い、前段に issue があれば後段は実行しない（後段の issue が前段の誤りの二次的な結果になるのを防ぐ）:

1. 構造: component 間の参照（species の compartment、reaction 参加者、ODE/rule/event の target とその種別）、`basis` の要否、同一 target の複数方程式、event の静的衝突。
2. 式: 全 expression を native で一括検査（構文・symbol・型・unit）。
3. 依存: rule の循環（initial と assignment を合わせた依存グラフ）、observable の循環、dynamic volume のループ、algebraic 系の構造。

「reaction によって変化する species」は、boundary でなく、いずれかの reaction で正味の stoichiometry（生成 − 消費）が 0 でない species と定義する（触媒として両辺に同係数で現れるだけの species は含まない）。event は assignment / algebraic rule の target を代入できない。algebraic 系の構造検査は、各 algebraic rule とそれが（直接または assignment rule 経由で）依存する algebraic 変数との二部グラフに完全マッチングが存在することを要求し、さらに各 rule は自分の target に依存しなければならない。

最低限の検査: duplicate ID / invalid ID / unknown symbol / unit mismatch / invalid stoichiometry / missing compartment / non-positive volume / circular assignment rule / multiple equations for same target / invalid event / invalid dose target / invalid reversible reaction / undefined parameter / inconsistent initial condition / algebraic system inconsistency（代数変数数と algebraic rule 数の不一致、構造的特異）。

## 2.17 Error classes

全 condition は `c(<specific>, "qspforge_error", "error", "condition")`。specific: `qspforge_validation_error`, `qspforge_unit_error`, `qspforge_expression_error`, `qspforge_solver_error`, `qspforge_event_error`, `qspforge_backend_error`, `qspforge_io_error`。field: `message`, `component`, `component_id`, `suggestion`（validation は加えて `issues`）。
