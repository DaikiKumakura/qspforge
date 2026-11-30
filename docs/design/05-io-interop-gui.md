# 05. I/O, Interoperability, Plot, GUI

## 5.1 Native model format（.qsp.json）

### 5.1.1 API（D-150）

```r
write_model(model, path, format = "qsp_json", overwrite = FALSE)
read_model(path, format = "qsp_json")
```

- `format ∈ {"qsp_json","sbml"}`。拡張子から format を推測しない。`format = "qsp_json"` で path が `.qsp.json` で終わらなければ `qspforge_io_error`。`"sbml"` は `.xml` / `.sbml`。
- `write_model` は保存前に `validate()` を実行する（不正な model は保存しない）。既存ファイルがあり `overwrite = FALSE` なら error。書込みは一時ファイル → rename で原子的に行う。
- encoding は UTF-8 のみ。BOM 付き・不正 UTF-8 は読込 error。
- RDS を canonical format として使わない（MUST NOT）。

### 5.1.2 JSON 構造（schema 1.0）

`inst/schema/qsp-model-1.0.schema.json`（JSON Schema 2020-12）として配布する。概要:

```json
{
  "schema_version": "1.0",
  "name": "PK model",
  "description": null,
  "time_unit": "h",
  "compartments": { "central": { "volume": 3, "unit": "L", "label": null } },
  "species": { "Drug": { "compartment": "central", "initial": 0, "unit": "mg/L",
                         "initial_type": "concentration", "nonnegative": true,
                         "boundary": false, "label": null } },
  "states": {},
  "parameters": { "CL": { "value": 5, "unit": "L/h", "label": null } },
  "reactions": { "bind": { "reaction": "Drug + Target -> Complex",
                           "rate": "kon * Drug * Target", "forward_rate": null,
                           "reverse_rate": null, "rate_basis": "concentration",
                           "label": null } },
  "odes": { "Drug": { "rhs": "-CL / central * Drug", "basis": "concentration" } },
  "rules": { "X": { "type": "assignment", "target": "X", "expression": "..." } },
  "events": { "e1": { "trigger": "...", "assignments": { "k": "0" }, "delay": 0,
                      "priority": 0, "trigger_initial_value": false,
                      "persistent": true, "use_values_from_trigger_time": true } },
  "observables": { "RO": { "expression": "...", "unit": "1", "label": null } },
  "metadata": {}
}
```

- 全 field を省略せず出力する（NULL は `null`）。読込時: 未知 key・欠落 key・重複 key・型不一致は `qspforge_io_error`（どの path で失敗したかを `$component` に JSON Pointer で示す）。
- expression・unit 文字列はユーザー入力のまま保存する（正規化しない）。
- `rules` の key は対象変数の ID、`target` は書かれたとおりの target（`X` または `amount(X)`）。
- 数値は有限のみ（NaN/Inf は JSON に存在しえないので model 側で禁止済み）。
- dose・variant は model に含めない。

### 5.1.3 schema migration

- `schema_version` が reader より新しい（例: 1.1 を 1.0 の reader で読む）→ error（"upgrade qspforge"）。
- 古い場合は内部 migration 関数を順に適用し、`metadata` ではなく result 側（read 時の `attr(model, "migrated_from")`）に記録する。1.x 系の既存 file を読めなくする変更は禁止（MUST NOT）。

## 5.2 Canonical JSON と model hash（D-151, D-152）

> **2026-11-30 改訂:** model content hash は**廃止**（利用者に返さない）。JCS の key 順・数値表現による決定的な保存形式（D-152）と byte 一致は維持する。README §0.0 参照。

- canonical 形式は **RFC 8785 JSON Canonicalization Scheme (JCS)**: key を UTF-16 code unit 順に sort、空白なし、数値は ECMAScript `Number.prototype.toString` 規則（最短往復表現）、文字列は JCS の escape 規則。
- **model content hash** = SHA-256(UTF-8 bytes of JCS(model document から `metadata` key を除いたもの))、小文字 hex 64 文字。
- expression の空白差・unit 表記差（`mm3` / `mm^3`）は hash を変える（内容 hash であり物理的同値性の hash ではない）。
- 保存ファイルは JCS と同じ key 順・数値表現で、2-space indent・LF 改行・末尾改行 1 つの決定的 pretty 形式とする（D-152）。`write → read → write` は byte 一致（MUST、test 化）。
- component の R 側 list 順序は read 後に id の sort 順となる。print 等の表示順も sort 順。
- 数値の最短往復表現は C++ で `%.{d}e` を d = 1..17 で試し `strtod` で一致した最小 d を採用し、ECMAScript の指数表記規則（1e21 以上・1e-6 未満で指数形式）に整形する。RFC 8785 Appendix の test vector で検証する。

## 5.3 SBML（Milestone 2）

> **2026-11-30 改訂:** **同梱をやめた**。`format = "sbml"` は `qspforge_backend_error`。実装は branch `wip-sbml-libsbml` に退避。本節は履歴として残す。README §0.0 参照。

### 5.3.1 API と backend library

```r
read_model("model.xml", format = "sbml")
write_model(model, "model.xml", format = "sbml")
```

- SBML Level 3 Version 2 Core を最低サポート。L2 / L3V1 は libSBML の変換機能で L3V2 に変換してから取込む（変換失敗は error）。
- XML parser を自作しない（MUST NOT）。libSBML を使用（組み込み方式は Q-02、暫定: `src/vendor/libsbml` 静的リンク + expat）。
- SBML file 内の annotation・notes に含まれるいかなる code も実行しない。

### 5.3.2 取込写像（D-160）

| SBML | qspforge |
|---|---|
| compartment（spatialDimensions = 3） | compartment。3 以外は error |
| species, `hasOnlySubstanceUnits = false` | species（initialConcentration → `initial_type = "concentration"`、initialAmount → `"amount"`） |
| species, `hasOnlySubstanceUnits = true` | species。全 expression 中の当該 symbol を `amount(X)` に書き換える |
| `boundaryCondition` | `boundary` |
| `constant = true` species | boundary species かつ rule/event target でないことを検査 |
| parameter | parameter（`constant = false` は rule/event target であること） |
| reaction + kineticLaw | reaction、`rate_basis = "amount"`（SBML kinetic law は extent/time）。reversible flag は無視せず、kinetic law を単一 rate として扱い `->` で表現し、`reversible = true` は取込 report（`attr(model, "import_report")`、data.frame: element, id, action, reason）に記録 |
| local parameter | `<reactionId>_<paramId>` に改名して global parameter 化。衝突時は error |
| rateRule / assignmentRule / algebraicRule | `add_ode`（species は basis = amount / concentration を hasOnlySubstanceUnits で決定）/ assignment / algebraic（代数変数は SBML から一意に決まる場合のみ。決まらなければ error） |
| initialAssignment | initial rule |
| event | event（trigger initialValue / persistent / useValuesFromTriggerTime を保持） |
| unitDefinition | §2.10 の unit 文字列に変換。表現できない unit（offset, 非整数指数等）は error |
| 単位欠落 | Q-03（暫定: `qspforge_unit_error`） |
| `delay()`, `rateOf`, fast reaction, csymbol avogadro, function definition | function definition は inline 展開。他は v1.0 非対応 error |

reversible reaction が `->` と単一 rate になる点は、SBML の kinetic law が正味速度で表されるため（意味は等価）。

### 5.3.3 書出し

- species は `hasOnlySubstanceUnits = false`、`amount(X)` は `X * compartment` に書き換え。
- qspforge reaction（concentration basis）は kinetic law = `rate * compartment`。
- `<->` reaction は kinetic law = `(forward_rate − reverse_rate) * V`、`reversible = true`。
- 全 unit を unitDefinition として出力。
- 書出し → 取込 の round trip で simulation 結果が相対誤差 1e-10 以内（hash 一致は要求しない）。

### 5.3.4 SBML Test Suite

公式 SBML Test Suite（semantic, stochastic, syntactic）を CI で実行する。test suite は network から取得せず、version 固定の archive を `tests/sbml-test-suite/`（`.Rbuildignore` 対象）に置き、hash を記録する。合格・非対応（理由付き）・失敗を case ごとに `outputs/sbml-conformance.csv` に出力し、失敗 0 を release 条件とする（非対応 case は理由タグが必須）。

## 5.4 Open science formats（v1.1）

SED-ML、PEtab、OMEX/COMBINE archive は v1.1。native format を置換しない。v1.0 では設計上の受け皿として、provenance の構造を SED-ML の simulation setup（UniformTimeCourse、algorithm KiSAO ID）に写像可能に保つ（solver 名に KiSAO ID を併記: CVODE = KISAO_0000019, IDA = KISAO_0000283, SSA direct = KISAO_0000029, tau-leaping = KISAO_0000039）。

## 5.5 Optional backends

### 5.5.1 方針

- `rxode2`（GPL-3）、`mrgsolve`（GPL-2+）、`nlmixr2`、`PKNCA`（AGPL-3）は Suggests。source を vendor しない（MUST NOT）。
- 未インストールで要求された場合は `qspforge_backend_error`（install 方法を示し、自動 install しない）。
- `simulate(backend = "rxode2" | "mrgsolve")` では `solver = "auto"` 以外は error。`rtol`, `atol` は backend に渡す。

### 5.5.2 変換器

qsp_model → 正規化済み ODE 系（全 species を amount state とし、reaction・ODE・dynamic volume を展開済み）→ backend 構文文字列。

対応表:

| 要素 | rxode2 | mrgsolve |
|---|---|---|
| ODE / reaction / assignment rule | ✓ | ✓ |
| bolus / infusion / lag / F | ✓（event table） | ✓（data set） |
| 時刻 trigger event | ✗ → error | ✗ → error |
| 状態依存 event | ✗ → error | ✗ → error |
| algebraic rule | ✗ → error | ✗ → error |
| stochastic | ✗ → error | ✗ → error |
| nonnegative 補正 | backend 側に無いため、負値検出時は結果を返さず error | 同左 |

- backend の結果は `qsp_result` に変換し、provenance に backend 名と version を記録。diagnostics の solver stats は取得可能な範囲で記録し、取得不能項目は `NA` と明記。
- cross-backend validation は §7.6。

## 5.6 Plot（D-170）

base graphics（`graphics`, `grDevices`）で実装し ggplot2 に依存しない。

- `plot.qsp_result(x, outputs = NULL, log = "", ...)`: output ごとに 1 panel、x 軸 `time [<time unit>]`、y 軸 `<output> [<unit>]`、title に model 名、population は subject を線で重ねる（n > 50 なら 5/50/95 percentile 帯）、n を凡例に表示。
- `plot.qsp_fit`: 観測 vs 予測（点 + 予測線）、残差 vs 時間、残差 vs 予測の 3 panel。
- `plot.qsp_sensitivity`: local は time 系列、global は index の棒（CI 付き）。
- `plot.qsp_population`: parameter ごとの histogram。
- `plot.qsp_model`: reaction network（species = node、reaction = edge）を base graphics で描画（circle layout、決定的）。
- 色は Okabe–Ito palette。`...` は未知引数を error にする（黙殺しない）。

## 5.7 QSPForge Studio（Milestone 5、D-180）

> **2026-11-30 改訂:** 範囲外または後回し。README §0.0 参照。

- `qspforge_studio(model = NULL)`。shiny, DT, visNetwork は Suggests。未インストールなら `qspforge_backend_error`。
- tab は `Model`, `Simulate`, `Fit`, `Sensitivity`, `Population`, `Results` のみ。内部技術用語を表示しない。
- Model tab: Compartments / Species / States / Parameters / Reactions / Equations / Rules / Events / Observables / Doses / Variants の table editor と reaction network 図（visNetwork）。
- 状態は `shiny::reactiveVal` に保持した単一の `qsp_model`（+ dose list, variant list）のみ。GUI 独自の model 表現を保持しない（MUST NOT）。編集は package 内部の component 置換・削除関数（非 export、Q-04）を通して qsp_model に反映し、編集ごとに `qspforge::validate()` を実行して issue を表示。
- 解析 tab は公開 API（simulate / fit / sensitivity / population）を呼ぶだけ。結果は Results tab に一覧化し、`.qsp.json`・CSV・R script（GUI 操作を再現する公開 API 呼び出し列）として保存できる。
- test は shinytest2（Suggests）。
