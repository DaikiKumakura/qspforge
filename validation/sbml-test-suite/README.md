# SBML semantic test suite

`run.R` runs the [SBML Test Suite](https://github.com/sbmlteam/sbml-test-suite)
3.5.0 semantic cases (`semantic_tests_v3.5.0.zip`, SHA-256
`523bed258b384f761da211c233c5b4a7f28cd6cc2197ff709c6e253a6eacea77`) through
`read_model(format = "sbml")` and `simulate()`, and compares every value with
the suite's tolerance (`|sim - expected| <= absolute + relative * |expected|`).
`results.csv` holds one row per case.

Result (2026-12-07, Windows, R 4.5.3, 1823 cases):

| Status | Cases | Meaning |
|---|---:|---|
| pass | 848 | all values within tolerance |
| unsupported | 924 | qspforge stops with a reason; it never simulates these silently |
| skipped | 50 | no numeric results, or events executed in random order |
| fail | 1 | 00978, see below |

The supported cases fail in one case: 00978, where one event is triggered
several times at the same instant while it waits for higher-priority
events. SBML runs it once per trigger; qspforge runs it once.

Unsupported constructs (cases): variable, non-positive or `stoichiometryMath`
stoichiometry (184), compartments that are not volumes (164), SBML packages
such as `comp` (125), algebraic rules (96), conversion factors (81), other
MathML such as trigonometric functions (55), `rateOf` (50), varying
compartment volumes (38), `delay` (30), fast reactions (30), events with
non-constant delay or priority or same-priority conflicts (26), the
Avogadro symbol (15), other constructs (13), numbers used as booleans (8),
the IDs `TRUE`/`FALSE` (8), non-finite values (1).

Run:

```sh
Rscript run.R path/to/semantic results.csv          # all cases
Rscript run.R path/to/semantic part.csv 1 100       # a range
```
