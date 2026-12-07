# qspforge

**Quantitative Systems Pharmacology modeling and simulation in R.**

[![R-CMD-check](https://github.com/DaikiKumakura/qspforge/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/DaikiKumakura/qspforge/actions/workflows/R-CMD-check.yaml)

qspforge is an open environment for QSP, PBPK and PK/PD work in R, without a proprietary commercial licence. It
compiles models to native code and solves them with the bundled SUNDIALS solvers; besides base R it imports only generics and jsonlite.

> [!WARNING]
> Early development (0.0.0.9000). The API may still change. Feedback and issues are welcome.

## What it does

- **Models**: compartments, species, parameters, reactions, ODEs, rules and events, with unit checking;
  ready-made PK (1–3 compartments, first-order absorption, Michaelis–Menten), TMDD and indirect response models.
- **Simulation**: deterministic (CVODES/IDAS) and stochastic (SSA, tau-leaping); bolus, infusion and repeated doses.
- **Data**: NONMEM-style event tables (`nonmem_data()`: ID, TIME, EVID, AMT, RATE, CMT, DV, MDV, II, ADDL, LLOQ) with
  per-subject doses and covariates.
- **Estimation**: `fit()` by least squares or maximum likelihood (four error models, M3 for values below LLOQ,
  bounds, standard errors), with analytical gradients from forward sensitivities.
- **Sensitivity**: local (forward) and global (Sobol, Morris, MPGSA).
- **Populations**: virtual populations from distributions with correlations, or from a data set; parallel and
  reproducible regardless of the number of threads.
- **Exchange**: SBML Level 2/3 core import and Level 3 Version 2 export (`read_model()` / `write_model()` with
  `format = "sbml"`, needs xml2) and a readable JSON model file. On the SBML Test Suite 3.5.0, 848 cases pass,
  924 use constructs that qspforge refuses with a reason (never silently), and 1 fails; see
  [`validation/sbml-test-suite`](validation/sbml-test-suite).

Out of scope: population (mixed-effects) estimation; use nlmixr2, NONMEM or Monolix for that, with models
exchanged through SBML. Not available yet: steady-state dosing, time-varying covariates and a GUI. See
[`docs/tasks.md`](docs/tasks.md).

## Example

```r
library(qspforge)

model <- pk_model(compartments = 1, absorption = "first_order")
res <- simulate(model, dose = dose("depot", 100, "mg", interval = 12, n = 4),
                end = 48, step = 0.5, outputs = "Cc",
                variant = variant(parameters = c(CL = 5, V1 = 20, KA = 1)))
plot(res)

# From a NONMEM-style data set to estimates
d <- nonmem_data(nm, compartments = c("1" = "depot"), amount_unit = "mg",
                 observables = c("2" = "Cc"))
fit(model, d, parameters = c("CL", "V1", "KA"), method = "maximum_likelihood",
    error_model = "proportional")
```

## Installation

Development version from GitHub only (not on CRAN, R-universe or Zenodo yet). Building from source needs a C/C++17
toolchain (Rtools on Windows, Xcode command line tools on macOS).

```r
# install.packages("remotes")
remotes::install_github("DaikiKumakura/qspforge")
```

## Documentation

- Vignettes: `vignettes/` (getting started, model building, units, dosing and events; data, fitting, sensitivity
  and populations)
- Specification (normative): [`docs/design/`](docs/design/README.md)
- Task list and milestones: [`docs/tasks.md`](docs/tasks.md)
- Contribution rules: [`CONTRIBUTING.md`](CONTRIBUTING.md)
- Bundled SUNDIALS and build-file maintenance: [README-GUIDE.md](README-GUIDE.md)

## License

Apache License 2.0. qspforge bundles [SUNDIALS](https://github.com/LLNL/sundials) 7.9.0 (BSD 3-Clause) in
`src/vendor/sundials/`, with one recorded patch (`tools/sundials-patches/`); see `inst/COPYRIGHTS` for bundled third-party code.
