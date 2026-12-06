# qspforge

**Quantitative Systems Pharmacology modeling and simulation in R.**

> [!WARNING]
> Early development (milestone M1, deterministic modeling core). Model building, unit checking, validation,
> deterministic simulation and model files are available. Fitting, sensitivity analysis, population simulation,
> SBML and the GUI are planned (see [`docs/tasks.md`](docs/tasks.md)).

qspforge aims to provide a single, open environment for QSP, PBPK and PK/PD work (model building, deterministic and
stochastic simulation, parameter estimation, sensitivity analysis, population simulation and model exchange) with
unit checking, without a proprietary commercial licence.

## Installation

Development version from GitHub only (not on CRAN, R-universe or Zenodo yet). Building from source needs a C/C++17
toolchain (Rtools on Windows, Xcode command line tools on macOS).

```r
# install.packages("remotes")
remotes::install_github("DaikiKumakura/qspforge")
```

## Documentation

- Vignettes: `vignettes/` (getting started, model building, units, dosing and events)
- Specification (normative): [`docs/design/`](docs/design/README.md)
- Task list and milestones: [`docs/tasks.md`](docs/tasks.md)
- Contribution rules: [`CONTRIBUTING.md`](CONTRIBUTING.md)
- Bundled SUNDIALS and build-file maintenance: [README-GUIDE.md](README-GUIDE.md)

## License

Apache License 2.0. qspforge bundles [SUNDIALS](https://github.com/LLNL/sundials) 7.9.0 (BSD 3-Clause), unmodified,
in `src/vendor/sundials/`; see `inst/COPYRIGHTS` for bundled third-party code.
