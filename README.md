# qspforge

Quantitative Systems Pharmacology modeling and simulation in R.

> **Status: early development (milestone M1, deterministic modeling core).**
> Model building, unit checking, validation, deterministic simulation and
> model files are available. Fitting, sensitivity analysis, population
> simulation, SBML and the GUI are planned (see `docs/tasks.md`).

qspforge aims to provide a single, open environment for QSP, PBPK and PK/PD
work — model building, deterministic and stochastic simulation, parameter
estimation, sensitivity analysis, population simulation and model exchange —
with explicit unit checking and full calculation provenance. It is open-source
software that does not require a proprietary commercial licence.

## Documentation for developers

- Specification: [`docs/design/`](docs/design/README.md) (normative)
- Task list and milestones: [`docs/tasks.md`](docs/tasks.md)
- Contribution rules: [`CONTRIBUTING.md`](CONTRIBUTING.md)

## Installation (development version)

qspforge is distributed through GitHub and r-universe (not CRAN). Building from
source needs a C/C++17 toolchain (Rtools on Windows, Xcode command line tools
on macOS).

```r
# install.packages("remotes")
remotes::install_github("DaikiKumakura/qspforge")
```

## Bundled numerical library

qspforge includes [SUNDIALS](https://github.com/LLNL/sundials) 7.9.0
(BSD 3-Clause) in `src/vendor/sundials/`. The vendored copy is unmodified and
pinned; see `src/vendor/sundials/VERSION`. To update it:

1. Revise the specification (`docs/design/README.md`, Q-09 / D-194 / D-195).
2. Download the official release tarball from
   <https://github.com/LLNL/sundials/releases>.
3. Update `sundials_version` and `expected_sha256` in
   `tools/update-sundials.R`, then run, from the package root:

   ```sh
   Rscript tools/update-sundials.R path/to/sundials-X.Y.Z.tar.gz
   ```

4. Update `src/sundials-config/sundials/sundials_config.h` if the release
   changes its configuration template.
5. Re-run the full test suite, including all reference tests.

After adding or removing any `.c`/`.cpp` file under `src/`, regenerate the
build file list with `Rscript tools/gen-makevars.R`.

## License

Apache License 2.0. See `inst/COPYRIGHTS` for bundled third-party code.
