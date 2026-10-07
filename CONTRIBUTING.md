# Contributing to qspforge

## Specification first

`docs/design/` is the normative specification. Behaviour that is not defined
there must not be implemented by guessing. If a change requires new or
different behaviour, revise the specification first, then change the code.
Work items are tracked in `docs/tasks.md`; milestones are completed strictly in
order.

## Authorship and attribution

- Only human contributors are listed in `DESCRIPTION` (`Authors@R`),
  `inst/COPYRIGHTS`, `CITATION`, and release notes.
- AI assistants must never be listed as author, contributor, or copyright
  holder.
- Commit messages and pull request descriptions must not contain
  `Co-Authored-By` or similar attribution trailers for AI assistants.

## Coding standard

### R

- tidyverse style, `<-`, native pipe `|>`, `TRUE`/`FALSE`, `seq_len()` /
  `seq_along()`.
- Format with [air](https://posit-dev.github.io/air/) (`air format .`).
- Every exported function is documented with roxygen2.
- Errors are raised only through the constructors in `R/conditions.R`; never
  call `stop()` with a bare string from package code.
- Never use `eval(parse())`, `source()`, or automatic package installation.

### C++

- C++17, formatted with `clang-format` (`.clang-format` in the repository).
- Compiles without warnings under `-Wall -Wextra -pedantic`.
- Exceptions only from the `qspforge::Error` hierarchy (`src/errors.h`);
  they are translated to R conditions at the binding boundary.
- No raw `new`/`delete`; manage SUNDIALS objects with RAII wrappers.
- No calls into the R API from worker threads or from inside solver loops.

## Vendored code

- SUNDIALS is vendored in `src/vendor/sundials/` at a fixed version (see
  `src/vendor/sundials/VERSION`). Do not edit vendored files; update only with
  `tools/update-sundials.R` and re-run all reference tests.
- GPL/AGPL code must never be copied into this repository.

## Build and test

Native routines are registered by hand in `src/init.cpp` (no code
generation). `devtools::load_all()` / `devtools::test()` call
`cpp11::cpp_register()`, which needs the `decor` package installed; it finds
no `[[cpp11::register]]` attributes and generates nothing. Without `decor`,
use the installed-package workflow:

```sh
R CMD build --no-manual .
R CMD check --no-manual qspforge_*.tar.gz
```

After adding or removing a `.c`/`.cpp` file under `src/`, run
`Rscript tools/gen-makevars.R`. After adding a native entry point, register it
in `src/init.cpp`.
