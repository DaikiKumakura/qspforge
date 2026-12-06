# qspforge 0.0.0.9000

## NONMEM-style data and covariates (2026-12-06)

* `nonmem_data()` reads a NONMEM-style event table (ID, TIME, EVID, AMT,
  RATE, CMT, DV, MDV, II, ADDL, LLOQ; names matched case-insensitively) into
  per-subject doses, long-format observations and per-subject covariates.
  Steady-state doses, resets (EVID 3/4), modelled rates (RATE -1/-2) and
  time-varying covariates are errors.
* `fit()` gains `covariates` (fixed per-subject parameter values) and
  accepts a `nonmem_data()` object as `data`.
* `population()` with a data frame takes subject IDs from an optional `id`
  column, so per-subject doses from `nonmem_data()` match by ID.

## Sensitivity and parameter estimation (2026-12-03)

* `sensitivity()` computes local sensitivities of outputs to parameters by
  forward sensitivity analysis (accurate to the solver tolerance, no
  finite-difference step). Models with events or algebraic rules are not
  supported yet.
* `fit()` (re-exported from generics) estimates parameters by least squares
  or maximum likelihood (additive, proportional, combined and lognormal
  error models) with the analytical gradient, for one or several subjects,
  with bounds, standard errors and 95% Wald limits. Rows below the lower
  limit of quantification (`lloq`) are handled by the M3 likelihood, and
  the `unit` column converts values to the output's unit. Population
  methods are not available yet.
* `sensitivity()` also offers the global methods `"sobol"` (first-order and
  total indices with bootstrap limits), `"morris"` (mu, mu* and sigma) and
  `"mpgsa"` (Kolmogorov-Smirnov statistics of accepted and rejected
  samples), with counter-based random streams independent of `cores`.

## Populations and ready-made models (2026-12-03)

* `population()` creates a virtual population from distributions
  (`pop_fixed()`, `pop_normal()`, `pop_lognormal()`, `pop_uniform()`,
  `pop_truncated_normal()`, optional Gaussian-copula correlations) or from a
  data frame of parameter values. `simulate()` runs a population natively
  and in parallel; results do not depend on `cores`, and each subject keeps
  its random stream when a population is subset with `[`.
* `as.data.frame(result, format = "long")` returns time, output, value and
  unit (and subject for populations).
* `pk_model()` builds one-, two- and three-compartment PK models (IV or
  first-order absorption, linear or Michaelis-Menten elimination);
  `tmdd_model()` builds a target-mediated disposition model;
  `indirect_response_model()` adds an indirect response (types 1 to 4) to a
  PK model.

## Faster Adams solver (2026-12-01)

* `solver = "cvode_adams"` now uses Newton iteration with the analytic
  Jacobian instead of fixed-point iteration. On the TMDD population benchmark
  at the default `rtol = 1e-8` it needs fewer steps and right-hand-side
  evaluations than BDF (372 and 457 against 592 and 661 per subject) and was
  about 10% faster; at `rtol = 1e-6` it was slower than BDF. `"auto"` still
  selects BDF.

## Unit rule for numbers (2026-12-01)

* A number written in an expression now takes the unit of the quantity it is
  added to, subtracted from or compared with (`Drug > 10`, `time >= 2`,
  `1 + 0.1 * X`), and an expression made only of numbers takes the unit of its
  target. Numbers inside `*`, `/` and `^` stay dimensionless. Two quantities
  with different dimensions (`mg + h`) are still an error.

## Milestone 2 (in progress): stochastic simulation

* `simulate()` accepts `solver = "ssa"` (Gillespie direct method),
  `"tau_explicit"` and `"tau_implicit"` (tau-leaping; implicit steps solved
  with KINSOL). Random numbers come from a counter-based Philox4x32-10 stream
  keyed by `(seed, subject, purpose)`, so results are reproducible.
* Stochastic runs support bolus doses and events; models must be free of
  ODEs and algebraic rules and count reacting species in `item`.
* Reference model R14 (birth-death) with a statistical test against the
  theoretical Poisson distribution.

## Milestone 1: deterministic modeling core

* Model construction: `qsp_model()`, `add_compartment()`, `add_species()`,
  `add_state()`, `add_parameter()`, `add_reaction()`, `add_ode()`,
  `add_rule()`, `add_event()`, `add_observable()`; `print()`, `summary()`,
  `as.data.frame()` and a reaction-network `plot()`.
* Always-on dimensional analysis with exact unit conversion factors.
* Expression language with its own parser, type and unit checker, exact
  optimisation (constant folding, common subexpressions) and symbolic
  derivatives for analytic Jacobians.
* `dose()` (bolus, infusion, repeated, lag, bioavailability) and `variant()`.
* `validate()` reporting all issues of a stage at once.
* `simulate()` with CVODES (BDF/Adams) and IDAS: events with priorities,
  delays and cascades, initial/assignment/algebraic rules, dynamic
  compartments, nonnegative corrections and diagnostics.
* Canonical `.qsp.json` model files (`write_model()`, `read_model()`) and a
  SHA-256 model content hash.
* Reference models R01-R13, R15, R16 in `inst/examples` with analytic or
  independently computed reference solutions.
* Vignettes: getting started, model building, units, dosing and events,
  reproducibility.

## Milestone 0: package foundation

* Package skeleton (R >= 4.4.0, C++17, cpp11 bindings), Apache-2.0 licence.
* Bundled SUNDIALS 7.9.0 (CVODES, IDAS, KINSOL and required support modules),
  compiled directly without CMake.
* Error condition classes: `qspforge_error` and the specific
  `qspforge_validation_error`, `qspforge_unit_error`,
  `qspforge_expression_error`, `qspforge_solver_error`,
  `qspforge_event_error`, `qspforge_backend_error`, `qspforge_io_error`.
* Model schema version `"1.0"`, independent of the package version.
