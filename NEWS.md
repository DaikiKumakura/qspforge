# qspforge 0.0.0.9000

## Milestone 0: package foundation

* Package skeleton (R >= 4.4.0, C++17, cpp11 bindings), Apache-2.0 licence.
* Bundled SUNDIALS 7.9.0 (CVODES, IDAS, KINSOL and required support modules),
  compiled directly without CMake.
* Error condition classes: `qspforge_error` and the specific
  `qspforge_validation_error`, `qspforge_unit_error`,
  `qspforge_expression_error`, `qspforge_solver_error`,
  `qspforge_event_error`, `qspforge_backend_error`, `qspforge_io_error`.
* Model schema version `"1.0"`, independent of the package version.
