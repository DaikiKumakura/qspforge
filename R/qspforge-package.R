#' qspforge: Quantitative Systems Pharmacology Modeling and Simulation
#'
#' An open computational environment for QSP, PBPK and PK/PD modeling with a
#' single model object, explicit dimensional analysis, deterministic and
#' stochastic simulation built on SUNDIALS, parameter estimation, sensitivity
#' analysis, population simulation and full calculation provenance.
#'
#' @keywords internal
#' @useDynLib qspforge, .registration = TRUE
"_PACKAGE"

# Model schema version written by this package (spec 05 §5.1, 07 §7.9).
# Independent of the package version.
qsp_schema_version <- "1.0"
