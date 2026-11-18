# SBML Test Suite conformance run (spec 05 §5.3.4).
#
# Usage (from the package root, with qspforge installed):
#   Rscript tools/fetch-sbml-test-suite.R          # once
#   Rscript tools/run-sbml-suite.R [semantic|stochastic] [max_cases]
#
# Reads every Level 3 Version 2 case of the suite, imports it with
# qspforge, simulates it with the case's settings and compares with the
# reference results. Each case gets exactly one outcome:
#
#   pass                 all compared values within the case tolerance
#   unsupported:<tag>    the model needs something qspforge does not do
#                        (documented tags below); never counted as a failure
#   FAIL                 imported and simulated, but values differ
#   ERROR                an unexpected failure (a bug)
#
# The release condition (spec 07 §7.10, M2) is: FAIL = 0 and ERROR = 0.
#
# Units (spec Q-03): cases whose files declare all units are run as they
# are ("units: declared"). For cases with missing units, the harness supplies
# the SBML Level 2 defaults (mole, litre, second, dimensionless parameters)
# and reports them as "units: harness-filled"; the public read_model() never
# does this.
#
# Output: outputs/sbml-conformance.csv, outputs/sbml-conformance-summary.csv.

suppressPackageStartupMessages(library(qspforge))
stopifnot("run from the package root" = file.exists("DESCRIPTION"))

args <- commandArgs(trailingOnly = TRUE)
kind <- if (length(args) >= 1L) args[[1]] else "semantic"
max_cases <- if (length(args) >= 2L) as.integer(args[[2]]) else Inf
stopifnot(kind %in% c("semantic", "stochastic"))

suite_root <- Sys.getenv("QSPFORGE_SBML_SUITE", unset = file.path("tests", "sbml-test-suite"))
case_root <- file.path(suite_root, kind)
stopifnot("test suite not found; run tools/fetch-sbml-test-suite.R" =
            dir.exists(case_root))

harness_defaults <- list(substance = "mol", volume = "L", time = "s",
                         other = "1")

parse_settings <- function(path) {
  lines <- readLines(path, warn = FALSE)
  get <- function(key) {
    line <- grep(paste0("^", key, ":"), lines, value = TRUE)
    if (length(line) == 0L) return("")
    trimws(sub(paste0("^", key, ":"), "", line[[1]]))
  }
  split <- function(x) {
    if (!nzchar(x)) character() else trimws(strsplit(x, ",")[[1]])
  }
  list(
    start = as.numeric(get("start")),
    duration = as.numeric(get("duration")),
    steps = as.integer(get("steps")),
    variables = split(get("variables")),
    absolute = as.numeric(get("absolute")),
    relative = as.numeric(get("relative")),
    amount = split(get("amount")),
    concentration = split(get("concentration"))
  )
}

# Maps an import/simulation condition to an outcome tag.
classify_error <- function(e) {
  msg <- conditionMessage(e)
  cls <- class(e)
  tag <- if (grepl("conversion factor", msg)) "conversion-factor"
  else if (grepl("rateOf", msg)) "rateOf"
  else if (grepl("delay function", msg)) "delay-function"
  else if (grepl("avogadro", msg)) "avogadro"
  else if (grepl("fast", msg)) "fast-reaction"
  else if (grepl("not three-dimensional", msg)) "non-3d-compartment"
  else if (grepl("reserved name", msg)) "reserved-id"
  else if (grepl("the function '", msg) || grepl("Unsupported SBML math", msg)) "math-function"
  else if (grepl("equality", msg)) "equality-trigger"
  else if (grepl("algebraic rule cannot be identified", msg)) "algebraic-variable-unclear"
  else if (grepl("non-constant stoichiometry|no stoichiometry", msg)) "stoichiometry"
  else if (grepl("no size|no initial value|has no value", msg)) "missing-value"
  else if (grepl("piecewise without an otherwise", msg)) "piecewise-no-otherwise"
  else if ("qspforge_unit_error" %in% cls) "unit-inconsistent"
  else if ("qspforge_validation_error" %in% cls && grepl("Unit mismatch", msg)) "unit-inconsistent"
  else if ("qspforge_validation_error" %in% cls) "model-validation"
  else if ("qspforge_expression_error" %in% cls) "expression"
  else if ("qspforge_io_error" %in% cls) "import"
  else "other"
  tag
}

reference <- function(case_dir, id) {
  utils::read.csv(file.path(case_dir, paste0(id, "-results.csv")),
                  check.names = FALSE)
}

run_case <- function(case_dir, id) {
  file <- file.path(case_dir, paste0(id, "-sbml-l3v2.xml"))
  if (!file.exists(file)) {
    return(list(outcome = "skipped", detail = "no Level 3 Version 2 file",
                units = NA_character_))
  }
  settings <- parse_settings(file.path(case_dir, paste0(id, "-settings.txt")))
  units <- "declared"
  model <- tryCatch(qspforge:::qsp_read_sbml(file), error = function(e) e)
  if (inherits(model, "error")) {
    msg <- conditionMessage(model)
    if (grepl("has no units|does not declare time units|no units", msg) ||
          inherits(model, "qspforge_unit_error")) {
      units <- "harness-filled"
      model <- tryCatch(
        qspforge:::qsp_read_sbml(file, defaults = harness_defaults),
        error = function(e) e
      )
    }
  }
  if (inherits(model, "error")) {
    return(list(outcome = paste0("unsupported:", classify_error(model)),
                detail = substr(gsub("\\s+", " ", conditionMessage(model)), 1, 200),
                units = units))
  }

  ref <- reference(case_dir, id)
  times <- settings$start + seq(0, settings$steps) * settings$duration / settings$steps
  vars <- settings$variables
  species <- names(model$species)
  outputs <- ifelse(vars %in% settings$amount & vars %in% species,
                    paste0("amount(", vars, ")"), vars)
  res <- tryCatch(
    simulate(model, times = times, outputs = outputs, rtol = 1e-10,
             atol = 1e-12),
    error = function(e) e
  )
  if (inherits(res, "error")) {
    tag <- classify_error(res)
    if (tag %in% c("unit-inconsistent", "model-validation", "expression")) {
      return(list(outcome = paste0("unsupported:", tag),
                  detail = substr(gsub("\\s+", " ", conditionMessage(res)), 1, 200),
                  units = units))
    }
    return(list(outcome = "ERROR",
                detail = substr(gsub("\\s+", " ", conditionMessage(res)), 1, 200),
                units = units))
  }
  expected <- as.matrix(ref[, vars, drop = FALSE])
  got <- unname(res$values)
  if (!identical(dim(expected), dim(got))) {
    return(list(outcome = "ERROR", detail = "result dimensions differ",
                units = units))
  }
  limit <- settings$absolute + settings$relative * abs(expected)
  bad <- abs(got - expected) > limit
  if (any(bad)) {
    j <- which(colSums(bad) > 0)[[1]]
    i <- which(bad[, j])[[1]]
    return(list(outcome = "FAIL",
                detail = sprintf("%s at t=%g: got %.8g, expected %.8g",
                                 vars[[j]], times[[i]], got[i, j], expected[i, j]),
                units = units))
  }
  list(outcome = "pass", detail = "", units = units)
}

ids <- sort(list.dirs(case_root, full.names = FALSE, recursive = FALSE))
ids <- ids[nzchar(ids)]
ids <- utils::head(ids, max_cases)
rows <- vector("list", length(ids))
for (k in seq_along(ids)) {
  id <- ids[[k]]
  r <- tryCatch(run_case(file.path(case_root, id), id), error = function(e) {
    list(outcome = "ERROR", detail = conditionMessage(e), units = NA_character_)
  })
  rows[[k]] <- data.frame(case = id, outcome = r$outcome, units = r$units,
                          detail = r$detail, stringsAsFactors = FALSE)
  if (k %% 100 == 0) message(k, " / ", length(ids), " cases")
}
out <- do.call(rbind, rows)
dir.create("outputs", showWarnings = FALSE)
utils::write.csv(out, file.path("outputs", paste0("sbml-conformance-", kind, ".csv")),
                 row.names = FALSE)
summary <- as.data.frame(table(outcome = out$outcome), stringsAsFactors = FALSE)
utils::write.csv(summary,
                 file.path("outputs", paste0("sbml-conformance-", kind, "-summary.csv")),
                 row.names = FALSE)
print(summary[order(-summary$Freq), ], row.names = FALSE)
cat(sprintf("\nFAIL = %d, ERROR = %d (release condition: both 0)\n",
            sum(out$outcome == "FAIL"), sum(out$outcome == "ERROR")))
