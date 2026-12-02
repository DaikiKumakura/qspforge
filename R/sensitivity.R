# Local sensitivity analysis (spec 04 §4.3).

#' Local sensitivity of model outputs to parameters
#'
#' Computes the derivative of each output with respect to each chosen
#' parameter at every output time, by forward sensitivity analysis: the
#' sensitivity equations are integrated together with the model, so the
#' result has the accuracy set by `rtol` and `atol` and no finite-difference
#' step has to be chosen.
#'
#' @param model A `qsp_model`.
#' @param parameters Character vector of parameter IDs.
#' @param outputs Output names as in [simulate()] (`NULL`: all species,
#'   states and observables).
#' @param times,end,step Output times, as in [simulate()].
#' @param method `"local"` (the only method in this version).
#' @param scale `"absolute"`: `dy/dp`. `"relative"`: `(p / y) dy/dp`, the
#'   relative change of the output per relative change of the parameter;
#'   `NA` where the output is 0 (counted in `diagnostics$n_na`).
#' @param dose,variant,solver,rtol,atol As in [simulate()]; `solver` must be
#'   a CVODE solver.
#' @param ... Not used; any other argument is an error.
#'
#' @details The parameter values are those of the model after `variant`.
#'   Models with events or algebraic rules are not supported, because the
#'   dependence of event times on parameters is not implemented. Bolus
#'   doses do not depend on parameters.
#'
#' @return A `qsp_sensitivity` object with `values` (array
#'   `[time, output, parameter]`), `outputs_values` (the outputs
#'   themselves), `time`, `outputs`, `parameters` and `scale`.
#'   `as.data.frame()` gives one row per time, output and parameter.
#' @export
#' @examples
#' model <- qsp_model("PK model", time_unit = "h") |>
#'   add_compartment("central", volume = 3, unit = "L") |>
#'   add_species("Drug", compartment = "central", initial = 0, unit = "mg/L") |>
#'   add_parameter("CL", value = 5, unit = "L/h") |>
#'   add_ode(target = "Drug", rhs = "-CL / central * Drug",
#'           basis = "concentration")
#' s <- sensitivity(model, "CL", dose = dose("Drug", 100, "mg"),
#'                  times = c(1, 6, 24), scale = "relative")
#' as.data.frame(s)
sensitivity <- function(model, ...) UseMethod("sensitivity")

#' @rdname sensitivity
#' @export
sensitivity.qsp_model <- function(
  model,
  parameters,
  outputs = NULL,
  times = NULL,
  end = NULL,
  step = NULL,
  method = "local",
  scale = "absolute",
  dose = NULL,
  variant = NULL,
  solver = "auto",
  rtol = 1e-8,
  atol = 1e-10,
  ...
) {
  qsp_check_dots_empty(...)
  qsp_check_choice(method, "method", c("local"))
  qsp_check_choice(scale, "scale", c("absolute", "relative"))
  qsp_check_choice(solver, "solver", c("auto", "cvode_bdf", "cvode_adams"))
  if (missing(parameters) || !is.character(parameters) ||
        length(parameters) == 0L || anyNA(parameters)) {
    qsp_abort("`parameters` must be a character vector of parameter IDs.")
  }
  if (anyDuplicated(parameters)) {
    qsp_abort(sprintf("Parameter '%s' is given twice.",
                      parameters[anyDuplicated(parameters)]))
  }
  unknown <- setdiff(parameters, names(model$parameters))
  if (length(unknown) > 0L) {
    qsp_abort(sprintf("Unknown parameter '%s'.", unknown[1]),
              class = "qspforge_validation_error")
  }
  times <- qsp_resolve_times(times, end, step)
  qsp_check_number(rtol, "rtol", lower = 0, lower_inclusive = FALSE,
                   upper = 1, upper_inclusive = FALSE)
  qsp_check_number(atol, "atol", lower = 0, lower_inclusive = FALSE)
  doses <- qsp_as_dose_list(dose)
  variants <- qsp_as_variant_list(variant)
  entry <- qsp_compiled(model, outputs, qsp_infusion_targets(doses))
  qsp_check_doses(model, doses)
  qsp_check_variants(model, variants)
  merged <- qsp_merge_variants(variants)
  # Parameters determined by rules cannot be varied.
  values <- vapply(parameters, function(id) {
    if (id %in% names(merged$parameters)) merged$parameters[[id]] else model$parameters[[id]]$value
  }, numeric(1))
  qsp_check_variants(model, list(variant(parameters = values)))
  if (length(model$events) > 0L) {
    qsp_abort(
      "Sensitivity analysis is not available for models with events.",
      class = "qspforge_validation_error",
      suggestion = "Remove the events, or use simulate() with a finite-difference check."
    )
  }
  solver_used <- qsp_select_solver(model, solver)
  if (solver_used == "ida") {
    qsp_abort("Sensitivity analysis is not available for models with algebraic rules.",
              class = "qspforge_validation_error")
  }
  run <- list(overrides = qsp_overrides(merged), doses = qsp_dose_table(model, doses))
  options <- list(stochastic = FALSE, solver = solver_used,
                  rtol = as.double(rtol), atol = as.double(atol),
                  times = as.double(times))
  native <- qsp_native(qspforge_sensitivity_, entry$handle, run, options,
                       parameters)
  out_values <- native$values
  colnames(out_values) <- native$outputs
  sens <- native$sens
  dimnames(sens) <- list(NULL, native$outputs, parameters)
  n_na <- 0L
  if (scale == "relative") {
    for (k in seq_along(parameters)) {
      rel <- values[[k]] / out_values * sens[, , k]
      rel[out_values == 0] <- NA_real_
      n_na <- n_na + sum(is.na(rel))
      sens[, , k] <- rel
    }
  }
  structure(
    list(
      time = as.double(times),
      values = sens,
      outputs_values = out_values,
      outputs = native$outputs,
      parameters = parameters,
      parameter_values = values,
      scale = scale,
      units = entry$outputs$units,
      method = method,
      diagnostics = list(solver = solver_used, steps = native$steps,
                         rhs_evals = native$rhs_evals, n_na = n_na),
      model_name = model$name,
      time_unit = model$time_unit
    ),
    class = "qsp_sensitivity"
  )
}

#' @export
print.qsp_sensitivity <- function(x, ...) {
  qsp_check_dots_empty(...)
  cat("<qsp_sensitivity> ", x$model_name, "\n", sep = "")
  cat("  ", x$method, " sensitivity, ", x$scale, " scale; ",
      length(x$outputs), " outputs, ", length(x$parameters), " parameters, ",
      length(x$time), " time points\n", sep = "")
  cat("  parameters: ", qsp_truncate_list(x$parameters), "\n", sep = "")
  if (x$diagnostics$n_na > 0L) {
    cat("  ", x$diagnostics$n_na, " relative values are NA (output is 0)\n",
        sep = "")
  }
  invisible(x)
}

#' @export
as.data.frame.qsp_sensitivity <- function(x, row.names = NULL,
                                           optional = FALSE, ...) {
  qsp_check_dots_empty(...)
  n_t <- length(x$time)
  n_o <- length(x$outputs)
  n_p <- length(x$parameters)
  out <- data.frame(
    time = rep(x$time, n_o * n_p),
    output = rep(rep(x$outputs, each = n_t), n_p),
    parameter = rep(x$parameters, each = n_t * n_o),
    value = as.vector(x$values),
    stringsAsFactors = FALSE
  )
  if (!is.null(row.names)) rownames(out) <- row.names
  out
}
