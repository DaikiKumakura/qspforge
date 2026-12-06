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
#' @param method `"local"` (forward sensitivity), `"sobol"`, `"morris"` or
#'   `"mpgsa"` (global methods, see Details).
#' @param scale `"absolute"`: `dy/dp`. `"relative"`: `(p / y) dy/dp`, the
#'   relative change of the output per relative change of the parameter;
#'   `NA` where the output is 0 (counted in `diagnostics$n_na`).
#' @param bounds Global methods only (required): `list(lower = c(<id> = ...),
#'   upper = c(<id> = ...))` with names exactly those of `parameters`.
#' @param seed Global methods only: random seed (default 1).
#' @param control Global methods only: a list with `sampling`
#'   (`"uniform"`, the default, or `"log_uniform"`), `cores` (1) and the keys
#'   of the method: `n` (1000), `n_boot` (1000), `conf` (0.95) for Sobol;
#'   `r` (20) and `levels` (4) for Morris; `n` (1000) and `classifier`
#'   (required) for MPGSA.
#' @param dose,variant,solver,rtol,atol As in [simulate()]; `solver` must be
#'   a CVODE solver.
#' @param ... Not used; any other argument is an error.
#'
#' @details The parameter values are those of the model after `variant`.
#'   Local sensitivity does not support models with events or algebraic
#'   rules, because the dependence of event times on parameters is not
#'   implemented. Bolus doses do not depend on parameters.
#'
#'   The global methods draw parameters from the counter-based random
#'   stream (purpose "global sensitivity"; bootstrap resampling uses
#'   purpose "bootstrap"), so results do not depend on `cores`. Every
#'   (output, time) pair is analysed as a separate scalar output. A failed
#'   run stops the analysis with an error; no sample is dropped silently.
#'
#'   * `"sobol"`: first-order indices (Saltelli 2010 estimator) and total
#'     indices (Jansen 1999 estimator) from `n * (k + 2)` runs, with
#'     percentile bootstrap limits.
#'   * `"morris"`: elementary effects on `r` trajectories with `levels` grid
#'     levels (`delta = levels / (2 * (levels - 1))`): mean `mu`, mean
#'     absolute value `mu_star` (Campolongo et al. 2007) and standard
#'     deviation `sigma`, from `r * (k + 1)` runs.
#'   * `"mpgsa"`: Monte Carlo filtering. The samples are split by the
#'     `classifier` expression (in the outputs, at the single output time);
#'     for each parameter the Kolmogorov-Smirnov statistic and p value
#'     compare the two groups. The p values are not adjusted for multiple
#'     comparisons (`p_adjust = "none"`).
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
  bounds = NULL,
  seed = NULL,
  control = list(),
  dose = NULL,
  variant = NULL,
  solver = "auto",
  rtol = 1e-8,
  atol = 1e-10,
  ...
) {
  qsp_check_dots_empty(...)
  qsp_check_choice(method, "method", c("local", qsp_global_methods))
  qsp_check_choice(scale, "scale", c("absolute", "relative"))
  qsp_check_choice(solver, "solver", c("auto", "cvode_bdf", "cvode_adams"))
  if (
    missing(parameters) ||
      !is.character(parameters) ||
      length(parameters) == 0L ||
      anyNA(parameters)
  ) {
    qsp_abort("`parameters` must be a character vector of parameter IDs.")
  }
  if (anyDuplicated(parameters)) {
    qsp_abort(sprintf(
      "Parameter '%s' is given twice.",
      parameters[anyDuplicated(parameters)]
    ))
  }
  unknown <- setdiff(parameters, names(model$parameters))
  if (length(unknown) > 0L) {
    qsp_abort(
      sprintf("Unknown parameter '%s'.", unknown[1]),
      class = "qspforge_validation_error"
    )
  }
  times <- qsp_resolve_times(times, end, step)
  qsp_check_number(
    rtol,
    "rtol",
    lower = 0,
    lower_inclusive = FALSE,
    upper = 1,
    upper_inclusive = FALSE
  )
  qsp_check_number(atol, "atol", lower = 0, lower_inclusive = FALSE)
  if (
    method == "local" &&
      (!is.null(bounds) || !is.null(seed) || length(control) > 0L)
  ) {
    qsp_abort(
      "`bounds`, `seed` and `control` are only used by the global methods.",
      suggestion = "Use method = \"sobol\", \"morris\" or \"mpgsa\"."
    )
  }
  doses <- qsp_as_dose_list(dose)
  variants <- qsp_as_variant_list(variant)
  entry <- qsp_compiled(model, outputs, qsp_infusion_targets(doses))
  qsp_check_doses(model, doses)
  qsp_check_variants(model, variants)
  merged <- qsp_merge_variants(variants)
  if (method != "local") {
    if (scale != "absolute") {
      qsp_abort("`scale` applies to local sensitivity only.")
    }
    return(qsp_sensitivity_global(
      model,
      parameters,
      entry,
      times,
      method,
      bounds,
      seed,
      control,
      dose,
      merged,
      solver,
      rtol,
      atol
    ))
  }
  # Parameters determined by rules cannot be varied.
  values <- vapply(
    parameters,
    function(id) {
      if (id %in% names(merged$parameters)) {
        merged$parameters[[id]]
      } else {
        model$parameters[[id]]$value
      }
    },
    numeric(1)
  )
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
    qsp_abort(
      "Sensitivity analysis is not available for models with algebraic rules.",
      class = "qspforge_validation_error"
    )
  }
  run <- list(
    overrides = qsp_overrides(merged),
    doses = qsp_dose_table(model, doses)
  )
  options <- list(
    stochastic = FALSE,
    solver = solver_used,
    rtol = as.double(rtol),
    atol = as.double(atol),
    times = as.double(times)
  )
  native <- qsp_native(
    qspforge_sensitivity_,
    entry$handle,
    run,
    options,
    parameters
  )
  out_values <- native$values
  colnames(out_values) <- native$outputs
  sens <- native$sens
  dimnames(sens) <- list(NULL, native$outputs, parameters)
  n_na <- 0L
  if (scale == "relative") {
    for (k in seq_along(parameters)) {
      rel <- values[[k]] / out_values * sens[,, k]
      rel[out_values == 0] <- NA_real_
      n_na <- n_na + sum(is.na(rel))
      sens[,, k] <- rel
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
      diagnostics = list(
        solver = solver_used,
        steps = native$steps,
        rhs_evals = native$rhs_evals,
        n_na = n_na
      ),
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
  if (x$method != "local") {
    cat(
      "  ",
      x$method,
      " global sensitivity; ",
      length(x$parameters),
      " parameters, ",
      x$diagnostics$runs,
      " runs, seed ",
      x$seed,
      "\n",
      sep = ""
    )
    if (x$method == "mpgsa") {
      cat(
        "  ",
        x$accepted,
        " accepted, ",
        x$rejected,
        " rejected samples; p values are not adjusted for multiple comparisons\n",
        sep = ""
      )
    }
    if (is.data.frame(x$indices) && nrow(x$indices) > 0L) {
      print(utils::head(x$indices, 20L), row.names = FALSE, digits = 3)
      if (nrow(x$indices) > 20L) {
        cat(
          "  ... ",
          nrow(x$indices) - 20L,
          " more rows in $indices
",
          sep = ""
        )
      }
    }
    return(invisible(x))
  }
  cat(
    "  ",
    x$method,
    " sensitivity, ",
    x$scale,
    " scale; ",
    length(x$outputs),
    " outputs, ",
    length(x$parameters),
    " parameters, ",
    length(x$time),
    " time points\n",
    sep = ""
  )
  cat("  parameters: ", qsp_truncate_list(x$parameters), "\n", sep = "")
  if (x$diagnostics$n_na > 0L) {
    cat(
      "  ",
      x$diagnostics$n_na,
      " relative values are NA (output is 0)\n",
      sep = ""
    )
  }
  invisible(x)
}

#' @export
as.data.frame.qsp_sensitivity <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  ...
) {
  qsp_check_dots_empty(...)
  if (x$method != "local") {
    out <- x$indices
    if (!is.null(row.names)) {
      rownames(out) <- row.names
    }
    return(out)
  }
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
  if (!is.null(row.names)) {
    rownames(out) <- row.names
  }
  out
}

qsp_sensitivity_global <- function(
  model,
  parameters,
  entry,
  times,
  method,
  bounds,
  seed,
  control,
  dose,
  merged,
  solver,
  rtol,
  atol
) {
  seed <- seed %||% 1
  qsp_check_seed(seed)
  ctl <- qsp_global_control(method, control)
  bnd <- qsp_global_bounds(bounds, parameters, ctl$sampling)
  qsp_check_variants(
    model,
    list(variant(
      parameters = vapply(
        parameters,
        function(id) {
          if (id %in% names(merged$parameters)) {
            merged$parameters[[id]]
          } else {
            model$parameters[[id]]$value
          }
        },
        numeric(1)
      )
    ))
  )
  solver_used <- qsp_select_solver(model, solver)
  fixed <- c(merged$parameters, merged$initials, merged$compartments)
  fixed <- fixed[setdiff(names(fixed), parameters)]
  fn <- switch(
    method,
    sobol = qsp_sobol,
    morris = qsp_morris,
    mpgsa = qsp_mpgsa
  )
  res <- fn(
    model,
    parameters,
    bnd,
    ctl,
    seed,
    fixed,
    dose,
    times,
    entry$outputs$names,
    solver_used,
    rtol,
    atol
  )
  indices <- res$indices
  if (method != "mpgsa") {
    time_of <- times[res$scalar$time]
    output_of <- entry$outputs$names[res$scalar$output]
    indices <- do.call(
      rbind,
      lapply(indices, function(d) {
        d$time <- time_of
        d$output <- output_of
        d
      })
    )
    indices <- indices[
      order(indices$output, indices$time, match(indices$parameter, parameters)),
    ]
    rownames(indices) <- NULL
  }
  structure(
    list(
      time = as.double(times),
      indices = indices,
      outputs = entry$outputs$names,
      parameters = parameters,
      bounds = bnd,
      method = method,
      seed = seed,
      control = ctl,
      units = entry$outputs$units,
      p_adjust = if (method == "mpgsa") "none",
      accepted = res$accepted,
      rejected = res$rejected,
      diagnostics = list(solver = solver_used, runs = res$runs),
      model_name = model$name,
      time_unit = model$time_unit
    ),
    class = "qsp_sensitivity"
  )
}
