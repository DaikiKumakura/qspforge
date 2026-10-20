# Simulation results, diagnostics and provenance (spec 03 §3.9-3.11).

qsp_solver_settings <- function(solver) {
  if (solver %in% qsp_stochastic_solvers) {
    return(list(
      random_stream = "Philox4x32-10, purpose 2 (stochastic), subject 1",
      poisson = "multiplication method (mean < 30), PTRS (mean >= 30)",
      tau_epsilon = if (solver == "ssa") NULL else 0.03,
      critical_threshold = if (solver == "ssa") NULL else 10,
      ssa_steps_when_tau_small = if (solver == "ssa") NULL else 100,
      implicit_solver = if (solver == "tau_implicit") "KINSOL (Newton, line search, dense)" else NULL,
      event_cascade_limit = 1000,
      kisao = switch(solver, ssa = "KISAO_0000029",
                     tau_explicit = "KISAO_0000039",
                     tau_implicit = NA_character_)
    ))
  }
  list(
    max_steps_per_output = 100000,
    max_order = switch(solver, cvode_bdf = 5, cvode_adams = 12, ida = 5),
    linear_solver = if (solver == "cvode_adams") "none (fixed-point)" else
      "dense",
    jacobian = if (solver == "cvode_adams") "not used" else "analytic",
    nonnegative_tolerance = "10 * atol",
    event_cascade_limit = 1000,
    kisao = switch(solver, cvode_bdf = "KISAO_0000019",
                   cvode_adams = "KISAO_0000019", ida = "KISAO_0000283")
  )
}

qsp_data_frame <- function(x) {
  as.data.frame(x, stringsAsFactors = FALSE)
}

qsp_provenance <- function(model, settings, times, variants, doses,
                           parameter_values, initial_values, call) {
  sys <- Sys.info()
  list(
    qspforge_version = as.character(utils::packageVersion("qspforge")),
    model_schema_version = model$schema_version,
    model_hash = qsp_model_hash(model),
    solver = settings$solver,
    sundials_version = qsp_sundials_version(),
    rtol = settings$rtol,
    atol = settings$atol,
    solver_settings = qsp_solver_settings(settings$solver),
    parameter_values = parameter_values,
    initial_values = initial_values,
    variant = variants,
    dose = if (length(doses) == 0L) NULL else
      do.call(rbind, lapply(doses, qsp_dose_schedule)),
    times = times,
    seed = settings$seed,
    cores = settings$cores,
    backend = settings$backend,
    backend_versions = NULL,
    r_version = R.version.string,
    os = unname(sys[c("sysname", "release", "machine")]),
    platform = R.version$platform,
    timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    call = paste(deparse(call, width.cutoff = 500L), collapse = " ")
  )
}

# Provenance without the fields that differ between identical runs.
qsp_provenance_core <- function(provenance) {
  provenance[setdiff(names(provenance), c("timestamp", "call"))]
}

qsp_unit_conversions <- function(checks) {
  rows <- list()
  for (item in checks) {
    conv <- item$conversions
    if (is.null(conv) || length(conv$factor) == 0L) next
    rows[[length(rows) + 1L]] <- data.frame(
      component = item$component,
      component_id = item$component_id,
      from = conv$from,
      to = conv$to,
      factor = conv$factor
    )
  }
  if (length(rows) == 0L) {
    return(data.frame(component = character(), component_id = character(),
                      from = character(), to = character(),
                      factor = numeric()))
  }
  do.call(rbind, rows)
}

qsp_new_result <- function(model, run, native, times, settings, call) {
  values <- native$values
  colnames(values) <- native$outputs
  diagnostics <- list(
    solver = native$solver,
    stats = native$stats,
    stochastic = if (native$solver %in% qsp_stochastic_solvers) {
      native$stochastic
    },
    nonnegative_corrections = qsp_data_frame(native$corrections),
    event_log = qsp_data_frame(native$event_log),
    dose_log = qsp_data_frame(native$dose_log),
    skipped_doses = qsp_data_frame(native$skipped_doses),
    discontinuities = qsp_data_frame(native$discontinuities),
    unit_conversions = qsp_unit_conversions(run$validation$checks),
    validation_notes = run$validation$notes,
    processing = c("parse", "validate", "unit check", "normalize",
                   "optimize", "solve"),
    warnings = character()
  )
  structure(
    list(
      time = as.double(times),
      subject = NULL,
      values = values,
      units = run$outputs$units,
      outputs = native$outputs,
      diagnostics = diagnostics,
      provenance = qsp_provenance(
        model, settings, times, run$variants, run$doses,
        native$parameter_values, native$initial_values, call
      ),
      model_name = model$name,
      time_unit = model$time_unit
    ),
    class = "qsp_result"
  )
}

#' @export
print.qsp_result <- function(x, ...) {
  qsp_check_dots_empty(...)
  cat("<qsp_result> ", x$model_name, "\n", sep = "")
  cat("  ", length(x$time), " time points from ", format(min(x$time)),
      " to ", format(max(x$time)), " ", x$time_unit, "\n", sep = "")
  cat("  outputs: ", qsp_truncate_list(paste0(x$outputs, " [",
                                               x$units[x$outputs], "]")),
      "\n", sep = "")
  cat("  solver: ", x$diagnostics$solver, " (", x$diagnostics$stats$steps,
      " steps)\n", sep = "")
  n_corr <- nrow(x$diagnostics$nonnegative_corrections)
  if (n_corr > 0L) {
    cat("  nonnegative corrections: ",
        sum(x$diagnostics$nonnegative_corrections$count), " (see diagnostics)\n",
        sep = "")
  }
  n_events <- nrow(x$diagnostics$event_log)
  if (n_events > 0L) cat("  events executed: ", n_events, "\n", sep = "")
  invisible(x)
}

#' @export
summary.qsp_result <- function(object, ...) {
  qsp_check_dots_empty(...)
  v <- object$values
  stats <- data.frame(
    output = colnames(v),
    unit = unname(object$units[colnames(v)]),
    min = apply(v, 2, min),
    max = apply(v, 2, max),
    final = v[nrow(v), ],
    row.names = NULL
  )
  structure(
    list(model_name = object$model_name, n_times = length(object$time),
         stats = stats, solver = object$diagnostics$solver,
         solver_stats = object$diagnostics$stats,
         model_hash = object$provenance$model_hash),
    class = "summary.qsp_result"
  )
}

#' @export
print.summary.qsp_result <- function(x, ...) {
  qsp_check_dots_empty(...)
  cat("Simulation of ", x$model_name, ": ", x$n_times, " time points, ",
      "solver ", x$solver, "\n", sep = "")
  print(x$stats, row.names = FALSE)
  cat("model hash: ", x$model_hash, "\n", sep = "")
  invisible(x)
}

#' @export
as.data.frame.qsp_result <- function(x, row.names = NULL, optional = FALSE,
                                      ...) {
  qsp_check_dots_empty(...)
  out <- data.frame(time = x$time)
  if (!is.null(x$subject)) {
    out <- data.frame(subject = x$subject, time = x$time)
  }
  attr(out$time, "unit") <- x$time_unit
  for (name in x$outputs) {
    col <- unname(x$values[, name])
    attr(col, "unit") <- x$units[[name]]
    out[[name]] <- col
  }
  if (!is.null(row.names)) rownames(out) <- row.names
  out
}

#' Plot simulation results
#'
#' One panel per output, with axis labels including units.
#'
#' @param x A `qsp_result`.
#' @param outputs Outputs to plot (default: all).
#' @param log `""` (default), `"x"`, `"y"` or `"xy"` for logarithmic axes.
#' @param ... Not used; any argument is an error.
#'
#' @return `x`, invisibly.
#' @export
plot.qsp_result <- function(x, outputs = NULL, log = "", ...) {
  qsp_check_dots_empty(...)
  outputs <- outputs %||% x$outputs
  unknown <- setdiff(outputs, x$outputs)
  if (length(unknown) > 0L) {
    qsp_abort(sprintf("Unknown output '%s'.", unknown[1]))
  }
  qsp_check_choice(log, "log", c("", "x", "y", "xy"))
  n <- length(outputs)
  ncol <- ceiling(sqrt(n))
  nrow <- ceiling(n / ncol)
  old <- graphics::par(mfrow = c(nrow, ncol), mar = c(4, 4.5, 2.5, 1))
  on.exit(graphics::par(old), add = TRUE)
  for (i in seq_along(outputs)) {
    name <- outputs[[i]]
    graphics::plot(
      x$time,
      x$values[, name],
      type = "l",
      log = log,
      col = qsp_okabe_ito[((i - 1L) %% length(qsp_okabe_ito)) + 1L],
      lwd = 1.5,
      xlab = sprintf("time [%s]", x$time_unit),
      ylab = sprintf("%s [%s]", name, x$units[[name]]),
      main = name
    )
  }
  graphics::mtext(x$model_name, outer = FALSE, side = 3, line = -1.2,
                  cex = 0.7, adj = 1)
  invisible(x)
}
