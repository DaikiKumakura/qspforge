# Virtual populations and their simulation (spec 04 §4.6).

#' Create a virtual population
#'
#' A population is a set of subjects that share one model and differ in
#' parameter values. Values are either drawn from distributions or given
#' directly as a data frame (one row per subject).
#'
#' @param model A `qsp_model`.
#' @param n Number of subjects. Required with distributions; with a data
#'   frame it must be `NULL` or equal to the number of rows.
#' @param parameters Either a named list with one element per parameter,
#'   each made with [pop_fixed()], [pop_normal()], [pop_lognormal()],
#'   [pop_uniform()] or [pop_truncated_normal()]; or a data frame whose
#'   columns are parameter IDs and whose rows are subjects. An optional
#'   column `id` (distinct whole numbers) gives the subject IDs, as in the
#'   `covariates` of [nonmem_data()]; otherwise subjects are numbered from
#'   1. `list()` gives
#'   `n` subjects with the model values (useful for stochastic solvers).
#' @param correlations `NULL`, or a correlation matrix whose row and column
#'   names are a subset of the non-fixed parameters. The correlation acts on
#'   the underlying standard normal variables (Gaussian copula), so for
#'   uniform and truncated normal parameters it is not the Pearson
#'   correlation of the drawn values.
#' @param seed Random seed (integer between 0 and 2^31 - 1).
#'
#' @details Subject `i` draws its standard normal variables from the random
#'   stream `(seed, subject i, purpose population)`, one per non-fixed
#'   parameter in the C-locale order of the parameter IDs. The values of a
#'   subject therefore do not depend on `n` or on the other parameters'
#'   distributions, only on its ID, the seed and the set of non-fixed
#'   parameters.
#'
#' @return A `qsp_population`: a list with `model`, `parameters` (matrix,
#'   one row per subject, columns named by parameter ID), `subject`
#'   (integer IDs), `specification` and `seed`.
#' @export
#' @examples
#' model <- qsp_model("PK model", time_unit = "h") |>
#'   add_compartment("central", volume = 3, unit = "L") |>
#'   add_species("Drug", compartment = "central", initial = 0, unit = "mg/L") |>
#'   add_parameter("CL", value = 5, unit = "L/h") |>
#'   add_ode(target = "Drug", rhs = "-CL / central * Drug",
#'           basis = "concentration")
#' pop <- population(model, n = 100,
#'                   parameters = list(CL = pop_lognormal(log(5), 0.3)))
#' result <- simulate(pop, dose = dose("Drug", 100, "mg"), end = 24, step = 1)
#' head(as.data.frame(result))
population <- function(
  model,
  n = NULL,
  parameters,
  correlations = NULL,
  seed = 1
) {
  if (!inherits(model, "qsp_model")) {
    qsp_abort("`model` must be a qsp_model.")
  }
  if (missing(parameters)) {
    qsp_abort(
      "`parameters` is required: a named list of distributions or a data frame."
    )
  }
  qsp_check_seed(seed)
  if (is.data.frame(parameters)) {
    if (!is.null(correlations)) {
      qsp_abort("`correlations` cannot be used with a data frame of values.")
    }
    if (nrow(parameters) == 0L) {
      qsp_abort("`parameters` has no rows.")
    }
    subject <- seq_len(nrow(parameters))
    if ("id" %in% names(parameters)) {
      subject <- parameters$id
      if (
        !is.numeric(subject) ||
          anyNA(subject) ||
          any(subject != round(subject)) ||
          any(abs(subject) > .Machine$integer.max) ||
          anyDuplicated(subject)
      ) {
        qsp_abort("Column `id` must hold distinct whole numbers.")
      }
      subject <- as.integer(subject)
      parameters <- parameters[setdiff(names(parameters), "id")]
    }
    if (!is.null(n) && !identical(as.integer(n), nrow(parameters))) {
      qsp_abort(sprintf(
        "`n` (%s) differs from the number of rows (%d).",
        format(n),
        nrow(parameters)
      ))
    }
    ok <- vapply(
      parameters,
      function(x) is.numeric(x) && all(is.finite(x)),
      logical(1)
    )
    if (!all(ok)) {
      qsp_abort(sprintf(
        "Column '%s' must be numeric and finite.",
        names(parameters)[!ok][1]
      ))
    }
    values <- as.matrix(parameters)
    storage.mode(values) <- "double"
    rownames(values) <- NULL
    spec <- list(type = "values")
  } else {
    if (
      !is.list(parameters) ||
        (length(parameters) > 0L &&
          (is.null(names(parameters)) ||
            any(names(parameters) == "")))
    ) {
      qsp_abort(
        "`parameters` must be a named list of distributions or a data frame."
      )
    }
    if (is.null(n)) {
      qsp_abort("`n` is required when parameters are drawn from distributions.")
    }
    qsp_check_number(n, "n", lower = 1)
    if (n != floor(n)) {
      qsp_abort("`n` must be a whole number.")
    }
    for (id in names(parameters)) {
      if (!inherits(parameters[[id]], "qsp_pop_dist")) {
        qsp_abort(sprintf(
          "The distribution of '%s' must be made with pop_fixed(), pop_normal(), pop_lognormal(), pop_uniform() or pop_truncated_normal().",
          id
        ))
      }
    }
    if (anyDuplicated(names(parameters))) {
      qsp_abort(sprintf(
        "Parameter '%s' is given twice.",
        names(parameters)[anyDuplicated(names(parameters))]
      ))
    }
    values <- qsp_draw_population(parameters, as.integer(n), correlations, seed)
    spec <- list(
      type = "distributions",
      distributions = parameters,
      correlations = correlations
    )
    subject <- seq_len(nrow(values))
  }
  if (ncol(values) > 0L) {
    if (anyDuplicated(colnames(values))) {
      qsp_abort(sprintf(
        "Parameter '%s' is given twice.",
        colnames(values)[anyDuplicated(colnames(values))]
      ))
    }
    probe <- stats::setNames(as.list(values[1, ]), colnames(values))
    qsp_check_variants(
      model,
      list(do.call(variant, list(parameters = unlist(probe))))
    )
  }
  structure(
    list(
      model = model,
      parameters = values,
      subject = subject,
      specification = spec,
      seed = seed
    ),
    class = "qsp_population"
  )
}

#' Distributions for population parameters
#'
#' Used in the `parameters` list of [population()]. The arguments are named
#' as in R's own distribution functions.
#'
#' @param value Fixed value.
#' @param mean,sd Mean and standard deviation (`sd > 0`).
#' @param meanlog,sdlog Mean and standard deviation on the log scale
#'   (`sdlog > 0`).
#' @param min,max Bounds of the uniform distribution (`min < max`).
#' @param lower,upper Truncation bounds (`lower < upper`).
#' @return A `qsp_pop_dist` object.
#' @name pop_distributions
#' @examples
#' pop_lognormal(log(5), 0.3)
#' pop_truncated_normal(70, 15, lower = 40, upper = 120)
NULL

qsp_pop_dist <- function(dist, ...) {
  args <- list(...)
  for (nm in names(args)) {
    qsp_check_number(args[[nm]], nm)
  }
  structure(c(list(dist = dist), args), class = "qsp_pop_dist")
}

#' @rdname pop_distributions
#' @export
pop_fixed <- function(value) qsp_pop_dist("fixed", value = value)

#' @rdname pop_distributions
#' @export
pop_normal <- function(mean, sd) {
  d <- qsp_pop_dist("normal", mean = mean, sd = sd)
  if (sd <= 0) {
    qsp_abort("`sd` must be positive.")
  }
  d
}

#' @rdname pop_distributions
#' @export
pop_lognormal <- function(meanlog, sdlog) {
  d <- qsp_pop_dist("lognormal", meanlog = meanlog, sdlog = sdlog)
  if (sdlog <= 0) {
    qsp_abort("`sdlog` must be positive.")
  }
  d
}

#' @rdname pop_distributions
#' @export
pop_uniform <- function(min, max) {
  d <- qsp_pop_dist("uniform", min = min, max = max)
  if (min >= max) {
    qsp_abort("`min` must be smaller than `max`.")
  }
  d
}

#' @rdname pop_distributions
#' @export
pop_truncated_normal <- function(mean, sd, lower, upper) {
  d <- qsp_pop_dist(
    "truncated_normal",
    mean = mean,
    sd = sd,
    lower = lower,
    upper = upper
  )
  if (sd <= 0) {
    qsp_abort("`sd` must be positive.")
  }
  if (lower >= upper) {
    qsp_abort("`lower` must be smaller than `upper`.")
  }
  d
}

#' @export
print.qsp_pop_dist <- function(x, ...) {
  args <- x[setdiff(names(x), "dist")]
  cat(
    "<qsp_pop_dist> ",
    x$dist,
    "(",
    paste(names(args), vapply(args, format, ""), sep = " = ", collapse = ", "),
    ")\n",
    sep = ""
  )
  invisible(x)
}

# Draws the population matrix (spec 04 §4.6.2): standard normals from the
# stream (seed, subject, population), correlated with the Cholesky factor,
# then transformed to each marginal distribution.
qsp_draw_population <- function(dists, n, correlations, seed) {
  ids <- as.character(names(dists))
  random <- ids[vapply(dists, function(d) d$dist != "fixed", logical(1))]
  random <- random[order(random, method = "radix")] # C-locale order
  k <- length(random)
  chol_factor <- NULL
  if (!is.null(correlations)) {
    if (k == 0L) {
      qsp_abort("`correlations` needs non-fixed parameters.")
    }
    chol_factor <- qsp_correlation_factor(correlations, random)
  }
  z <- matrix(0, n, k, dimnames = list(NULL, random))
  if (k > 0L) {
    for (i in seq_len(n)) {
      u <- qsp_stream_uniforms(seed, i, "population", k)
      z[i, ] <- qsp_normal_quantile(u)
    }
    if (!is.null(chol_factor)) {
      z <- z %*% chol_factor
    }
    colnames(z) <- random
  }
  out <- matrix(0, n, length(ids), dimnames = list(NULL, ids))
  for (id in ids) {
    d <- dists[[id]]
    out[, id] <- switch(
      d$dist,
      fixed = rep(d$value, n),
      normal = d$mean + d$sd * z[, id],
      lognormal = exp(d$meanlog + d$sdlog * z[, id]),
      uniform = d$min + stats::pnorm(z[, id]) * (d$max - d$min),
      truncated_normal = {
        a <- stats::pnorm((d$lower - d$mean) / d$sd)
        b <- stats::pnorm((d$upper - d$mean) / d$sd)
        d$mean + d$sd * stats::qnorm(a + stats::pnorm(z[, id]) * (b - a))
      }
    )
  }
  out
}

# Upper-triangular factor R (t(R) %*% R = full correlation over `random`),
# with identity rows and columns for parameters not named in the matrix, so
# that z %*% R has the requested correlation.
qsp_correlation_factor <- function(correlations, random) {
  if (
    !is.matrix(correlations) ||
      !is.numeric(correlations) ||
      nrow(correlations) != ncol(correlations)
  ) {
    qsp_abort("`correlations` must be a square numeric matrix.")
  }
  rn <- rownames(correlations)
  if (is.null(rn) || !identical(rn, colnames(correlations))) {
    qsp_abort("`correlations` needs identical row and column names.")
  }
  unknown <- setdiff(rn, random)
  if (length(unknown) > 0L) {
    qsp_abort(sprintf(
      "`correlations` names '%s', which is not a non-fixed parameter.",
      unknown[1]
    ))
  }
  if (
    any(!is.finite(correlations)) ||
      max(abs(correlations - t(correlations))) > 1e-12 ||
      any(abs(diag(correlations) - 1) > 1e-12) ||
      any(abs(correlations) > 1)
  ) {
    qsp_abort(
      "`correlations` must be symmetric with ones on the diagonal and values in [-1, 1]."
    )
  }
  full <- diag(length(random))
  dimnames(full) <- list(random, random)
  full[rn, rn] <- correlations
  factor <- tryCatch(chol(full), error = function(e) NULL)
  if (is.null(factor)) {
    qsp_abort("`correlations` is not positive definite.")
  }
  factor
}

#' @export
print.qsp_population <- function(x, ...) {
  qsp_check_dots_empty(...)
  cat(
    "<qsp_population> ",
    nrow(x$parameters),
    " subjects of ",
    x$model$name,
    "\n",
    sep = ""
  )
  if (ncol(x$parameters) > 0L) {
    q <- apply(
      x$parameters,
      2,
      stats::quantile,
      c(0.05, 0.5, 0.95),
      names = FALSE
    )
    tab <- data.frame(
      parameter = colnames(x$parameters),
      q05 = q[1, ],
      median = q[2, ],
      q95 = q[3, ],
      row.names = NULL
    )
    print(tab, row.names = FALSE, digits = 4)
  } else {
    cat("  all subjects use the model values\n")
  }
  invisible(x)
}

#' @export
`[.qsp_population` <- function(x, i) {
  idx <- seq_len(nrow(x$parameters))[i]
  if (anyNA(idx) || length(idx) == 0L) {
    qsp_abort("Subject index out of range or empty.")
  }
  x$parameters <- x$parameters[idx, , drop = FALSE]
  x$subject <- x$subject[idx]
  x
}

#' @export
length.qsp_population <- function(x) nrow(x$parameters)

#' @export
as.data.frame.qsp_population <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  ...
) {
  qsp_check_dots_empty(...)
  out <- data.frame(subject = x$subject, x$parameters, check.names = FALSE)
  if (!is.null(row.names)) {
    rownames(out) <- row.names
  }
  out
}

#' Simulate a virtual population
#'
#' Runs one simulation per subject of a [population()], natively and in
#' parallel. Results do not depend on `cores`.
#'
#' @param object A `qsp_population`.
#' @param nsim Not used; must be `NULL`.
#' @param seed Random seed for stochastic solvers; subject `i` uses the
#'   stream `(seed, subject i)`. Deterministic solvers use no random
#'   numbers.
#' @param dose `NULL`, a [dose()] object or a list of them (the same for all
#'   subjects), or a named list with one element per subject ID (as
#'   character), each a dose or a list of doses.
#' @param cores Number of threads.
#' @inheritParams simulate.qsp_model
#' @return A `qsp_result` with a `subject` column in [as.data.frame()].
#' @export
simulate.qsp_population <- function(
  object,
  nsim = NULL,
  seed = 1,
  times = NULL,
  end = NULL,
  step = NULL,
  dose = NULL,
  outputs = NULL,
  solver = "auto",
  rtol = 1e-8,
  atol = 1e-10,
  cores = 1,
  backend = "qspforge",
  ...
) {
  qsp_check_dots_empty(...)
  if (!is.null(nsim)) {
    qsp_abort("`nsim` is not used for populations; each subject is one run.")
  }
  model <- object$model
  qsp_check_choice(
    solver,
    "solver",
    c(
      "auto",
      "cvode_bdf",
      "cvode_adams",
      "ida",
      "ssa",
      "tau_explicit",
      "tau_implicit"
    )
  )
  qsp_check_choice(backend, "backend", c("qspforge", "rxode2", "mrgsolve"))
  if (backend != "qspforge") {
    qsp_abort(
      sprintf(
        "Backend \"%s\" is not available in this version of qspforge.",
        backend
      ),
      class = "qspforge_backend_error"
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
  qsp_check_seed(seed)
  qsp_check_number(cores, "cores", lower = 1)
  if (cores != floor(cores)) {
    qsp_abort("`cores` must be a whole number.")
  }

  ids <- object$subject
  groups <- qsp_population_dose_groups(dose, ids)
  all_doses <- unlist(lapply(groups, `[[`, "doses"), recursive = FALSE)
  entry <- qsp_compiled(model, outputs, qsp_infusion_targets(all_doses))
  stochastic <- solver %in% qsp_stochastic_solvers
  for (g in groups) {
    qsp_check_doses(model, g$doses)
    if (stochastic) qsp_check_stochastic_model(model, g$doses)
  }
  if (stochastic) {
    solver_used <- solver
    options <- list(
      stochastic = TRUE,
      method = solver,
      seed = as.double(seed),
      times = as.double(times)
    )
  } else {
    solver_used <- qsp_select_solver(model, solver)
    options <- list(
      stochastic = FALSE,
      solver = solver_used,
      rtol = as.double(rtol),
      atol = as.double(atol),
      times = as.double(times)
    )
  }
  n_t <- length(times)
  n_o <- length(entry$outputs$names)
  values <- array(0, c(n_t, n_o, length(ids)))
  for (g in groups) {
    rows <- g$rows
    native <- qsp_native(
      qspforge_run_many_,
      entry$handle,
      list(overrides = NULL, doses = qsp_dose_table(model, g$doses)),
      object$parameters[rows, , drop = FALSE],
      c(options, list(subjects = as.integer(ids[rows]))),
      as.integer(cores)
    )
    if (length(native$failed) > 0L) {
      failed <- ids[rows][native$failed]
      qsp_abort(
        sprintf(
          "%d of %d subjects failed; first (subject %d): %s",
          length(failed),
          length(ids),
          failed[1],
          native$messages[[1]]
        ),
        class = "qspforge_solver_error"
      )
    }
    values[,, rows] <- native$values
  }
  flat <- matrix(
    aperm(values, c(1, 3, 2)),
    ncol = n_o,
    dimnames = list(NULL, entry$outputs$names)
  )
  structure(
    list(
      time = rep(as.double(times), length(ids)),
      subject = rep(as.integer(ids), each = n_t),
      values = flat,
      units = entry$outputs$units,
      outputs = entry$outputs$names,
      diagnostics = list(
        solver = solver_used,
        stats = NULL,
        n_subjects = length(ids)
      ),
      model_name = model$name,
      time_unit = model$time_unit
    ),
    class = "qsp_result"
  )
}

# Splits subjects into groups that share a dose list. A named list whose
# names are all subject IDs gives one dose list per subject; anything else is
# one dose list for all.
qsp_population_dose_groups <- function(dose, ids) {
  per_subject <- is.list(dose) &&
    !inherits(dose, "qsp_dose") &&
    length(dose) > 0L &&
    !is.null(names(dose)) &&
    any(names(dose) != "")
  if (!per_subject) {
    return(list(list(rows = seq_along(ids), doses = qsp_as_dose_list(dose))))
  }
  extra <- setdiff(names(dose), as.character(ids))
  if (length(extra) > 0L) {
    qsp_abort(sprintf(
      "`dose` names '%s', which is not a subject ID of the population.",
      extra[1]
    ))
  }
  missing_ids <- setdiff(as.character(ids), names(dose))
  if (length(missing_ids) > 0L) {
    qsp_abort(sprintf("No dose is given for subject %s.", missing_ids[1]))
  }
  lists <- lapply(as.character(ids), function(id) qsp_as_dose_list(dose[[id]]))
  keys <- vapply(lists, function(l) paste(deparse(l), collapse = ""), "")
  lapply(unique(keys), function(k) {
    rows <- which(keys == k)
    list(rows = rows, doses = lists[[rows[1]]])
  })
}

#' Percentiles of a population simulation
#'
#' Summarises a population result over subjects at each time point, for
#' prediction-interval plots and virtual-population summaries.
#'
#' @param result A `qsp_result` from [simulate()] on a [population()].
#' @param probs Probabilities of the percentiles.
#' @return A data frame with columns `time`, `output`, one column per
#'   percentile (for example `p5`, `p50`, `p95`) and `unit`.
#' @examples
#' model <- qsp_model("PK model", time_unit = "h") |>
#'   add_compartment("central", volume = 3, unit = "L") |>
#'   add_species("Drug", compartment = "central", initial = 0, unit = "mg/L") |>
#'   add_parameter("CL", value = 5, unit = "L/h") |>
#'   add_ode(target = "Drug", rhs = "-CL / central * Drug",
#'           basis = "concentration")
#' pop <- population(model, n = 50,
#'                   parameters = list(CL = pop_lognormal(log(5), 0.3)))
#' r <- simulate(pop, dose = dose("Drug", 100, "mg"), end = 24, step = 4)
#' head(pop_percentiles(r))
#' @export
pop_percentiles <- function(result, probs = c(0.05, 0.5, 0.95)) {
  if (!inherits(result, "qsp_result")) {
    qsp_abort("`result` must be a qsp_result.")
  }
  if (!is.numeric(probs) || anyNA(probs) || any(probs < 0 | probs > 1)) {
    qsp_abort("`probs` must be numbers between 0 and 1.")
  }
  long <- as.data.frame(result, format = "long")
  groups <- split(long, list(long$time, long$output), drop = TRUE)
  rows <- lapply(groups, function(g) {
    q <- stats::quantile(g$value, probs, names = FALSE, na.rm = TRUE)
    data.frame(
      time = g$time[[1]],
      output = g$output[[1]],
      t(stats::setNames(q, paste0("p", signif(100 * probs, 3)))),
      unit = g$unit[[1]],
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out <- out[order(out$output, out$time), ]
  rownames(out) <- NULL
  out
}
