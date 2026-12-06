# Parameter estimation (spec 04 §4.1).

#' @importFrom generics fit
#' @export
generics::fit

#' Fit model parameters to observed data
#'
#' Estimates parameters of a [qsp_model()] from long-format data by
#' least squares or maximum likelihood. The optimiser is [stats::nlminb()]
#' with the analytical gradient from [sensitivity()] (forward sensitivity
#' analysis), so no finite-difference step is involved.
#'
#' @param object A `qsp_model`.
#' @param data A data frame in long format with columns `time` (finite,
#'   `>= 0`), `observable` (or `output`; an output name as in [simulate()]) and `value`
#'   (in the unit of that output). Optional columns: `id` (subject; without
#'   it all rows are one subject), `weight` (positive, default 1), `unit`
#'   (the unit of `value` and `lloq` in that row, converted to the unit of
#'   the output; without it values are in the output's unit) and `lloq`
#'   (lower limit of quantification, `>= 0`, or `NA`). A row with
#'   `!is.na(lloq)` and (`is.na(value)` or `value < lloq`) is censored: only
#'   the information that the concentration was below `lloq` is used (M3
#'   method, `P(Y < lloq)`). Censored rows need `method =
#'   "maximum_likelihood"`. Other columns are an error. A [nonmem_data()]
#'   object is also accepted: its observations are used, and its doses and
#'   covariates when `dose` and `covariates` are `NULL`.
#' @param parameters Character vector of the parameter IDs to estimate. The
#'   start values are the model values after `variant`.
#' @param dose `NULL`, a [dose()] or list of doses shared by all subjects,
#'   or a named list with one element per subject ID (each a dose or a
#'   list of doses).
#' @param variant `NULL`, a [variant()] or a list of them, applied before
#'   estimation.
#' @param covariates `NULL`, or a data frame with a column `id` and one
#'   column per model parameter, giving fixed per-subject values (for
#'   example body weight used by an assignment rule). Applied after
#'   `variant`; a covariate cannot also be estimated. Every subject in
#'   `data` needs a row.
#' @param method `"least_squares"` or `"maximum_likelihood"`. Population
#'   methods (`"foce"`, `"saem"` and others) are not available in this
#'   version.
#' @param bounds `NULL`, or `list(lower = c(<id> = ...), upper = c(<id> =
#'   ...))` with names from `parameters`. The start values must lie within.
#' @param error_model One of `"additive"`, `"proportional"`, `"combined"`,
#'   `"lognormal"`, for all observables, or a named character vector with
#'   one per observable. Least squares accepts `"additive"` (residual
#'   `y - f`) and `"lognormal"` (residual `log y - log f`); maximum
#'   likelihood accepts all four and estimates the error parameters as well.
#' @param control A list with any of `iter_max` (200), `eval_max` (300),
#'   `rel_tol` (1e-10), `x_tol` (1.5e-8), `trace` (0).
#' @param ... Not used; any other argument is an error.
#'
#' @details Least squares minimises `sum(w * r^2)`; the covariance is
#'   `sigma^2 (J'WJ)^-1` with `sigma^2 = SSR / (n - p)`. Maximum likelihood
#'   minimises `-2 log L` with variance `a^2` (additive), `(b f)^2`
#'   (proportional), `a^2 + (b f)^2` (combined), all divided by the weight;
#'   for `"lognormal"`, `log y` is normal with mean `log f` and variance
#'   `sigma^2 / w`, and `-2 log L` includes the term `2 log y`. The
#'   covariance is the inverse Hessian of `-log L`. A censored row adds
#'   `-2 log P(Y < lloq)` (for `"lognormal"`, `P(log Y < log lloq)`) and, as
#'   no value is observed, no `2 log y` term. A singular covariance
#'   (condition number above 1e12) gives `NA` standard errors and is
#'   reported in `diagnostics$covariance_status`. Confidence limits are 95%
#'   Wald limits on the natural scale.
#'
#'   Predictions and sensitivities are computed with `rtol = 1e-12` and
#'   `atol = 1e-14`, so the optimiser sees an objective and gradient that
#'   agree to well below its convergence tolerance.
#'
#' @return A `qsp_fit` object with `estimates` (parameter, estimate, se,
#'   lower_ci, upper_ci, start, lower_bound, upper_bound, at_bound),
#'   `error_parameters`, `covariance`, `objective`, `objective_type`
#'   (`"ssr"` or `"-2LL"`), `convergence`, `iterations`, `predictions`,
#'   `residuals`, `n_obs`, `n_parameters`, `diagnostics` and `model` (the
#'   model with the estimates as parameter values).
#' @export
#' @examples
#' model <- qsp_model("PK model", time_unit = "h") |>
#'   add_compartment("central", volume = 3, unit = "L") |>
#'   add_species("Drug", compartment = "central", initial = 0, unit = "mg/L") |>
#'   add_parameter("CL", value = 3, unit = "L/h") |>
#'   add_ode(target = "Drug", rhs = "-CL / central * Drug",
#'           basis = "concentration")
#' truth <- simulate(model, dose = dose("Drug", 100, "mg"), times = c(1, 4, 8, 24),
#'                   variant = variant(parameters = c(CL = 5)))
#' obs <- data.frame(time = c(1, 4, 8, 24), observable = "Drug",
#'                   value = unname(truth$values[, "Drug"]))
#' fit(model, obs, parameters = "CL", dose = dose("Drug", 100, "mg"))
fit.qsp_model <- function(
  object,
  data,
  parameters,
  dose = NULL,
  variant = NULL,
  covariates = NULL,
  method = "least_squares",
  bounds = NULL,
  error_model = "additive",
  control = list(),
  ...
) {
  qsp_check_dots_empty(...)
  model <- object
  if (method %in% c("fo", "foce", "focei", "saem", "laplace", "agq")) {
    qsp_abort(
      sprintf(
        "Method \"%s\" (population estimation) is not available in this version of qspforge.",
        method
      ),
      class = "qspforge_backend_error"
    )
  }
  qsp_check_choice(method, "method", c("least_squares", "maximum_likelihood"))
  ml <- method == "maximum_likelihood"
  if (
    !is.character(parameters) || length(parameters) == 0L || anyNA(parameters)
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
  if (inherits(data, "qsp_nonmem")) {
    if (is.null(dose)) {
      dose <- data$doses
    }
    if (is.null(covariates) && ncol(data$covariates) > 1L) {
      covariates <- data$covariates
    }
    data <- data$observations
  }
  d <- qsp_fit_data(data)
  d <- qsp_fit_convert_units(model, d)
  if (!ml && any(d$cens)) {
    qsp_abort(
      "Censored rows (below `lloq`) need method = \"maximum_likelihood\".",
      suggestion = "Use method = \"maximum_likelihood\" (M3 method)."
    )
  }
  variants <- qsp_as_variant_list(variant)
  merged <- qsp_merge_variants(variants)
  start <- vapply(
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
  qsp_check_variants(model, c(variants, list(variant(parameters = start))))
  ctl <- qsp_fit_control(control)
  bnd <- qsp_fit_bounds(bounds, parameters, start)
  emodel <- qsp_fit_error_models(error_model, unique(d$observable), ml)
  d$error_model <- emodel[d$observable]
  dose_by_id <- qsp_fit_doses(dose, unique(d$id))
  cov_by_id <- qsp_fit_covariates(model, covariates, unique(d$id), parameters)
  k <- length(parameters)
  if (any(d$error_model == "lognormal" & !d$cens & d$value <= 0)) {
    qsp_abort("The lognormal error model needs positive values.")
  }

  predict_at <- function(theta) {
    names(theta) <- parameters
    f <- numeric(nrow(d))
    J <- matrix(0, nrow(d), k)
    for (sid in unique(d$id)) {
      rows <- which(d$id == sid)
      times <- sort(unique(d$time[rows]))
      obs <- unique(d$observable[rows])
      s <- sensitivity(
        model,
        parameters,
        outputs = obs,
        times = times,
        dose = dose_by_id[[as.character(sid)]],
        variant = c(
          variants,
          cov_by_id[[as.character(sid)]],
          list(variant(parameters = theta))
        ),
        rtol = 1e-12,
        atol = 1e-14
      )
      ti <- match(d$time[rows], times)
      for (r in seq_along(rows)) {
        f[rows[r]] <- s$outputs_values[ti[r], d$observable[rows[r]]]
        J[rows[r], ] <- s$values[ti[r], d$observable[rows[r]], ]
      }
    }
    list(f = f, J = J)
  }

  # Error parameters (maximum likelihood): one set per observable.
  err_ids <- NULL
  if (ml) {
    err_ids <- unlist(lapply(names(emodel), function(o) {
      switch(
        emodel[[o]],
        additive = paste0(o, ":a"),
        proportional = paste0(o, ":b"),
        combined = c(paste0(o, ":a"), paste0(o, ":b")),
        lognormal = paste0(o, ":sigma")
      )
    }))
  }
  p0 <- predict_at(start)
  if (any(!is.finite(p0$f))) {
    qsp_abort("The model gives non-finite predictions at the start values.")
  }
  err0 <- NULL
  if (ml) {
    err0 <- qsp_fit_error_start(d[!d$cens, ], p0$f[!d$cens], emodel, err_ids)
  }
  x0 <- c(start, if (ml) log(err0))

  cache <- new.env(parent = emptyenv())
  eval_at <- function(x) {
    key <- paste(format(x, digits = 17), collapse = "|")
    if (!identical(cache$key, key)) {
      theta <- x[seq_len(k)]
      p <- tryCatch(predict_at(theta), error = function(e) NULL)
      cache$key <- key
      cache$value <- if (is.null(p)) {
        NULL
      } else {
        qsp_fit_objective(d, p, x, k, ml, emodel, err_ids)
      }
    }
    cache$value
  }
  fn <- function(x) {
    v <- eval_at(x)
    if (is.null(v) || !is.finite(v$obj)) 1e100 else v$obj
  }
  gr <- function(x) {
    v <- eval_at(x)
    if (is.null(v) || any(!is.finite(v$grad))) rep(0, length(x)) else v$grad
  }
  lower <- c(bnd$lower, if (ml) rep(-Inf, length(err_ids)))
  upper <- c(bnd$upper, if (ml) rep(Inf, length(err_ids)))
  opt <- stats::nlminb(
    x0,
    fn,
    gr,
    lower = lower,
    upper = upper,
    control = list(
      iter.max = ctl$iter_max,
      eval.max = ctl$eval_max,
      rel.tol = ctl$rel_tol,
      x.tol = ctl$x_tol,
      trace = ctl$trace
    )
  )
  if (opt$convergence != 0) {
    cond <- structure(
      class = c("qspforge_warning", "warning", "condition"),
      list(
        message = sprintf(
          "The optimiser did not converge (code %d): %s",
          opt$convergence,
          opt$message
        ),
        call = NULL
      )
    )
    warning(cond)
  }
  xhat <- opt$par
  final <- eval_at(xhat)
  theta <- stats::setNames(xhat[seq_len(k)], parameters)
  n <- nrow(d)

  # Covariance and standard errors.
  status <- "ok"
  cov <- matrix(NA_real_, length(xhat), length(xhat))
  if (!ml) {
    sigma2 <- if (n > k) final$ssr / (n - k) else NA_real_
    if (is.na(sigma2)) {
      status <- "n <= number of parameters"
    } else {
      Jw <- qsp_fit_jacobian(d, final$f, final$J)
      info <- crossprod(Jw)
      cov_t <- qsp_fit_invert(info, function(m) sigma2 * m)
      if (is.null(cov_t)) {
        status <- "singular information matrix"
      } else {
        cov <- cov_t
      }
    }
  } else {
    h <- stats::optimHess(xhat, fn, gr)
    cov_x <- qsp_fit_invert(h / 2, function(m) m) # fn is -2 log L: H(-log L) = h / 2
    if (is.null(cov_x)) status <- "singular Hessian" else cov <- cov_x
  }
  se <- sqrt(pmax(diag(cov), 0))
  se[!is.finite(se)] <- NA_real_
  z <- stats::qnorm(0.975)
  # Parameters bounded below by 0 get a log-scale (delta method) interval,
  # which stays positive.
  positive <- unname(bnd$lower) >= 0 & unname(theta) > 0
  at_bound <- vapply(
    seq_len(k),
    function(i) {
      isTRUE(
        abs(theta[[i]] - bnd$lower[[i]]) < 1e-8 * max(1, abs(theta[[i]]))
      ) ||
        isTRUE(
          abs(theta[[i]] - bnd$upper[[i]]) < 1e-8 * max(1, abs(theta[[i]]))
        )
    },
    logical(1)
  )
  estimates <- data.frame(
    parameter = parameters,
    estimate = unname(theta),
    se = se[seq_len(k)],
    lower_ci = ifelse(
      positive,
      unname(theta) * exp(-z * se[seq_len(k)] / unname(theta)),
      unname(theta) - z * se[seq_len(k)]
    ),
    upper_ci = ifelse(
      positive,
      unname(theta) * exp(z * se[seq_len(k)] / unname(theta)),
      unname(theta) + z * se[seq_len(k)]
    ),
    start = unname(start),
    lower_bound = unname(bnd$lower),
    upper_bound = unname(bnd$upper),
    at_bound = at_bound,
    row.names = NULL,
    stringsAsFactors = FALSE
  )
  err_tab <- NULL
  if (ml) {
    est <- exp(xhat[-seq_len(k)])
    err_tab <- data.frame(
      parameter = err_ids,
      estimate = unname(est),
      start = unname(err0),
      row.names = NULL,
      stringsAsFactors = FALSE
    )
  }
  cov_theta <- cov[seq_len(k), seq_len(k), drop = FALSE]
  dimnames(cov_theta) <- list(parameters, parameters)
  pred <- data.frame(
    d[, c("id", "time", "observable", "value", "weight", "lloq", "cens")],
    prediction = final$f,
    stringsAsFactors = FALSE
  )
  resid <- ifelse(
    d$error_model == "lognormal",
    log(d$value) - log(final$f),
    d$value - final$f
  )
  resid[d$cens] <- NA_real_
  fitted_model <- model
  for (i in seq_len(k)) {
    fitted_model$parameters[[parameters[i]]]$value <- unname(theta[i])
  }
  structure(
    list(
      estimates = estimates,
      error_parameters = err_tab,
      standard_errors = stats::setNames(se[seq_len(k)], parameters),
      covariance = cov_theta,
      objective = final$obj,
      objective_type = if (ml) "-2LL" else "ssr",
      convergence = opt$convergence,
      iterations = opt$iterations,
      predictions = pred,
      residuals = data.frame(
        residual = resid,
        weighted = sqrt(d$weight) * resid
      ),
      n_obs = n,
      n_parameters = k + if (ml) length(err_ids) else 0L,
      diagnostics = list(
        covariance_status = status,
        message = opt$message,
        at_bound = parameters[at_bound],
        evaluations = opt$evaluations,
        method = method,
        error_model = emodel
      ),
      model = fitted_model
    ),
    class = "qsp_fit"
  )
}

qsp_fit_data <- function(data) {
  if (!is.data.frame(data)) {
    qsp_abort("`data` must be a data frame.")
  }
  # `output` is accepted as the name used by simulate(outputs = ).
  if ("output" %in% names(data) && !"observable" %in% names(data)) {
    names(data)[names(data) == "output"] <- "observable"
  }
  required <- c("time", "observable", "value")
  missing <- setdiff(required, names(data))
  if (length(missing) > 0L) {
    qsp_abort(sprintf("`data` needs the column '%s'.", missing[1]))
  }
  extra <- setdiff(names(data), c(required, "id", "weight", "unit", "lloq"))
  if (length(extra) > 0L) {
    qsp_abort(sprintf(
      "Column '%s' is not supported (allowed: time, observable, value, id, weight, unit, lloq).",
      extra[1]
    ))
  }
  d <- data.frame(
    id = if ("id" %in% names(data)) data$id else rep(1L, nrow(data)),
    time = data$time,
    observable = as.character(data$observable),
    value = data$value,
    weight = if ("weight" %in% names(data)) data$weight else rep(1, nrow(data)),
    lloq = if ("lloq" %in% names(data)) {
      data$lloq
    } else {
      rep(NA_real_, nrow(data))
    },
    unit = if ("unit" %in% names(data)) {
      as.character(data$unit)
    } else {
      rep(NA_character_, nrow(data))
    },
    stringsAsFactors = FALSE
  )
  if (nrow(d) == 0L) {
    qsp_abort("`data` has no rows.")
  }
  if (
    !is.numeric(d$time) ||
      anyNA(d$time) ||
      any(!is.finite(d$time)) ||
      any(d$time < 0)
  ) {
    qsp_abort("`time` must be finite and non-negative.")
  }
  if (!is.numeric(d$value) || any(is.infinite(d$value))) {
    qsp_abort("`value` must be numeric and finite (or NA for a censored row).")
  }
  if (
    !is.numeric(d$lloq) ||
      any(is.infinite(d$lloq)) ||
      any(d$lloq < 0, na.rm = TRUE)
  ) {
    qsp_abort("`lloq` must be a non-negative number or NA.")
  }
  d$cens <- !is.na(d$lloq) & (is.na(d$value) | d$value < d$lloq)
  if (any(is.na(d$value) & !d$cens)) {
    qsp_abort(
      "`value` is NA in a row without `lloq`; give `lloq` to mark it as censored."
    )
  }
  if (
    !is.numeric(d$weight) ||
      anyNA(d$weight) ||
      any(!is.finite(d$weight)) ||
      any(d$weight <= 0)
  ) {
    qsp_abort("`weight` must be positive and finite.")
  }
  if (anyNA(d$id)) {
    qsp_abort("`id` must not contain missing values.")
  }
  d
}

# Converts value and lloq from the row's unit to the unit of the output.
qsp_fit_convert_units <- function(model, d) {
  if (all(is.na(d$unit))) {
    return(d)
  }
  obs <- unique(d$observable)
  units <- qsp_resolve_outputs(model, obs)$units
  for (o in obs) {
    rows <- which(d$observable == o & !is.na(d$unit))
    for (u in unique(d$unit[rows])) {
      r <- rows[d$unit[rows] == u]
      factor <- tryCatch(qsp_unit_factor(u, units[[o]]), error = function(e) {
        qsp_abort(
          sprintf(
            "The unit '%s' of '%s' cannot be converted to the unit of the output ('%s'): %s",
            u,
            o,
            units[[o]],
            conditionMessage(e)
          ),
          class = "qspforge_validation_error"
        )
      })
      d$value[r] <- d$value[r] * factor
      d$lloq[r] <- d$lloq[r] * factor
    }
  }
  d
}

qsp_fit_control <- function(control) {
  defaults <- list(
    iter_max = 200L,
    eval_max = 300L,
    rel_tol = 1e-10,
    x_tol = 1.5e-8,
    trace = 0L
  )
  if (!is.list(control)) {
    qsp_abort("`control` must be a list.")
  }
  bad <- setdiff(names(control), names(defaults))
  if (length(bad) > 0L) {
    qsp_abort(sprintf(
      "Unknown control key '%s' (allowed: %s).",
      bad[1],
      paste(names(defaults), collapse = ", ")
    ))
  }
  utils::modifyList(defaults, control)
}

qsp_fit_bounds <- function(bounds, parameters, start) {
  lower <- stats::setNames(rep(-Inf, length(parameters)), parameters)
  upper <- stats::setNames(rep(Inf, length(parameters)), parameters)
  if (!is.null(bounds)) {
    if (!is.list(bounds) || !all(names(bounds) %in% c("lower", "upper"))) {
      qsp_abort("`bounds` must be NULL or list(lower = ..., upper = ...).")
    }
    for (side in c("lower", "upper")) {
      v <- bounds[[side]]
      if (is.null(v)) {
        next
      }
      if (
        !is.numeric(v) || is.null(names(v)) || !all(names(v) %in% parameters)
      ) {
        qsp_abort(sprintf(
          "`bounds$%s` must be a named numeric vector with names from `parameters`.",
          side
        ))
      }
      if (side == "lower") lower[names(v)] <- v else upper[names(v)] <- v
    }
  }
  if (any(lower >= upper)) {
    qsp_abort("Lower bounds must be smaller than upper bounds.")
  }
  if (any(start < lower | start > upper)) {
    qsp_abort(sprintf(
      "The start value of '%s' is outside its bounds.",
      parameters[which(start < lower | start > upper)[1]]
    ))
  }
  list(lower = lower, upper = upper)
}

qsp_fit_error_models <- function(error_model, observables, ml) {
  allowed <- c("additive", "proportional", "combined", "lognormal")
  if (is.null(names(error_model))) {
    if (length(error_model) != 1L) {
      qsp_abort("`error_model` must be one value or named by observable.")
    }
    em <- stats::setNames(rep(error_model, length(observables)), observables)
  } else {
    em <- error_model
    missing <- setdiff(observables, names(em))
    if (length(missing) > 0L) {
      qsp_abort(sprintf(
        "`error_model` has no entry for observable '%s'.",
        missing[1]
      ))
    }
    em <- em[observables]
  }
  bad <- setdiff(em, allowed)
  if (length(bad) > 0L) {
    qsp_abort(sprintf("Unknown error model '%s'.", bad[1]))
  }
  if (!ml && any(em %in% c("proportional", "combined"))) {
    qsp_abort(
      "Least squares supports only the additive and lognormal error models.",
      suggestion = "Use method = \"maximum_likelihood\"."
    )
  }
  em
}

qsp_fit_doses <- function(dose, ids) {
  ids <- as.character(ids)
  per_subject <- is.list(dose) &&
    !inherits(dose, "qsp_dose") &&
    length(dose) > 0L &&
    !is.null(names(dose)) &&
    any(names(dose) != "")
  if (!per_subject) {
    out <- rep(list(dose), length(ids))
    names(out) <- ids
    return(out)
  }
  if (!all(ids %in% names(dose))) {
    qsp_abort(sprintf(
      "No dose is given for subject %s.",
      setdiff(ids, names(dose))[1]
    ))
  }
  extra <- setdiff(names(dose), ids)
  if (length(extra) > 0L) {
    qsp_abort(sprintf(
      "`dose` names '%s', which is not a subject ID in `data`.",
      extra[1]
    ))
  }
  dose[ids]
}

# Per-subject covariate values as a list (by subject ID) of variant lists.
qsp_fit_covariates <- function(model, covariates, ids, parameters) {
  ids <- as.character(ids)
  out <- stats::setNames(rep(list(list()), length(ids)), ids)
  if (is.null(covariates)) {
    return(out)
  }
  if (!is.data.frame(covariates) || !"id" %in% names(covariates)) {
    qsp_abort("`covariates` must be a data frame with a column `id`.")
  }
  cols <- setdiff(names(covariates), "id")
  if (length(cols) == 0L) {
    return(out)
  }
  both <- intersect(cols, parameters)
  if (length(both) > 0L) {
    qsp_abort(sprintf(
      "'%s' is both a covariate and an estimated parameter.",
      both[1]
    ))
  }
  if (anyDuplicated(covariates$id)) {
    qsp_abort(sprintf(
      "Subject %s has more than one row in `covariates`.",
      format(covariates$id[anyDuplicated(covariates$id)])
    ))
  }
  missing <- setdiff(ids, as.character(covariates$id))
  if (length(missing) > 0L) {
    qsp_abort(sprintf("No covariates are given for subject %s.", missing[1]))
  }
  for (cv in cols) {
    v <- covariates[[cv]]
    if (!is.numeric(v) || anyNA(v) || any(!is.finite(v))) {
      qsp_abort(sprintf("Covariate '%s' must be numeric and finite.", cv))
    }
  }
  rows <- match(ids, as.character(covariates$id))
  for (i in seq_along(ids)) {
    vals <- unlist(covariates[rows[i], cols, drop = FALSE])
    out[[i]] <- list(variant(
      parameters = stats::setNames(as.double(vals), cols)
    ))
  }
  qsp_check_variants(model, out[[1]])
  out
}

qsp_fit_error_start <- function(d, f, emodel, err_ids) {
  out <- numeric()
  for (o in names(emodel)) {
    rows <- d$observable == o
    add <- sqrt(mean((d$value[rows] - f[rows])^2))
    prop <- sqrt(mean(((d$value[rows] - f[rows]) / f[rows])^2))
    lg <- sqrt(mean((log(d$value[rows]) - log(f[rows]))^2))
    v <- switch(
      emodel[[o]],
      additive = add,
      proportional = prop,
      combined = c(add, prop) / sqrt(2),
      lognormal = lg
    )
    if (any(!is.finite(v)) || any(v <= 0)) {
      qsp_abort(sprintf(
        "The residuals of '%s' at the start values are zero or not finite; error parameters cannot be started.",
        o
      ))
    }
    out <- c(out, v)
  }
  stats::setNames(out, err_ids)
}

# Objective and gradient (spec 04 §4.1.4). x = c(theta, log error parameters).
# Censored rows (below lloq) contribute -2 log P(Y < lloq) (M3 method).
qsp_fit_objective <- function(d, p, x, k, ml, emodel, err_ids) {
  f <- p$f
  J <- p$J
  w <- d$weight
  ln <- d$error_model == "lognormal"
  cens <- d$cens
  if (any(!is.finite(f)) || any(ln & f <= 0)) {
    return(list(obj = Inf, grad = rep(0, length(x))))
  }
  y <- d$value
  y[cens] <- 1 # placeholder; censored rows are masked below
  r <- ifelse(ln, log(y) - log(f), y - f)
  dr <- J * ifelse(ln, -1 / f, -1) # d r / d theta, rows x k
  if (!ml) {
    ssr <- sum(w * r^2)
    return(list(
      obj = ssr,
      grad = c(2 * colSums(w * r * dr)),
      ssr = ssr,
      f = f,
      J = J
    ))
  }
  par <- exp(x[-seq_len(k)])
  names(par) <- err_ids
  a <- rep(0, nrow(d))
  b <- rep(0, nrow(d))
  s <- rep(0, nrow(d))
  for (o in names(emodel)) {
    rows <- d$observable == o
    if (emodel[[o]] %in% c("additive", "combined")) {
      a[rows] <- par[[paste0(o, ":a")]]
    }
    if (emodel[[o]] %in% c("proportional", "combined")) {
      b[rows] <- par[[paste0(o, ":b")]]
    }
    if (emodel[[o]] == "lognormal") s[rows] <- par[[paste0(o, ":sigma")]]
  }
  V <- ifelse(ln, s^2 / w, (a^2 + b^2 * f^2) / w)
  dV <- (2 * b^2 * f / w) * J # d V / d theta for the variance models
  dV[ln, ] <- 0
  # d V / d (log error parameter) for the given rows
  dVphi <- function(kind, rows) {
    switch(
      kind,
      a = 2 * a[rows]^2 / w[rows],
      b = 2 * b[rows]^2 * f[rows]^2 / w[rows],
      sigma = 2 * V[rows]
    )
  }
  keep <- !cens
  common <- 1 / V - r^2 / V^2
  obj <- sum((log(2 * pi * V) + r^2 / V)[keep]) +
    2 * sum(log(d$value[ln & keep]))
  grad_theta <- colSums((common * dV)[keep, , drop = FALSE]) +
    colSums(((2 * r / V) * dr)[keep, , drop = FALSE])
  grad_err <- numeric(length(err_ids))
  for (j in seq_along(err_ids)) {
    o <- sub(":.*$", "", err_ids[j])
    kind <- sub("^.*:", "", err_ids[j])
    rows <- d$observable == o
    grad_err[j] <- sum((common[rows] * dVphi(kind, rows))[keep[rows]])
  }
  if (any(cens)) {
    sd_ <- sqrt(V)
    mu <- ifelse(ln, log(f), f)
    lim <- ifelse(ln, log(pmax(d$lloq, .Machine$double.xmin)), d$lloq)
    z <- (lim - mu) / sd_
    lp <- stats::pnorm(z, log.p = TRUE)
    obj <- obj - 2 * sum(lp[cens])
    ratio <- exp(stats::dnorm(z, log = TRUE) - lp) # phi(z) / Phi(z)
    dmu <- J * ifelse(ln, 1 / f, 1)
    dsd <- dV / (2 * sd_)
    dz <- (-dmu * sd_ - (lim - mu) * dsd) / sd_^2
    grad_theta <- grad_theta - 2 * colSums((ratio * dz)[cens, , drop = FALSE])
    for (j in seq_along(err_ids)) {
      o <- sub(":.*$", "", err_ids[j])
      kind <- sub("^.*:", "", err_ids[j])
      rows <- which(d$observable == o & cens)
      if (length(rows) == 0L) {
        next
      }
      dsd_phi <- dVphi(kind, rows) / (2 * sd_[rows])
      dz_phi <- -(lim[rows] - mu[rows]) * dsd_phi / sd_[rows]^2
      grad_err[j] <- grad_err[j] - 2 * sum(ratio[rows] * dz_phi)
    }
  }
  list(obj = obj, grad = c(grad_theta, grad_err), f = f, J = J)
}

qsp_fit_jacobian <- function(d, f, J) {
  ln <- d$error_model == "lognormal"
  J <- J * ifelse(ln, 1 / f, 1)
  sqrt(d$weight) * J
}

# Inverse of a symmetric matrix; NULL if singular (condition number > 1e12).
qsp_fit_invert <- function(m, scale) {
  if (any(!is.finite(m))) {
    return(NULL)
  }
  ev <- tryCatch(
    eigen(m, symmetric = TRUE, only.values = TRUE)$values,
    error = function(e) NULL
  )
  if (is.null(ev) || min(ev) <= 0 || max(ev) / min(ev) > 1e12) {
    return(NULL)
  }
  inv <- tryCatch(solve(m), error = function(e) NULL)
  if (is.null(inv)) NULL else scale(inv)
}

#' @export
print.qsp_fit <- function(x, ...) {
  qsp_check_dots_empty(...)
  cat("<qsp_fit> ", x$model$name, " (", x$diagnostics$method, ")\n", sep = "")
  cat(
    "  ",
    x$n_obs,
    " observations, ",
    x$n_parameters,
    " parameters; ",
    x$objective_type,
    " = ",
    format(x$objective, digits = 6),
    "; ",
    if (x$convergence == 0) "converged" else "NOT converged",
    " in ",
    x$iterations,
    " iterations\n",
    sep = ""
  )
  print(
    x$estimates[, c("parameter", "estimate", "se", "lower_ci", "upper_ci")],
    row.names = FALSE,
    digits = 4
  )
  if (!is.null(x$error_parameters)) {
    cat("error parameters:\n")
    print(
      x$error_parameters[, c("parameter", "estimate")],
      row.names = FALSE,
      digits = 4
    )
  }
  if (x$diagnostics$covariance_status != "ok") {
    cat("  covariance: ", x$diagnostics$covariance_status, "\n", sep = "")
  }
  invisible(x)
}
