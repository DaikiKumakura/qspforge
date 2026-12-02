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
#'   `>= 0`), `observable` (an output name as in [simulate()]) and `value`
#'   (in the unit of that output). Optional columns: `id` (subject; without
#'   it all rows are one subject) and `weight` (positive, default 1).
#'   Other columns, including `unit` and `lloq`, are not supported in this
#'   version and are an error.
#' @param parameters Character vector of the parameter IDs to estimate. The
#'   start values are the model values after `variant`.
#' @param dose `NULL`, a [dose()] or list of doses shared by all subjects,
#'   or a named list with one element per subject ID (each a dose or a
#'   list of doses).
#' @param variant `NULL`, a [variant()] or a list of them, applied before
#'   estimation.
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
#'   covariance is the inverse Hessian of `-log L`. A singular covariance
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
  method = "least_squares",
  bounds = NULL,
  error_model = "additive",
  control = list(),
  ...
) {
  qsp_check_dots_empty(...)
  model <- object
  if (method %in% c("fo", "foce", "focei", "saem", "laplace", "agq")) {
    qsp_abort(sprintf("Method \"%s\" (population estimation) is not available in this version of qspforge.",
                      method), class = "qspforge_backend_error")
  }
  qsp_check_choice(method, "method", c("least_squares", "maximum_likelihood"))
  ml <- method == "maximum_likelihood"
  if (!is.character(parameters) || length(parameters) == 0L || anyNA(parameters)) {
    qsp_abort("`parameters` must be a character vector of parameter IDs.")
  }
  if (anyDuplicated(parameters)) {
    qsp_abort(sprintf("Parameter '%s' is given twice.", parameters[anyDuplicated(parameters)]))
  }
  unknown <- setdiff(parameters, names(model$parameters))
  if (length(unknown) > 0L) {
    qsp_abort(sprintf("Unknown parameter '%s'.", unknown[1]), class = "qspforge_validation_error")
  }
  d <- qsp_fit_data(data)
  variants <- qsp_as_variant_list(variant)
  merged <- qsp_merge_variants(variants)
  start <- vapply(parameters, function(id) {
    if (id %in% names(merged$parameters)) merged$parameters[[id]] else model$parameters[[id]]$value
  }, numeric(1))
  qsp_check_variants(model, c(variants, list(variant(parameters = start))))
  ctl <- qsp_fit_control(control)
  bnd <- qsp_fit_bounds(bounds, parameters, start)
  emodel <- qsp_fit_error_models(error_model, unique(d$observable), ml)
  d$error_model <- emodel[d$observable]
  dose_by_id <- qsp_fit_doses(dose, unique(d$id))
  k <- length(parameters)
  if (any(d$error_model == "lognormal" & d$value <= 0)) {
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
      s <- sensitivity(model, parameters, outputs = obs, times = times,
                       dose = dose_by_id[[as.character(sid)]],
                       variant = c(variants, list(variant(parameters = theta))),
                       rtol = 1e-12, atol = 1e-14)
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
      switch(emodel[[o]], additive = paste0(o, ":a"), proportional = paste0(o, ":b"),
             combined = c(paste0(o, ":a"), paste0(o, ":b")), lognormal = paste0(o, ":sigma"))
    }))
  }
  p0 <- predict_at(start)
  if (any(!is.finite(p0$f))) qsp_abort("The model gives non-finite predictions at the start values.")
  err0 <- NULL
  if (ml) err0 <- qsp_fit_error_start(d, p0$f, emodel, err_ids)
  x0 <- c(start, if (ml) log(err0))

  cache <- new.env(parent = emptyenv())
  eval_at <- function(x) {
    key <- paste(format(x, digits = 17), collapse = "|")
    if (!identical(cache$key, key)) {
      theta <- x[seq_len(k)]
      p <- tryCatch(predict_at(theta), error = function(e) NULL)
      cache$key <- key
      cache$value <- if (is.null(p)) NULL else qsp_fit_objective(d, p, x, k, ml, emodel, err_ids)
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
  opt <- stats::nlminb(x0, fn, gr, lower = lower, upper = upper,
                       control = list(iter.max = ctl$iter_max, eval.max = ctl$eval_max,
                                      rel.tol = ctl$rel_tol, x.tol = ctl$x_tol,
                                      trace = ctl$trace))
  if (opt$convergence != 0) {
    cond <- structure(class = c("qspforge_warning", "warning", "condition"),
                      list(message = sprintf("The optimiser did not converge (code %d): %s",
                                             opt$convergence, opt$message),
                           call = NULL))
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
      if (is.null(cov_t)) status <- "singular information matrix" else cov <- cov_t
    }
  } else {
    h <- stats::optimHess(xhat, fn, gr)
    cov_x <- qsp_fit_invert(h / 2, function(m) m)  # fn is -2 log L: H(-log L) = h / 2
    if (is.null(cov_x)) status <- "singular Hessian" else cov <- cov_x
  }
  se <- sqrt(pmax(diag(cov), 0))
  se[!is.finite(se)] <- NA_real_
  z <- stats::qnorm(0.975)
  at_bound <- vapply(seq_len(k), function(i) {
    isTRUE(abs(theta[[i]] - bnd$lower[[i]]) < 1e-8 * max(1, abs(theta[[i]]))) ||
      isTRUE(abs(theta[[i]] - bnd$upper[[i]]) < 1e-8 * max(1, abs(theta[[i]])))
  }, logical(1))
  estimates <- data.frame(
    parameter = parameters, estimate = unname(theta), se = se[seq_len(k)],
    lower_ci = unname(theta) - z * se[seq_len(k)], upper_ci = unname(theta) + z * se[seq_len(k)],
    start = unname(start), lower_bound = unname(bnd$lower), upper_bound = unname(bnd$upper),
    at_bound = at_bound, row.names = NULL, stringsAsFactors = FALSE
  )
  err_tab <- NULL
  if (ml) {
    est <- exp(xhat[-seq_len(k)])
    err_tab <- data.frame(parameter = err_ids, estimate = unname(est),
                          start = unname(err0), row.names = NULL,
                          stringsAsFactors = FALSE)
  }
  cov_theta <- cov[seq_len(k), seq_len(k), drop = FALSE]
  dimnames(cov_theta) <- list(parameters, parameters)
  pred <- data.frame(d[, intersect(c("id", "time", "observable", "value", "weight"), names(d))],
                     prediction = final$f, stringsAsFactors = FALSE)
  resid <- ifelse(d$error_model == "lognormal", log(d$value) - log(final$f), d$value - final$f)
  fitted_model <- model
  for (i in seq_len(k)) fitted_model$parameters[[parameters[i]]]$value <- unname(theta[i])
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
      residuals = data.frame(residual = resid, weighted = sqrt(d$weight) * resid),
      n_obs = n,
      n_parameters = k + if (ml) length(err_ids) else 0L,
      diagnostics = list(covariance_status = status, message = opt$message,
                         at_bound = parameters[at_bound], evaluations = opt$evaluations,
                         method = method, error_model = emodel),
      model = fitted_model
    ),
    class = "qsp_fit"
  )
}

qsp_fit_data <- function(data) {
  if (!is.data.frame(data)) qsp_abort("`data` must be a data frame.")
  required <- c("time", "observable", "value")
  missing <- setdiff(required, names(data))
  if (length(missing) > 0L) qsp_abort(sprintf("`data` needs the column '%s'.", missing[1]))
  extra <- setdiff(names(data), c(required, "id", "weight"))
  if (length(extra) > 0L) {
    qsp_abort(sprintf("Column '%s' is not supported in this version (allowed: time, observable, value, id, weight).",
                      extra[1]))
  }
  d <- data.frame(
    id = if ("id" %in% names(data)) data$id else rep(1L, nrow(data)),
    time = data$time, observable = as.character(data$observable),
    value = data$value,
    weight = if ("weight" %in% names(data)) data$weight else rep(1, nrow(data)),
    stringsAsFactors = FALSE
  )
  if (nrow(d) == 0L) qsp_abort("`data` has no rows.")
  if (!is.numeric(d$time) || anyNA(d$time) || any(!is.finite(d$time)) || any(d$time < 0)) {
    qsp_abort("`time` must be finite and non-negative.")
  }
  if (!is.numeric(d$value) || anyNA(d$value) || any(!is.finite(d$value))) {
    qsp_abort("`value` must be numeric and finite (censored values are not supported in this version).")
  }
  if (!is.numeric(d$weight) || anyNA(d$weight) || any(!is.finite(d$weight)) || any(d$weight <= 0)) {
    qsp_abort("`weight` must be positive and finite.")
  }
  if (anyNA(d$id)) qsp_abort("`id` must not contain missing values.")
  d
}

qsp_fit_control <- function(control) {
  defaults <- list(iter_max = 200L, eval_max = 300L, rel_tol = 1e-10, x_tol = 1.5e-8, trace = 0L)
  if (!is.list(control)) qsp_abort("`control` must be a list.")
  bad <- setdiff(names(control), names(defaults))
  if (length(bad) > 0L) {
    qsp_abort(sprintf("Unknown control key '%s' (allowed: %s).", bad[1],
                      paste(names(defaults), collapse = ", ")))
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
      if (is.null(v)) next
      if (!is.numeric(v) || is.null(names(v)) || !all(names(v) %in% parameters)) {
        qsp_abort(sprintf("`bounds$%s` must be a named numeric vector with names from `parameters`.", side))
      }
      if (side == "lower") lower[names(v)] <- v else upper[names(v)] <- v
    }
  }
  if (any(lower >= upper)) qsp_abort("Lower bounds must be smaller than upper bounds.")
  if (any(start < lower | start > upper)) {
    qsp_abort(sprintf("The start value of '%s' is outside its bounds.",
                      parameters[which(start < lower | start > upper)[1]]))
  }
  list(lower = lower, upper = upper)
}

qsp_fit_error_models <- function(error_model, observables, ml) {
  allowed <- c("additive", "proportional", "combined", "lognormal")
  if (is.null(names(error_model))) {
    if (length(error_model) != 1L) qsp_abort("`error_model` must be one value or named by observable.")
    em <- stats::setNames(rep(error_model, length(observables)), observables)
  } else {
    em <- error_model
    missing <- setdiff(observables, names(em))
    if (length(missing) > 0L) qsp_abort(sprintf("`error_model` has no entry for observable '%s'.", missing[1]))
    em <- em[observables]
  }
  bad <- setdiff(em, allowed)
  if (length(bad) > 0L) qsp_abort(sprintf("Unknown error model '%s'.", bad[1]))
  if (!ml && any(em %in% c("proportional", "combined"))) {
    qsp_abort("Least squares supports only the additive and lognormal error models.",
              suggestion = "Use method = \"maximum_likelihood\".")
  }
  em
}

qsp_fit_doses <- function(dose, ids) {
  ids <- as.character(ids)
  per_subject <- is.list(dose) && !inherits(dose, "qsp_dose") && length(dose) > 0L &&
    !is.null(names(dose)) && any(names(dose) != "")
  if (!per_subject) {
    out <- rep(list(dose), length(ids))
    names(out) <- ids
    return(out)
  }
  if (!all(ids %in% names(dose))) {
    qsp_abort(sprintf("No dose is given for subject %s.", setdiff(ids, names(dose))[1]))
  }
  extra <- setdiff(names(dose), ids)
  if (length(extra) > 0L) qsp_abort(sprintf("`dose` names '%s', which is not a subject ID in `data`.", extra[1]))
  dose[ids]
}

qsp_fit_error_start <- function(d, f, emodel, err_ids) {
  out <- numeric()
  for (o in names(emodel)) {
    rows <- d$observable == o
    add <- sqrt(mean((d$value[rows] - f[rows])^2))
    prop <- sqrt(mean(((d$value[rows] - f[rows]) / f[rows])^2))
    lg <- sqrt(mean((log(d$value[rows]) - log(f[rows]))^2))
    v <- switch(emodel[[o]], additive = add, proportional = prop,
                combined = c(add, prop) / sqrt(2), lognormal = lg)
    if (any(!is.finite(v)) || any(v <= 0)) {
      qsp_abort(sprintf("The residuals of '%s' at the start values are zero or not finite; error parameters cannot be started.", o))
    }
    out <- c(out, v)
  }
  stats::setNames(out, err_ids)
}

# Objective and gradient (spec 04 §4.1.4). x = c(theta, log error parameters).
qsp_fit_objective <- function(d, p, x, k, ml, emodel, err_ids) {
  f <- p$f
  J <- p$J
  w <- d$weight
  ln <- d$error_model == "lognormal"
  if (any(!is.finite(f)) || any(ln & f <= 0)) return(list(obj = Inf, grad = rep(0, length(x))))
  r <- ifelse(ln, log(d$value) - log(f), d$value - f)
  dr <- J * ifelse(ln, -1 / f, -1)       # d r / d theta, rows x k
  if (!ml) {
    ssr <- sum(w * r^2)
    return(list(obj = ssr, grad = c(2 * colSums(w * r * dr)), ssr = ssr, f = f, J = J))
  }
  par <- exp(x[-seq_len(k)])
  names(par) <- err_ids
  a <- rep(0, nrow(d)); b <- rep(0, nrow(d)); s <- rep(0, nrow(d))
  for (o in names(emodel)) {
    rows <- d$observable == o
    if (emodel[[o]] %in% c("additive", "combined")) a[rows] <- par[[paste0(o, ":a")]]
    if (emodel[[o]] %in% c("proportional", "combined")) b[rows] <- par[[paste0(o, ":b")]]
    if (emodel[[o]] == "lognormal") s[rows] <- par[[paste0(o, ":sigma")]]
  }
  V <- ifelse(ln, s^2 / w, (a^2 + b^2 * f^2) / w)
  obj <- sum(log(2 * pi * V) + r^2 / V) + 2 * sum(log(d$value[ln]))
  common <- 1 / V - r^2 / V^2
  dV <- (2 * b^2 * f / w) * J            # d V / d theta for the variance models
  dV[ln, ] <- 0
  grad_theta <- colSums(common * dV) + colSums((2 * r / V) * dr)
  grad_err <- numeric(length(err_ids))
  for (j in seq_along(err_ids)) {
    o <- sub(":.*$", "", err_ids[j]); kind <- sub("^.*:", "", err_ids[j])
    rows <- d$observable == o
    dVphi <- switch(kind, a = 2 * a[rows]^2 / w[rows], b = 2 * b[rows]^2 * f[rows]^2 / w[rows],
                    sigma = 2 * V[rows])
    grad_err[j] <- sum(common[rows] * dVphi)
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
  if (any(!is.finite(m))) return(NULL)
  ev <- tryCatch(eigen(m, symmetric = TRUE, only.values = TRUE)$values, error = function(e) NULL)
  if (is.null(ev) || min(ev) <= 0 || max(ev) / min(ev) > 1e12) return(NULL)
  inv <- tryCatch(solve(m), error = function(e) NULL)
  if (is.null(inv)) NULL else scale(inv)
}

#' @export
print.qsp_fit <- function(x, ...) {
  qsp_check_dots_empty(...)
  cat("<qsp_fit> ", x$model$name, " (", x$diagnostics$method, ")\n", sep = "")
  cat("  ", x$n_obs, " observations, ", x$n_parameters, " parameters; ",
      x$objective_type, " = ", format(x$objective, digits = 6), "; ",
      if (x$convergence == 0) "converged" else "NOT converged", " in ",
      x$iterations, " iterations\n", sep = "")
  print(x$estimates[, c("parameter", "estimate", "se", "lower_ci", "upper_ci")],
        row.names = FALSE, digits = 4)
  if (!is.null(x$error_parameters)) {
    cat("error parameters:\n")
    print(x$error_parameters[, c("parameter", "estimate")], row.names = FALSE, digits = 4)
  }
  if (x$diagnostics$covariance_status != "ok") {
    cat("  covariance: ", x$diagnostics$covariance_status, "\n", sep = "")
  }
  invisible(x)
}
