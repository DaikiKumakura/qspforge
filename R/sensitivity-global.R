# Global sensitivity analysis (spec 04 §4.5): Sobol indices, Morris
# elementary effects and Monte Carlo filtering (MPGSA).

qsp_global_methods <- c("sobol", "morris", "mpgsa")

# Uniform draws in (0, 1) from the counter-based stream
# (seed, row, purpose): `n` draws per row, `rows` rows.
qsp_uniform_matrix <- function(seed, rows, n, purpose, first_row = 1L) {
  out <- matrix(0, length(rows), n)
  for (i in seq_along(rows)) {
    out[i, ] <- qsp_stream_uniforms(seed, rows[i], purpose, n)
  }
  out
}

# Maps unit-cube values to the bounds (uniform or log-uniform).
qsp_scale_to_bounds <- function(u, lower, upper, sampling) {
  out <- u
  for (j in seq_len(ncol(u))) {
    out[, j] <- if (sampling == "log_uniform") {
      exp(log(lower[[j]]) + u[, j] * (log(upper[[j]]) - log(lower[[j]])))
    } else {
      lower[[j]] + u[, j] * (upper[[j]] - lower[[j]])
    }
  }
  colnames(out) <- names(lower)
  out
}

qsp_global_control <- function(method, control) {
  allowed <- switch(
    method,
    sobol = c("sampling", "cores", "n", "n_boot", "conf"),
    morris = c("sampling", "cores", "r", "levels"),
    mpgsa = c("sampling", "cores", "n", "classifier")
  )
  if (!is.list(control)) {
    qsp_abort("`control` must be a list.")
  }
  bad <- setdiff(names(control), allowed)
  if (length(bad) > 0L) {
    qsp_abort(sprintf(
      "Unknown control key '%s' for method \"%s\" (allowed: %s).",
      bad[1],
      method,
      paste(allowed, collapse = ", ")
    ))
  }
  defaults <- list(
    sampling = "uniform",
    cores = 1L,
    n = 1000L,
    n_boot = 1000L,
    conf = 0.95,
    r = 20L,
    levels = 4L
  )
  ctl <- utils::modifyList(
    defaults[intersect(names(defaults), allowed)],
    control
  )
  qsp_check_choice(
    ctl$sampling,
    "control$sampling",
    c("uniform", "log_uniform")
  )
  for (key in intersect(c("n", "n_boot", "r", "levels", "cores"), names(ctl))) {
    qsp_check_number(ctl[[key]], paste0("control$", key), lower = 1)
    if (ctl[[key]] != floor(ctl[[key]])) {
      qsp_abort(sprintf("`control$%s` must be a whole number.", key))
    }
  }
  if (!is.null(ctl$levels) && ctl$levels < 2) {
    qsp_abort("`control$levels` must be at least 2.")
  }
  if (!is.null(ctl$conf)) {
    qsp_check_number(
      ctl$conf,
      "control$conf",
      lower = 0,
      lower_inclusive = FALSE,
      upper = 1,
      upper_inclusive = FALSE
    )
  }
  if (
    method == "mpgsa" &&
      (is.null(ctl$classifier) ||
        !is.character(ctl$classifier) ||
        length(ctl$classifier) != 1L)
  ) {
    qsp_abort(
      "`control$classifier` is required for method \"mpgsa\": an expression in the outputs, for example \"Drug > 5\"."
    )
  }
  ctl
}

qsp_global_bounds <- function(bounds, parameters, sampling) {
  if (!is.list(bounds) || !all(c("lower", "upper") %in% names(bounds))) {
    qsp_abort(
      "`bounds` is required for global methods: list(lower = ..., upper = ...) named by `parameters`."
    )
  }
  for (side in c("lower", "upper")) {
    v <- bounds[[side]]
    if (
      !is.numeric(v) ||
        !setequal(names(v), parameters) ||
        anyNA(v) ||
        any(!is.finite(v))
    ) {
      qsp_abort(sprintf(
        "`bounds$%s` must be a finite numeric vector named exactly by `parameters`.",
        side
      ))
    }
  }
  lower <- bounds$lower[parameters]
  upper <- bounds$upper[parameters]
  if (any(lower >= upper)) {
    qsp_abort("Lower bounds must be smaller than upper bounds.")
  }
  if (sampling == "log_uniform" && any(lower <= 0)) {
    qsp_abort("`sampling = \"log_uniform\"` needs positive lower bounds.")
  }
  list(lower = lower, upper = upper)
}

# Runs the model for each row of `x` (parameters in columns); returns an
# array [time, output, run]. `fixed` are further overrides (variants).
qsp_global_evaluate <- function(
  model,
  x,
  fixed,
  dose,
  times,
  outputs,
  solver,
  rtol,
  atol,
  cores
) {
  overrides <- x
  if (length(fixed) > 0L) {
    extra <- matrix(
      rep(fixed, each = nrow(x)),
      nrow(x),
      dimnames = list(NULL, names(fixed))
    )
    overrides <- cbind(x, extra)
  }
  tryCatch(
    qsp_simulate_many(
      model,
      overrides,
      dose,
      times,
      outputs = outputs,
      solver = solver,
      rtol = rtol,
      atol = atol,
      cores = cores
    ),
    qspforge_solver_error = function(e) {
      qsp_abort(
        sprintf("A sample failed: %s", conditionMessage(e)),
        class = "qspforge_solver_error"
      )
    }
  )
}

# Scalar outputs: one per (time, output); returns a matrix [run, scalar].
qsp_scalar_matrix <- function(arr) {
  n_t <- dim(arr)[1]
  n_o <- dim(arr)[2]
  n <- dim(arr)[3]
  m <- matrix(aperm(arr, c(3, 1, 2)), nrow = n)
  list(
    values = m,
    time = rep(seq_len(n_t), times = n_o),
    output = rep(seq_len(n_o), each = n_t)
  )
}

qsp_sobol <- function(
  model,
  parameters,
  bounds,
  ctl,
  seed,
  fixed,
  dose,
  times,
  outputs,
  solver,
  rtol,
  atol
) {
  n <- ctl$n
  k <- length(parameters)
  ua <- qsp_uniform_matrix(seed, seq_len(n), 2L * k, "global_sensitivity")
  A <- qsp_scale_to_bounds(
    ua[, seq_len(k), drop = FALSE],
    bounds$lower,
    bounds$upper,
    ctl$sampling
  )
  B <- qsp_scale_to_bounds(
    ua[, k + seq_len(k), drop = FALSE],
    bounds$lower,
    bounds$upper,
    ctl$sampling
  )
  run <- function(x) {
    qsp_scalar_matrix(qsp_global_evaluate(
      model,
      x,
      fixed,
      dose,
      times,
      outputs,
      solver,
      rtol,
      atol,
      ctl$cores
    ))
  }
  fa <- run(A)
  fb <- run(B)
  fab <- lapply(seq_len(k), function(i) {
    ab <- A
    ab[, i] <- B[, i]
    run(ab)$values
  })
  ns <- ncol(fa$values)
  estimate <- function(idx) {
    a <- fa$values[idx, , drop = FALSE]
    b <- fb$values[idx, , drop = FALSE]
    v <- apply(rbind(a, b), 2, stats::var)
    first <- total <- matrix(NA_real_, k, ns)
    for (i in seq_len(k)) {
      ab <- fab[[i]][idx, , drop = FALSE]
      first[i, ] <- colMeans(b * (ab - a)) / v # Saltelli (2010)
      total[i, ] <- 0.5 * colMeans((a - ab)^2) / v # Jansen (1999)
    }
    first[, v == 0] <- NA_real_
    total[, v == 0] <- NA_real_
    list(first = first, total = total)
  }
  est <- estimate(seq_len(n))
  boots <- vector("list", ctl$n_boot)
  for (b in seq_len(ctl$n_boot)) {
    idx <- floor(qsp_stream_uniforms(seed, b, "bootstrap", n) * n) + 1L
    boots[[b]] <- estimate(idx)
  }
  alpha <- (1 - ctl$conf) / 2
  band <- function(which, i) {
    mat <- vapply(boots, function(e) e[[which]][i, ], numeric(ns))
    mat <- matrix(mat, nrow = ns)
    apply(
      mat,
      1,
      stats::quantile,
      probs = c(alpha, 1 - alpha),
      na.rm = TRUE,
      names = FALSE
    )
  }
  rows <- list()
  for (i in seq_len(k)) {
    f_band <- band("first", i)
    t_band <- band("total", i)
    rows[[i]] <- data.frame(
      time = rep(NA_real_, ns),
      output = NA_character_,
      parameter = parameters[i],
      first_order = est$first[i, ],
      first_order_lower = f_band[1, ],
      first_order_upper = f_band[2, ],
      total = est$total[i, ],
      total_lower = t_band[1, ],
      total_upper = t_band[2, ],
      stringsAsFactors = FALSE
    )
  }
  list(indices = rows, scalar = fa, runs = as.integer(n * (k + 2L)))
}

qsp_morris <- function(
  model,
  parameters,
  bounds,
  ctl,
  seed,
  fixed,
  dose,
  times,
  outputs,
  solver,
  rtol,
  atol
) {
  k <- length(parameters)
  p <- ctl$levels
  r <- ctl$r
  delta <- p / (2 * (p - 1))
  half <- max(1L, floor(p / 2))
  points <- vector("list", r * (k + 1L))
  order_list <- vector("list", r)
  u <- qsp_uniform_matrix(seed, seq_len(r), 2L * k, "global_sensitivity")
  unit <- matrix(0, r * (k + 1L), k)
  for (t in seq_len(r)) {
    base <- floor(u[t, seq_len(k)] * half) / (p - 1) # on the lower part of the grid
    perm <- order(u[t, k + seq_len(k)]) # random order of the factors
    order_list[[t]] <- perm
    x <- base
    row0 <- (t - 1L) * (k + 1L)
    unit[row0 + 1L, ] <- x
    for (j in seq_len(k)) {
      x[perm[j]] <- x[perm[j]] + delta
      unit[row0 + 1L + j, ] <- x
    }
  }
  x <- qsp_scale_to_bounds(unit, bounds$lower, bounds$upper, ctl$sampling)
  f <- qsp_scalar_matrix(qsp_global_evaluate(
    model,
    x,
    fixed,
    dose,
    times,
    outputs,
    solver,
    rtol,
    atol,
    ctl$cores
  ))
  ns <- ncol(f$values)
  ee <- array(NA_real_, c(r, k, ns))
  for (t in seq_len(r)) {
    row0 <- (t - 1L) * (k + 1L)
    for (j in seq_len(k)) {
      i <- order_list[[t]][j]
      ee[t, i, ] <- (f$values[row0 + 1L + j, ] - f$values[row0 + j, ]) / delta
    }
  }
  rows <- list()
  for (i in seq_len(k)) {
    e <- matrix(ee[, i, ], nrow = r)
    rows[[i]] <- data.frame(
      time = rep(NA_real_, ns),
      output = NA_character_,
      parameter = parameters[i],
      mu = colMeans(e),
      mu_star = colMeans(abs(e)),
      sigma = apply(e, 2, stats::sd),
      stringsAsFactors = FALSE
    )
  }
  list(indices = rows, scalar = f, runs = as.integer(r * (k + 1L)))
}

qsp_mpgsa <- function(
  model,
  parameters,
  bounds,
  ctl,
  seed,
  fixed,
  dose,
  times,
  outputs,
  solver,
  rtol,
  atol
) {
  if (length(times) != 1L) {
    qsp_abort(
      "Method \"mpgsa\" needs exactly one output time.",
      class = "qspforge_validation_error"
    )
  }
  expr <- tryCatch(parse(text = ctl$classifier)[[1]], error = function(e) {
    qsp_abort(sprintf(
      "`control$classifier` cannot be parsed: %s",
      conditionMessage(e)
    ))
  })
  qsp_expr_parse(ctl$classifier)
  n <- ctl$n
  k <- length(parameters)
  u <- qsp_uniform_matrix(seed, seq_len(n), k, "global_sensitivity")
  x <- qsp_scale_to_bounds(u, bounds$lower, bounds$upper, ctl$sampling)
  arr <- qsp_global_evaluate(
    model,
    x,
    fixed,
    dose,
    times,
    outputs,
    solver,
    rtol,
    atol,
    ctl$cores
  )
  out_names <- dimnames(arr)[[2]]
  accepted <- vapply(
    seq_len(n),
    function(i) {
      env <- as.list(stats::setNames(arr[1, , i], out_names))
      res <- tryCatch(eval(expr, env, baseenv()), error = function(e) {
        qsp_abort(sprintf(
          "The classifier could not be evaluated: %s",
          conditionMessage(e)
        ))
      })
      if (!is.logical(res) || length(res) != 1L || is.na(res)) {
        qsp_abort("The classifier must give TRUE or FALSE for every sample.")
      }
      res
    },
    logical(1)
  )
  if (sum(accepted) == 0L || sum(!accepted) == 0L) {
    qsp_abort(sprintf(
      "The classifier accepted %d of %d samples; both groups need samples.",
      sum(accepted),
      n
    ))
  }
  rows <- lapply(seq_len(k), function(i) {
    t <- suppressWarnings(stats::ks.test(x[accepted, i], x[!accepted, i]))
    data.frame(
      parameter = parameters[i],
      ks_statistic = unname(t$statistic),
      p_value = t$p.value,
      stringsAsFactors = FALSE
    )
  })
  list(
    indices = do.call(rbind, rows),
    accepted = sum(accepted),
    rejected = sum(!accepted),
    runs = as.integer(n)
  )
}
