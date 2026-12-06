fit_data <- function(noise = 0, seed = 1, times = c(0.5, 1, 2, 4, 8, 12, 24)) {
  m <- pk_model()
  d <- dose("A1", 100, "mg")
  truth <- c(CL = 5, V1 = 20)
  r <- simulate(
    m,
    dose = d,
    times = times,
    outputs = "Cc",
    variant = variant(parameters = truth)
  )
  set.seed(seed)
  y <- unname(r$values[, "Cc"])
  list(
    m = m,
    d = d,
    truth = truth,
    times = times,
    y = y,
    obs = data.frame(
      time = times,
      observable = "Cc",
      value = y * (1 + noise * rnorm(length(y)))
    )
  )
}

test_that("least squares recovers the parameters and agrees with nls", {
  z <- fit_data(noise = 0.05)
  start <- variant(parameters = c(CL = 3, V1 = 30))
  f <- fit(z$m, z$obs, parameters = c("CL", "V1"), dose = z$d, variant = start)
  expect_identical(f$convergence, 0L)
  nl <- nls(
    value ~ 100 / V * exp(-CL / V * time),
    data = z$obs,
    start = list(CL = 3, V = 30)
  )
  expect_equal(f$estimates$estimate, unname(coef(nl)), tolerance = 1e-5)
  expect_equal(
    f$estimates$se,
    unname(summary(nl)$coefficients[, "Std. Error"]),
    tolerance = 1e-3
  )
  expect_equal(f$objective, sum(residuals(nl)^2), tolerance = 1e-6)
  expect_identical(f$objective_type, "ssr")
  exact <- fit_data(noise = 0)
  g <- fit(
    exact$m,
    exact$obs,
    parameters = c("CL", "V1"),
    dose = exact$d,
    variant = start
  )
  expect_equal(g$estimates$estimate, c(5, 20), tolerance = 1e-5)
})

test_that("maximum likelihood with an additive error equals least squares", {
  z <- fit_data(noise = 0.05)
  start <- variant(parameters = c(CL = 3, V1 = 30))
  ls <- fit(z$m, z$obs, parameters = c("CL", "V1"), dose = z$d, variant = start)
  ml <- fit(
    z$m,
    z$obs,
    parameters = c("CL", "V1"),
    dose = z$d,
    variant = start,
    method = "maximum_likelihood"
  )
  expect_equal(ml$estimates$estimate, ls$estimates$estimate, tolerance = 1e-4)
  expect_equal(
    ml$error_parameters$estimate,
    sqrt(ls$objective / nrow(z$obs)),
    tolerance = 1e-4
  )
  expect_identical(ml$objective_type, "-2LL")
})

test_that("maximum likelihood with a proportional error matches a derivative-free optimum", {
  z <- fit_data(noise = 0.1, seed = 3)
  start <- variant(parameters = c(CL = 3, V1 = 30))
  ml <- fit(
    z$m,
    z$obs,
    parameters = c("CL", "V1"),
    dose = z$d,
    variant = start,
    method = "maximum_likelihood",
    error_model = "proportional"
  )
  nll <- function(x) {
    f <- 100 / x[2] * exp(-x[1] / x[2] * z$obs$time)
    v <- (exp(x[3]) * f)^2
    sum(log(2 * pi * v) + (z$obs$value - f)^2 / v)
  }
  o <- optim(
    c(5, 20, log(0.1)),
    nll,
    method = "Nelder-Mead",
    control = list(reltol = 1e-14, maxit = 5000)
  )
  expect_equal(ml$objective, o$value, tolerance = 1e-6)
  expect_equal(ml$estimates$estimate, o$par[1:2], tolerance = 1e-3)
  expect_equal(ml$error_parameters$estimate, exp(o$par[3]), tolerance = 1e-3)
})

test_that("several subjects, weights, bounds and clear errors", {
  m <- pk_model()
  times <- c(1, 4, 12)
  rows <- lapply(1:2, function(i) {
    r <- simulate(
      m,
      dose = dose("A1", 100 * i, "mg"),
      times = times,
      outputs = "Cc",
      variant = variant(parameters = c(CL = 5, V1 = 20))
    )
    data.frame(
      id = i,
      time = times,
      observable = "Cc",
      value = unname(r$values[, "Cc"])
    )
  })
  d <- do.call(rbind, rows)
  doses <- list(`1` = dose("A1", 100, "mg"), `2` = dose("A1", 200, "mg"))
  f <- fit(
    m,
    d,
    parameters = c("CL", "V1"),
    dose = doses,
    variant = variant(parameters = c(CL = 3, V1 = 30))
  )
  expect_equal(f$estimates$estimate, c(5, 20), tolerance = 1e-4)
  b <- fit(
    m,
    d,
    parameters = c("CL", "V1"),
    dose = doses,
    variant = variant(parameters = c(CL = 3, V1 = 30)),
    bounds = list(upper = c(CL = 4))
  )
  expect_true("CL" %in% b$diagnostics$at_bound)
  expect_error(
    fit(
      m,
      d,
      parameters = "CL",
      dose = doses,
      bounds = list(lower = c(CL = 9))
    ),
    "outside its bounds"
  )
  expect_error(fit(m, d, parameters = "XX", dose = doses), "Unknown parameter")
  expect_error(
    fit(m, cbind(d, extra = 0), parameters = "CL", dose = doses),
    "not supported"
  )
  expect_error(
    fit(m, d, parameters = "CL", dose = doses, error_model = "proportional"),
    "maximum_likelihood"
  )
  expect_error(
    fit(m, d, parameters = "CL", dose = doses, method = "foce"),
    "not available"
  )
  expect_error(
    fit(m, d, parameters = "CL", dose = doses, control = list(foo = 1)),
    "Unknown control"
  )
  expect_error(
    fit(m, d, parameters = "CL", dose = list(`1` = dose("A1", 1, "mg"))),
    "No dose"
  )
})

test_that("units are converted to the output unit", {
  z <- fit_data(noise = 0.02, seed = 5)
  start <- variant(parameters = c(CL = 3, V1 = 30))
  a <- fit(z$m, z$obs, parameters = c("CL", "V1"), dose = z$d, variant = start)
  mixed <- z$obs
  mixed$unit <- rep(c("mg/L", "ug/L"), length.out = nrow(mixed))
  mixed$value <- ifelse(mixed$unit == "ug/L", mixed$value * 1000, mixed$value)
  b <- fit(z$m, mixed, parameters = c("CL", "V1"), dose = z$d, variant = start)
  expect_equal(b$estimates$estimate, a$estimates$estimate, tolerance = 1e-6)
  mixed$unit[1] <- "h"
  expect_error(
    fit(z$m, mixed, parameters = c("CL", "V1"), dose = z$d, variant = start),
    "cannot be converted"
  )
})

test_that("censored rows use the M3 likelihood", {
  z <- fit_data(noise = 0.1, seed = 7)
  obs <- z$obs
  lloq <- 0.25
  obs$lloq <- lloq
  cens <- obs$value < lloq
  expect_gt(sum(cens), 0)
  obs$value[cens] <- NA
  start <- variant(parameters = c(CL = 3, V1 = 30))
  expect_error(
    fit(z$m, obs, parameters = c("CL", "V1"), dose = z$d, variant = start),
    "maximum_likelihood"
  )
  ml <- fit(
    z$m,
    obs,
    parameters = c("CL", "V1"),
    dose = z$d,
    variant = start,
    method = "maximum_likelihood",
    error_model = "proportional"
  )
  expect_identical(ml$convergence, 0L)
  nll <- function(x) {
    f <- 100 / x[2] * exp(-x[1] / x[2] * z$obs$time)
    sd_ <- exp(x[3]) * f
    y <- z$obs$value
    unc <- sum(
      log(2 * pi * sd_[!cens]^2) + ((y[!cens] - f[!cens]) / sd_[!cens])^2
    )
    unc - 2 * sum(pnorm((lloq - f[cens]) / sd_[cens], log.p = TRUE))
  }
  o <- optim(
    c(5, 20, log(0.1)),
    nll,
    method = "Nelder-Mead",
    control = list(reltol = 1e-14, maxit = 5000)
  )
  expect_equal(ml$objective, o$value, tolerance = 1e-6)
  expect_equal(ml$estimates$estimate, o$par[1:2], tolerance = 2e-3)
  expect_true(all(is.na(ml$residuals$residual[cens])))
  expect_identical(sum(ml$predictions$cens), sum(cens))
  # a value below lloq is censored even when it is given
  obs2 <- z$obs
  obs2$lloq <- lloq
  ml2 <- fit(
    z$m,
    obs2,
    parameters = c("CL", "V1"),
    dose = z$d,
    variant = start,
    method = "maximum_likelihood",
    error_model = "proportional"
  )
  expect_equal(ml2$objective, ml$objective, tolerance = 1e-8)
  expect_error(
    fit(
      z$m,
      transform(z$obs, value = ifelse(time > 20, NA, value)),
      parameters = "CL",
      dose = z$d,
      method = "maximum_likelihood"
    ),
    "without `lloq`"
  )
})

test_that("the censored lognormal objective gradient matches finite differences", {
  z <- fit_data(noise = 0.1, seed = 9)
  obs <- z$obs
  obs$lloq <- 0.3
  d <- qspforge:::qsp_fit_data(obs)
  d$error_model <- "lognormal"
  em <- c(Cc = "lognormal")
  pred <- function(th) {
    s <- sensitivity(
      z$m,
      c("CL", "V1"),
      outputs = "Cc",
      times = z$times,
      dose = z$d,
      variant = variant(parameters = c(CL = th[1], V1 = th[2])),
      rtol = 1e-11,
      atol = 1e-13
    )
    list(
      f = unname(s$outputs_values[, "Cc"]),
      J = matrix(s$values[, "Cc", ], length(z$times), 2)
    )
  }
  obj <- function(x) {
    qspforge:::qsp_fit_objective(d, pred(x[1:2]), x, 2, TRUE, em, "Cc:sigma")
  }
  x <- c(4.6, 21, log(0.2))
  expect_gt(sum(d$cens), 0)
  g <- obj(x)$grad
  num <- vapply(
    1:3,
    function(i) {
      h <- 1e-5 * max(1, abs(x[i]))
      xp <- x
      xm <- x
      xp[i] <- x[i] + h
      xm[i] <- x[i] - h
      (obj(xp)$obj - obj(xm)$obj) / (2 * h)
    },
    numeric(1)
  )
  expect_equal(g, num, tolerance = 1e-5)
})
