fit_data <- function(noise = 0, seed = 1, times = c(0.5, 1, 2, 4, 8, 12, 24)) {
  m <- pk_model()
  d <- dose("A1", 100, "mg")
  truth <- c(CL = 5, V1 = 20)
  r <- simulate(m, dose = d, times = times, outputs = "Cc",
                variant = variant(parameters = truth))
  set.seed(seed)
  y <- unname(r$values[, "Cc"])
  list(m = m, d = d, truth = truth, times = times, y = y,
       obs = data.frame(time = times, observable = "Cc",
                        value = y * (1 + noise * rnorm(length(y)))))
}

test_that("least squares recovers the parameters and agrees with nls", {
  z <- fit_data(noise = 0.05)
  start <- variant(parameters = c(CL = 3, V1 = 30))
  f <- fit(z$m, z$obs, parameters = c("CL", "V1"), dose = z$d, variant = start)
  expect_identical(f$convergence, 0L)
  nl <- nls(value ~ 100 / V * exp(-CL / V * time), data = z$obs,
            start = list(CL = 3, V = 30))
  expect_equal(f$estimates$estimate, unname(coef(nl)), tolerance = 1e-5)
  expect_equal(f$estimates$se, unname(summary(nl)$coefficients[, "Std. Error"]),
               tolerance = 1e-3)
  expect_equal(f$objective, sum(residuals(nl)^2), tolerance = 1e-6)
  expect_identical(f$objective_type, "ssr")
  exact <- fit_data(noise = 0)
  g <- fit(exact$m, exact$obs, parameters = c("CL", "V1"), dose = exact$d, variant = start)
  expect_equal(g$estimates$estimate, c(5, 20), tolerance = 1e-5)
})

test_that("maximum likelihood with an additive error equals least squares", {
  z <- fit_data(noise = 0.05)
  start <- variant(parameters = c(CL = 3, V1 = 30))
  ls <- fit(z$m, z$obs, parameters = c("CL", "V1"), dose = z$d, variant = start)
  ml <- fit(z$m, z$obs, parameters = c("CL", "V1"), dose = z$d, variant = start,
            method = "maximum_likelihood")
  expect_equal(ml$estimates$estimate, ls$estimates$estimate, tolerance = 1e-4)
  expect_equal(ml$error_parameters$estimate, sqrt(ls$objective / nrow(z$obs)),
               tolerance = 1e-4)
  expect_identical(ml$objective_type, "-2LL")
})

test_that("maximum likelihood with a proportional error matches a derivative-free optimum", {
  z <- fit_data(noise = 0.1, seed = 3)
  start <- variant(parameters = c(CL = 3, V1 = 30))
  ml <- fit(z$m, z$obs, parameters = c("CL", "V1"), dose = z$d, variant = start,
            method = "maximum_likelihood", error_model = "proportional")
  nll <- function(x) {
    f <- 100 / x[2] * exp(-x[1] / x[2] * z$obs$time)
    v <- (exp(x[3]) * f)^2
    sum(log(2 * pi * v) + (z$obs$value - f)^2 / v)
  }
  o <- optim(c(5, 20, log(0.1)), nll, method = "Nelder-Mead",
             control = list(reltol = 1e-14, maxit = 5000))
  expect_equal(ml$objective, o$value, tolerance = 1e-6)
  expect_equal(ml$estimates$estimate, o$par[1:2], tolerance = 1e-3)
  expect_equal(ml$error_parameters$estimate, exp(o$par[3]), tolerance = 1e-3)
})

test_that("several subjects, weights, bounds and clear errors", {
  m <- pk_model()
  times <- c(1, 4, 12)
  rows <- lapply(1:2, function(i) {
    r <- simulate(m, dose = dose("A1", 100 * i, "mg"), times = times, outputs = "Cc",
                  variant = variant(parameters = c(CL = 5, V1 = 20)))
    data.frame(id = i, time = times, observable = "Cc", value = unname(r$values[, "Cc"]))
  })
  d <- do.call(rbind, rows)
  doses <- list(`1` = dose("A1", 100, "mg"), `2` = dose("A1", 200, "mg"))
  f <- fit(m, d, parameters = c("CL", "V1"), dose = doses,
           variant = variant(parameters = c(CL = 3, V1 = 30)))
  expect_equal(f$estimates$estimate, c(5, 20), tolerance = 1e-4)
  b <- fit(m, d, parameters = c("CL", "V1"), dose = doses,
           variant = variant(parameters = c(CL = 3, V1 = 30)),
           bounds = list(upper = c(CL = 4)))
  expect_true("CL" %in% b$diagnostics$at_bound)
  expect_error(fit(m, d, parameters = "CL", dose = doses, bounds = list(lower = c(CL = 9))),
               "outside its bounds")
  expect_error(fit(m, d, parameters = "XX", dose = doses), "Unknown parameter")
  expect_error(fit(m, cbind(d, lloq = 0), parameters = "CL", dose = doses), "not supported")
  expect_error(fit(m, d, parameters = "CL", dose = doses, error_model = "proportional"),
               "maximum_likelihood")
  expect_error(fit(m, d, parameters = "CL", dose = doses, method = "foce"), "not available")
  expect_error(fit(m, d, parameters = "CL", dose = doses, control = list(foo = 1)), "Unknown control")
  expect_error(fit(m, d, parameters = "CL", dose = list(`1` = dose("A1", 1, "mg"))), "No dose")
})
