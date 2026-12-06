toy_model <- function() {
  qsp_model("toy", time_unit = "h") |>
    add_parameter("a", 0.5, "1") |>
    add_parameter("b", 0.5, "1") |>
    add_parameter("c", 0.5, "1") |>
    add_state("X", initial = 0, unit = "1") |>
    add_ode("X", "0") |>
    add_observable("Ylin", "a + 2 * b", "1") |>
    add_observable("Yint", "a * b", "1")
}
bnd <- list(lower = c(a = 0, b = 0, c = 0), upper = c(a = 1, b = 1, c = 1))

test_that("Sobol indices match the analytical values", {
  s <- sensitivity(
    toy_model(),
    c("a", "b", "c"),
    outputs = c("Ylin", "Yint"),
    times = 1,
    method = "sobol",
    bounds = bnd,
    seed = 3,
    control = list(n = 4000, n_boot = 100)
  )
  d <- as.data.frame(s)
  get <- function(o, p, col) d[[col]][d$output == o & d$parameter == p]
  # y = a + 2b: variances 1/12 and 4/12
  near <- function(x, y, tol = 0.05) expect_lt(abs(x - y), tol)
  near(get("Ylin", "a", "first_order"), 0.2)
  near(get("Ylin", "b", "first_order"), 0.8)
  near(get("Ylin", "b", "total"), 0.8)
  near(get("Ylin", "c", "total"), 0, 0.02)
  # y = a * b: first order 3/7, total 4/7
  near(get("Yint", "a", "first_order"), 3 / 7)
  near(get("Yint", "a", "total"), 4 / 7)
  # the true value lies within the bootstrap limits for the linear case
  expect_true(
    get("Ylin", "b", "first_order_lower") < 0.8 + 0.05 &&
      get("Ylin", "b", "first_order_upper") > 0.8 - 0.05
  )
  expect_true(all(d$first_order_lower <= d$first_order_upper, na.rm = TRUE))
  expect_identical(s$diagnostics$runs, 4000L * 5L)
})

test_that("global results do not depend on cores and do depend on the seed", {
  b2 <- list(lower = c(a = 0, b = 0), upper = c(a = 1, b = 1))
  run <- function(seed, cores) {
    sensitivity(
      toy_model(),
      c("a", "b"),
      outputs = "Ylin",
      times = 1,
      method = "sobol",
      bounds = b2,
      seed = seed,
      control = list(n = 200, n_boot = 20, cores = cores)
    )
  }
  a <- run(1, 1)
  b <- run(1, 4)
  c <- run(2, 1)
  expect_identical(a$indices, b$indices)
  expect_false(identical(a$indices, c$indices))
})

test_that("Morris recovers the elementary effects of a linear model", {
  s <- sensitivity(
    toy_model(),
    c("a", "b", "c"),
    outputs = "Ylin",
    times = 1,
    method = "morris",
    bounds = bnd,
    control = list(r = 15, levels = 4)
  )
  d <- as.data.frame(s)
  expect_equal(d$mu[d$parameter == "a"], 1, tolerance = 1e-8)
  expect_equal(d$mu_star[d$parameter == "b"], 2, tolerance = 1e-8)
  expect_equal(d$sigma[d$parameter == "b"], 0, tolerance = 1e-8)
  expect_equal(d$mu_star[d$parameter == "c"], 0, tolerance = 1e-8)
  expect_identical(s$diagnostics$runs, 15L * 4L)
  i <- sensitivity(
    toy_model(),
    c("a", "b"),
    outputs = "Yint",
    times = 1,
    method = "morris",
    bounds = list(lower = c(a = 0, b = 0), upper = c(a = 1, b = 1)),
    control = list(r = 40)
  )
  expect_true(all(as.data.frame(i)$sigma > 0))
})

test_that("MPGSA flags the parameters that separate the groups", {
  s <- sensitivity(
    toy_model(),
    c("a", "b", "c"),
    outputs = "Ylin",
    times = 1,
    method = "mpgsa",
    bounds = bnd,
    seed = 5,
    control = list(n = 600, classifier = "Ylin > 1.5")
  )
  d <- as.data.frame(s)
  expect_gt(
    d$ks_statistic[d$parameter == "b"],
    d$ks_statistic[d$parameter == "a"]
  )
  expect_gt(
    d$ks_statistic[d$parameter == "a"],
    d$ks_statistic[d$parameter == "c"]
  )
  expect_lt(d$p_value[d$parameter == "b"], 1e-6)
  expect_gt(d$p_value[d$parameter == "c"], 0.001)
  expect_identical(s$p_adjust, "none")
  expect_identical(s$accepted + s$rejected, 600L)
})

test_that("global methods report clear errors", {
  m <- toy_model()
  expect_error(sensitivity(m, "a", times = 1, method = "sobol"), "bounds")
  expect_error(
    sensitivity(
      m,
      "a",
      times = 1,
      method = "sobol",
      bounds = list(lower = c(a = 1), upper = c(a = 0))
    ),
    "smaller"
  )
  expect_error(
    sensitivity(
      m,
      "a",
      times = 1,
      method = "sobol",
      bounds = list(lower = c(a = 0), upper = c(a = 1)),
      control = list(foo = 1)
    ),
    "Unknown control"
  )
  expect_error(
    sensitivity(
      m,
      "a",
      times = 1,
      method = "mpgsa",
      bounds = list(lower = c(a = 0), upper = c(a = 1))
    ),
    "classifier"
  )
  expect_error(
    sensitivity(
      m,
      "a",
      outputs = "Ylin",
      times = c(1, 2),
      method = "mpgsa",
      bounds = list(lower = c(a = 0), upper = c(a = 1)),
      control = list(classifier = "Ylin > 1")
    ),
    "exactly one"
  )
  expect_error(
    sensitivity(
      m,
      "a",
      outputs = "Ylin",
      times = 1,
      method = "mpgsa",
      bounds = list(lower = c(a = 0), upper = c(a = 1)),
      control = list(classifier = "Ylin > 100")
    ),
    "accepted 0"
  )
  expect_error(
    sensitivity(
      m,
      "a",
      times = 1,
      method = "sobol",
      bounds = list(lower = c(a = 0), upper = c(a = 1)),
      control = list(sampling = "log_uniform")
    ),
    "positive lower"
  )
  expect_error(
    sensitivity(
      m,
      "a",
      times = 1,
      bounds = list(lower = c(a = 0), upper = c(a = 1))
    ),
    "only used by the global methods"
  )
})
