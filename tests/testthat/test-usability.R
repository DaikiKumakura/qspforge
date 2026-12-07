pk_model <- function() {
  qsp_model("PK", time_unit = "h") |>
    add_compartment("central", volume = 3, unit = "L") |>
    add_species("Drug", compartment = "central", initial = 0, unit = "mg/L") |>
    add_parameter("CL", value = 5, unit = "L/h") |>
    add_ode(
      target = "Drug",
      rhs = "-CL / central * Drug",
      basis = "concentration"
    )
}

test_that("pop_percentiles summarises subjects per time and output", {
  pop <- population(
    pk_model(),
    n = 40,
    parameters = list(CL = pop_lognormal(log(5), 0.3))
  )
  r <- simulate(pop, dose = dose("Drug", 100, "mg"), times = c(1, 4))
  p <- pop_percentiles(r, probs = c(0.1, 0.5, 0.9))
  expect_named(p, c("time", "output", "p10", "p50", "p90", "unit"))
  expect_equal(nrow(p), 2L)
  long <- as.data.frame(r, format = "long")
  v <- long$value[long$time == 4]
  expect_equal(p$p50[p$time == 4], stats::median(v))
  expect_true(all(p$p10 <= p$p50 & p$p50 <= p$p90))
  expect_error(pop_percentiles(r, probs = 2), "between 0 and 1")
})

test_that("fit accepts an `output` column and positive parameters get positive intervals", {
  m <- pk_model()
  truth <- as.data.frame(simulate(
    m,
    dose = dose("Drug", 100, "mg"),
    times = c(1, 2, 4, 8, 12)
  ))
  obs <- data.frame(
    time = truth$time,
    output = "Drug",
    value = as.numeric(truth$Drug) * c(1.05, 0.97, 1.02, 0.95, 1.04)
  )
  f <- fit(
    m,
    obs,
    parameters = "CL",
    dose = dose("Drug", 100, "mg"),
    bounds = list(lower = c(CL = 0))
  )
  e <- f$estimates
  expect_gt(e$lower_ci, 0)
  expect_lt(e$lower_ci, e$estimate)
  expect_gt(e$upper_ci, e$estimate)
  expect_equal(log(e$upper_ci / e$estimate), log(e$estimate / e$lower_ci))
})

test_that("a population result prints", {
  pop <- population(
    pk_model(),
    n = 3,
    parameters = list(CL = pop_lognormal(log(5), 0.3))
  )
  r <- simulate(pop, dose = dose("Drug", 100, "mg"), times = c(1, 4))
  expect_output(print(r), "3 subjects")
})

test_that("a model without ODE states simulates (SBML test suite 00029)", {
  m <- qsp_model("rules only", "h") |>
    add_compartment("c", 1, "L") |>
    add_parameter("k", 2, "1/h") |>
    add_parameter("S0", 7, "mol/L") |>
    add_species("S", "c", 0, "mol/L") |>
    add_rule("S", "S0 * exp(-k * time)", type = "assignment")
  r <- as.data.frame(simulate(m, times = c(0, 1, 2)))
  expect_equal(as.numeric(r$S), 7 * exp(-2 * c(0, 1, 2)), tolerance = 1e-12)
})
