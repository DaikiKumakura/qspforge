pk_model <- function() {
  qsp_model("PK model", time_unit = "h") |>
    add_compartment("central", volume = 3, unit = "L") |>
    add_species("Drug", compartment = "central", initial = 0, unit = "mg/L") |>
    add_parameter("CL", value = 5, unit = "L/h") |>
    add_parameter("Vc", value = 3, unit = "L") |>
    add_ode(
      target = "Drug",
      rhs = "-CL / central * Drug",
      basis = "concentration"
    )
}

test_that("draws are reproducible and do not depend on n", {
  m <- pk_model()
  spec <- list(CL = pop_lognormal(log(5), 0.3), Vc = pop_normal(3, 0.5))
  a <- population(m, n = 10, parameters = spec, seed = 3)
  b <- population(m, n = 50, parameters = spec, seed = 3)
  c <- population(m, n = 10, parameters = spec, seed = 4)
  expect_identical(a$parameters, b$parameters[1:10, ])
  expect_false(identical(a$parameters, c$parameters))
  expect_identical(colnames(a$parameters), c("CL", "Vc"))
  expect_identical(a$subject, 1:10)
})

test_that("marginal distributions and bounds are respected", {
  m <- pk_model()
  p <- population(
    m,
    n = 4000,
    seed = 1,
    parameters = list(
      CL = pop_lognormal(log(5), 0.3),
      Vc = pop_truncated_normal(3, 1, lower = 2, upper = 3.5)
    )
  )$parameters
  expect_equal(mean(log(p[, "CL"])), log(5), tolerance = 0.02)
  expect_equal(sd(log(p[, "CL"])), 0.3, tolerance = 0.05)
  expect_true(all(p[, "Vc"] >= 2 & p[, "Vc"] <= 3.5))
  u <- population(
    m,
    n = 2000,
    seed = 2,
    parameters = list(CL = pop_uniform(1, 2))
  )$parameters
  expect_true(all(u >= 1 & u <= 2))
  f <- population(m, n = 5, parameters = list(CL = pop_fixed(7)))$parameters
  expect_identical(unname(f[, "CL"]), rep(7, 5))
})

test_that("correlations act on the underlying normals", {
  m <- pk_model()
  r <- matrix(
    c(1, 0.8, 0.8, 1),
    2,
    dimnames = list(c("CL", "Vc"), c("CL", "Vc"))
  )
  p <- population(
    m,
    n = 4000,
    seed = 1,
    correlations = r,
    parameters = list(
      CL = pop_normal(5, 1),
      Vc = pop_normal(3, 0.5)
    )
  )$parameters
  expect_equal(cor(p[, "CL"], p[, "Vc"]), 0.8, tolerance = 0.03)
  bad <- matrix(c(1, 1.2, 1.2, 1), 2, dimnames = dimnames(r))
  expect_error(
    population(
      m,
      n = 5,
      correlations = bad,
      parameters = list(
        CL = pop_normal(5, 1),
        Vc = pop_normal(3, 0.5)
      )
    ),
    "symmetric|positive"
  )
})

test_that("a data frame gives the values directly; errors are clear", {
  m <- pk_model()
  df <- data.frame(CL = c(4, 5, 6))
  p <- population(m, parameters = df)
  expect_identical(unname(p$parameters[, "CL"]), c(4, 5, 6))
  expect_error(population(m, n = 2, parameters = df), "differs")
  expect_error(
    population(m, n = 3, parameters = list(XX = pop_fixed(1))),
    "unknown parameter 'XX'"
  )
  expect_error(
    population(m, parameters = list(CL = pop_fixed(1))),
    "`n` is required"
  )
  expect_error(population(m, n = 3, parameters = list(CL = 5)), "pop_fixed")
  expect_error(pop_lognormal(0, 0), "positive")
})

test_that("population simulation matches single runs and ignores cores", {
  m <- pk_model()
  pop <- population(m, parameters = data.frame(CL = c(2, 5, 9)))
  d <- dose("Drug", 100, "mg")
  r <- simulate(pop, dose = d, times = c(0, 1, 6, 24))
  df <- as.data.frame(r)
  expect_identical(names(df), c("subject", "time", "Drug"))
  expect_identical(df$subject, rep(1:3, each = 4))
  for (i in 1:3) {
    one <- simulate(
      m,
      dose = d,
      times = c(0, 1, 6, 24),
      variant = variant(parameters = c(CL = c(2, 5, 9)[i]))
    )
    expect_equal(df$Drug[df$subject == i], unname(one$values[, "Drug"]))
  }
  r4 <- simulate(pop, dose = d, times = c(0, 1, 6, 24), cores = 4)
  expect_identical(r$values, r4$values)
})

test_that("doses can differ by subject", {
  m <- pk_model()
  pop <- population(m, parameters = data.frame(CL = c(5, 5, 5)))
  d1 <- dose("Drug", 100, "mg")
  d2 <- dose("Drug", 200, "mg")
  r <- as.data.frame(simulate(
    pop,
    dose = list(`1` = d1, `2` = d2, `3` = d1),
    times = c(0, 1)
  ))
  expect_equal(r$Drug[r$subject == 2], 2 * r$Drug[r$subject == 1])
  expect_equal(r$Drug[r$subject == 3], r$Drug[r$subject == 1])
  expect_error(
    simulate(pop, dose = list(`1` = d1, `2` = d2), times = 1),
    "No dose is given for subject 3"
  )
  expect_error(
    simulate(pop, dose = list(`1` = d1, `9` = d2), times = 1),
    "not a subject ID"
  )
})

test_that("subsets keep subject IDs and their random streams", {
  m <- qsp_model("birth-death", "h") |>
    add_compartment("cell", 1, "L") |>
    add_species("X", "cell", 0, "item", initial_type = "amount") |>
    add_parameter("kb", 10, "item/h") |>
    add_parameter("kd", 0.1, "1/h") |>
    add_reaction("birth", "-> X", rate = "kb", rate_basis = "amount") |>
    add_reaction(
      "death",
      "X ->",
      rate = "kd * amount(X)",
      rate_basis = "amount"
    )
  pop <- population(m, n = 5, parameters = list())
  full <- as.data.frame(simulate(
    pop,
    times = 0:5,
    solver = "ssa",
    seed = 2,
    outputs = "amount(X)"
  ))
  sub <- pop[c(2, 4)]
  expect_identical(sub$subject, c(2L, 4L))
  part <- as.data.frame(simulate(
    sub,
    times = 0:5,
    solver = "ssa",
    seed = 2,
    outputs = "amount(X)"
  ))
  expect_identical(
    part[["amount(X)"]][part$subject == 4],
    full[["amount(X)"]][full$subject == 4]
  )
  # different subjects get different realizations
  expect_false(identical(
    full[["amount(X)"]][full$subject == 1],
    full[["amount(X)"]][full$subject == 2]
  ))
  # subject 1 of a population uses the same stream as a single run
  one <- simulate(
    m,
    times = 0:5,
    solver = "ssa",
    seed = 2,
    outputs = "amount(X)"
  )
  expect_identical(
    full[["amount(X)"]][full$subject == 1],
    unname(one$values[, "amount(X)"])
  )
})

test_that("results can be returned in long format", {
  m <- pk_model()
  pop <- population(m, parameters = data.frame(CL = c(2, 5)))
  r <- simulate(
    pop,
    dose = dose("Drug", 100, "mg"),
    times = c(0, 1, 2),
    outputs = c("Drug", "amount(Drug)")
  )
  long <- as.data.frame(r, format = "long")
  expect_identical(names(long), c("subject", "time", "output", "value", "unit"))
  expect_identical(nrow(long), 2L * 3L * 2L)
  wide <- as.data.frame(r)
  expect_equal(long$value[long$output == "Drug"], as.vector(wide$Drug))
  expect_equal(
    long$value[long$output == "amount(Drug)"],
    as.vector(wide[["amount(Drug)"]])
  )
  expect_identical(unique(long$unit[long$output == "Drug"]), "mg/L")
  one <- as.data.frame(
    simulate(m, dose = dose("Drug", 100, "mg"), times = 0:1),
    format = "long"
  )
  expect_identical(names(one), c("time", "output", "value", "unit"))
  expect_error(as.data.frame(r, format = "tall"))
})
