test_that("pk_model gives the analytical one- and two-compartment solutions", {
  m <- pk_model()
  p <- c(CL = 5, V1 = 20)
  t <- c(0.5, 1, 4, 12)
  r <- simulate(
    m,
    dose = dose("A1", 100, "mg"),
    times = t,
    outputs = "Cc",
    variant = variant(parameters = p)
  )
  expect_equal(
    unname(r$values[, "Cc"]),
    100 / 20 * exp(-5 / 20 * t),
    tolerance = 1e-6
  )
  oral <- pk_model(absorption = "first_order")
  r <- simulate(
    oral,
    dose = dose("depot", 100, "mg"),
    times = t,
    outputs = "Cc",
    variant = variant(parameters = c(p, KA = 1.5))
  )
  k <- 5 / 20
  expect_equal(
    unname(r$values[, "Cc"]),
    100 / 20 * 1.5 / (1.5 - k) * (exp(-k * t) - exp(-1.5 * t)),
    tolerance = 1e-6
  )
  two <- pk_model(compartments = 2)
  q <- c(CL = 5, V1 = 20, Q = 3, V2 = 40)
  r <- simulate(
    two,
    dose = dose("A1", 100, "mg"),
    times = t,
    outputs = "Cc",
    variant = variant(parameters = q)
  )
  k10 <- 5 / 20
  k12 <- 3 / 20
  k21 <- 3 / 40
  s <- k10 + k12 + k21
  a <- (s + sqrt(s^2 - 4 * k10 * k21)) / 2
  b <- (s - sqrt(s^2 - 4 * k10 * k21)) / 2
  conc <- 100 /
    20 *
    ((a - k21) / (a - b) * exp(-a * t) + (k21 - b) / (a - b) * exp(-b * t))
  expect_equal(unname(r$values[, "Cc"]), conc, tolerance = 1e-6)
})

test_that("pk_model variants have the expected parameters and validate", {
  three <- pk_model(
    compartments = 3,
    absorption = "first_order",
    elimination = "michaelis_menten"
  )
  expect_setequal(
    names(three$parameters),
    c("V1", "VMAX", "KM", "Q", "V2", "Q3", "V3", "KA")
  )
  expect_no_error(validate(three))
  expect_error(pk_model(compartments = 4), "1, 2 or 3")
  pop <- population(
    pk_model(),
    n = 20,
    parameters = list(
      CL = pop_lognormal(log(5), 0.3),
      V1 = pop_lognormal(log(20), 0.2)
    )
  )
  r <- simulate(
    pop,
    dose = dose("A1", 100, "mg"),
    times = c(1, 2),
    outputs = "Cc"
  )
  expect_identical(nrow(as.data.frame(r)), 40L)
})

test_that("tmdd_model reproduces the reference TMDD example", {
  ref <- read_model(system.file(
    "examples",
    "R07_tmdd.qsp.json",
    package = "qspforge"
  ))
  m <- tmdd_model()
  p <- c(kon = 0.1, koff = 0.01, kel = 0.05, kint = 0.1, ksyn = 1, kdeg = 0.25)
  t <- c(0, 6, 24, 72, 168)
  a <- simulate(
    ref,
    dose = dose("L", 100, "nmol"),
    times = t,
    outputs = c("L", "R", "P")
  )
  b <- simulate(
    m,
    dose = dose("L", 100, "nmol"),
    times = t,
    outputs = c("L", "R", "P"),
    variant = variant(parameters = p, compartments = c(central = 2))
  )
  expect_equal(unname(b$values), unname(a$values), tolerance = 1e-6)
  none <- simulate(
    m,
    times = c(0, 50),
    outputs = "R",
    variant = variant(parameters = p)
  )
  expect_equal(unname(none$values[, "R"]), c(4, 4), tolerance = 1e-8)
})

test_that("indirect response models stay at baseline and move in the right direction", {
  p <- c(
    CL = 5,
    V1 = 20,
    KA = 1,
    R0 = 10,
    kout = 0.2,
    Imax = 0.8,
    IC50 = 1,
    Emax = 2,
    EC50 = 1
  )
  t <- c(0, 4, 12, 48)
  for (type in 1:4) {
    m <- indirect_response_model(type)
    use <- p[names(p) %in% names(m$parameters)]
    base <- simulate(
      m,
      times = t,
      outputs = "R",
      variant = variant(parameters = use)
    )
    expect_equal(
      unname(base$values[, "R"]),
      rep(10, 4),
      tolerance = 1e-8,
      info = type
    )
    r <- simulate(
      m,
      dose = dose("depot", 100, "mg"),
      times = t,
      outputs = "R",
      variant = variant(parameters = use)
    )
    resp <- unname(r$values[, "R"])
    # types 1 and 4 lower the response, types 2 and 3 raise it
    if (type %in% c(1, 4)) {
      expect_lt(min(resp), 10 - 0.5)
    } else {
      expect_gt(max(resp), 10 + 0.5)
    }
    expect_equal(resp[1], 10, tolerance = 1e-8)
  }
  # type 1 against a model written out by hand
  hand <- pk_model(absorption = "first_order") |>
    add_parameter("R0", 1, "1") |>
    add_parameter("kout", 1, "1/h") |>
    add_parameter("Imax", 1, "1") |>
    add_parameter("IC50", 1, "mg/L") |>
    add_state("R", 0, "1") |>
    add_rule("initial", "R", "R0") |>
    add_ode(
      "R",
      "kout * R0 * (1 - Imax * (amount(A1) / V1) / (IC50 + amount(A1) / V1)) - kout * R"
    )
  m1 <- indirect_response_model(1)
  use <- p[names(p) %in% names(m1$parameters)]
  a <- simulate(
    m1,
    dose = dose("depot", 100, "mg"),
    times = t,
    outputs = "R",
    variant = variant(parameters = use)
  )
  b <- simulate(
    hand,
    dose = dose("depot", 100, "mg"),
    times = t,
    outputs = "R",
    variant = variant(parameters = use)
  )
  expect_identical(a$values, b$values)
  expect_error(indirect_response_model(5), "1, 2, 3 or 4")
  expect_error(indirect_response_model(1, pk = qsp_model("x", "h")), "Cc")
})
