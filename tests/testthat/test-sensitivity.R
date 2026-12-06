fd_check <- function(
  model,
  parameters,
  times,
  dose,
  base,
  outputs = "Cc",
  h = 1e-5
) {
  sapply(parameters, function(p) {
    up <- base
    up[[p]] <- base[[p]] * (1 + h)
    dn <- base
    dn[[p]] <- base[[p]] * (1 - h)
    a <- simulate(
      model,
      dose = dose,
      times = times,
      outputs = outputs,
      variant = variant(parameters = up),
      rtol = 1e-11,
      atol = 1e-13
    )
    b <- simulate(
      model,
      dose = dose,
      times = times,
      outputs = outputs,
      variant = variant(parameters = dn),
      rtol = 1e-11,
      atol = 1e-13
    )
    (a$values[, outputs[1]] - b$values[, outputs[1]]) / (2 * h * base[[p]])
  })
}

test_that("local sensitivity matches the analytical one-compartment solution", {
  m <- pk_model()
  base <- c(CL = 5, V1 = 20)
  t <- c(0.5, 1, 4, 12)
  s <- sensitivity(
    m,
    c("CL", "V1"),
    outputs = "Cc",
    times = t,
    dose = dose("A1", 100, "mg"),
    variant = variant(parameters = base)
  )
  conc <- 100 / 20 * exp(-5 / 20 * t)
  expect_equal(
    unname(s$values[, "Cc", "CL"]),
    -(t / 20) * conc,
    tolerance = 1e-6
  )
  expect_equal(
    unname(s$values[, "Cc", "V1"]),
    -conc / 20 + conc * 5 * t / 20^2,
    tolerance = 1e-6
  )
  expect_equal(unname(s$outputs_values[, "Cc"]), conc, tolerance = 1e-6)
})

test_that("local sensitivity agrees with central differences on larger models", {
  cases <- list(
    list(
      m = pk_model(compartments = 2, absorption = "first_order"),
      p = c(CL = 5, V1 = 20, Q = 3, V2 = 40, KA = 1.2),
      d = dose("depot", 100, "mg")
    ),
    list(
      m = pk_model(elimination = "michaelis_menten"),
      p = c(VMAX = 10, KM = 2, V1 = 20),
      d = dose("A1", 100, "mg")
    ),
    list(
      m = indirect_response_model(1),
      p = c(CL = 5, V1 = 20, KA = 1, R0 = 10, kout = 0.2, Imax = 0.8, IC50 = 1),
      d = dose("depot", 100, "mg")
    )
  )
  t <- c(0.5, 2, 8, 24)
  for (case in cases) {
    out <- if ("R" %in% names(case$m$states)) c("R", "Cc") else "Cc"
    s <- sensitivity(
      case$m,
      names(case$p),
      outputs = out,
      times = t,
      dose = case$d,
      variant = variant(parameters = case$p)
    )
    for (o in out) {
      fd <- fd_check(case$m, names(case$p), t, case$d, case$p, outputs = o)
      got <- sapply(names(case$p), function(p) s$values[, o, p])
      expect_equal(
        unname(got),
        unname(fd),
        tolerance = 1e-4,
        info = paste(case$m$name, o)
      )
    }
  }
})

test_that("relative scale, long format and errors", {
  m <- pk_model()
  s <- sensitivity(
    m,
    "CL",
    outputs = "Cc",
    times = c(1, 6),
    scale = "relative",
    dose = dose("A1", 100, "mg"),
    variant = variant(parameters = c(CL = 5, V1 = 20))
  )
  # relative sensitivity of a one-compartment concentration to CL: -CL t / V
  expect_equal(
    unname(s$values[, "Cc", "CL"]),
    -5 * c(1, 6) / 20,
    tolerance = 1e-6
  )
  df <- as.data.frame(s)
  expect_identical(names(df), c("time", "output", "parameter", "value"))
  expect_identical(nrow(df), 2L)
  expect_error(sensitivity(m, "nope", times = 1), "Unknown parameter")
  expect_error(sensitivity(m, c("CL", "CL"), times = 1), "twice")
  expect_error(sensitivity(m, "CL", times = 1, method = "sobol"), "method")
  ev <- m |> add_event("e", trigger = "time > 5", assignments = c(CL = "1"))
  expect_error(sensitivity(ev, "CL", times = 1), "events")
})
