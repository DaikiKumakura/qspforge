rel_err <- function(y, ref) {
  max(abs(y - ref) / pmax(abs(ref), 1e-3 * max(abs(ref))))
}

pk <- function(V = 3, CL = 5) {
  qsp_model("PK model", time_unit = "h") |>
    add_compartment("central", volume = V, unit = "L") |>
    add_species("Drug", compartment = "central", initial = 0, unit = "mg/L") |>
    add_parameter("CL", value = CL, unit = "L/h") |>
    add_ode(target = "Drug", rhs = "-CL / central * Drug",
            basis = "concentration")
}

bolus_ref <- function(t, times_d, amount, V, k) {
  vapply(t, function(tt) {
    d <- times_d[times_d <= tt]
    sum(amount / V * exp(-k * (tt - d)))
  }, numeric(1))
}

# --- arguments -----------------------------------------------------------------

test_that("times and end/step are exclusive and seq() based", {
  m <- pk()
  r1 <- simulate(m, end = 168, step = 0.1)
  expect_identical(r1$time, seq(0, 168, by = 0.1))
  expect_error(simulate(m), class = "qspforge_error")
  expect_error(simulate(m, end = 10), class = "qspforge_error")
  expect_error(simulate(m, step = 1), class = "qspforge_error")
  expect_error(simulate(m, times = 1:3, end = 3, step = 1),
               class = "qspforge_error")
  expect_error(simulate(m, times = c(2, 1)), class = "qspforge_error")
  expect_error(simulate(m, times = c(1, 1)), class = "qspforge_error")
  expect_error(simulate(m, times = c(-1, 1)), class = "qspforge_error")
  expect_error(simulate(m, times = c(0, NA)), class = "qspforge_error")
  expect_error(simulate(m, times = numeric()), class = "qspforge_error")
  expect_error(simulate(m, end = -1, step = 1), class = "qspforge_error")
})

test_that("other arguments are validated", {
  m <- pk()
  expect_error(simulate(m, times = 1, solver = "lsoda"), class = "qspforge_error")
  # pk() has an ODE, which stochastic solvers do not accept
  expect_error(simulate(m, times = 1, solver = "ssa"),
               class = "qspforge_validation_error")
  expect_error(simulate(m, times = 1, backend = "rxode2"),
               class = "qspforge_backend_error")
  expect_error(simulate(m, times = 1, backend = "deSolve"),
               class = "qspforge_error")
  expect_error(simulate(m, times = 1, rtol = 0), class = "qspforge_error")
  expect_error(simulate(m, times = 1, rtol = 1), class = "qspforge_error")
  expect_error(simulate(m, times = 1, atol = -1), class = "qspforge_error")
  expect_error(simulate(m, times = 1, seed = -1), class = "qspforge_error")
  expect_error(simulate(m, times = 1, seed = 1.5), class = "qspforge_error")
  expect_error(simulate(m, times = 1, seed = 2^31), class = "qspforge_error")
  expect_error(simulate(m, times = 1, cores = 0), class = "qspforge_error")
  expect_error(simulate(m, times = 1, nsim = 2), class = "qspforge_error")
  expect_error(simulate(m, times = 1, unknown = 2), class = "qspforge_error")
  expect_error(simulate(m, times = 1, dose = 1), class = "qspforge_error")
  expect_error(simulate(m, times = 1, variant = list(1)),
               class = "qspforge_error")
})

test_that("invalid models are rejected before simulation", {
  bad <- pk() |> add_observable("O", "nope", "1")
  expect_error(simulate(bad, times = 1), class = "qspforge_validation_error")
})

test_that("outputs are resolved with units", {
  m <- pk() |> add_observable("Cug", "Drug", "ug/mL")
  r <- simulate(m, times = c(0, 1))
  expect_identical(r$outputs, c("Drug", "Cug"))
  r <- simulate(m, times = c(0, 1),
                outputs = c("amount(Drug)", "CL", "central", "Cug"))
  expect_identical(r$units, c("amount(Drug)" = "mg", CL = "L/h",
                              central = "L", Cug = "ug/mL"))
  expect_error(simulate(m, times = 1, outputs = "nope"), class = "qspforge_error")
  expect_error(simulate(m, times = 1, outputs = c("Drug", "Drug")),
               class = "qspforge_error")
  expect_error(simulate(m, times = 1, outputs = "amount(CL)"),
               class = "qspforge_error")
})

# --- result object -----------------------------------------------------------

test_that("results have the documented structure", {
  r <- simulate(pk(), dose = dose("Drug", 100, "mg"), times = c(0, 1, 2))
  expect_s3_class(r, "qsp_result")
  for (f in c("time", "values", "units", "outputs", "diagnostics")) {
    expect_true(f %in% names(r), info = f)
  }
  expect_null(r$subject)
  expect_true(is.matrix(r$values) && is.numeric(r$values))
  expect_identical(dim(r$values), c(3L, 1L))
  df <- as.data.frame(r)
  expect_identical(names(df), c("time", "Drug"))
  expect_identical(attr(df$Drug, "unit"), "mg/L")
  expect_identical(attr(df$time, "unit"), "h")
  expect_output(print(r), "<qsp_result> PK model")
  s <- summary(r)
  expect_s3_class(s, "summary.qsp_result")
  expect_output(print(s), "Simulation of PK model")
  d <- r$diagnostics
  for (f in c("solver", "stats", "nonnegative_corrections", "event_log",
              "dose_log", "skipped_doses", "discontinuities")) {
    expect_true(f %in% names(d), info = f)
  }
  expect_identical(d$solver, "cvode_bdf")
  expect_gt(d$stats$steps, 0)
})

test_that("repeated runs are identical and use the compiled-model cache", {
  # start from an empty cache: once it is full, entries are replaced and the
  # count no longer grows
  rm(list = ls(qspforge:::qsp_cache), envir = qspforge:::qsp_cache)
  m <- pk()
  d <- dose("Drug", 100, "mg")
  r1 <- simulate(m, dose = d, times = c(0, 1, 2))
  n_before <- length(ls(qspforge:::qsp_cache))
  r2 <- simulate(m, dose = d, times = c(0, 1, 2))
  expect_identical(r1$values, r2$values)
  expect_identical(length(ls(qspforge:::qsp_cache)), n_before)
  # a different model, outputs or infusion target is a different cache entry
  simulate(pk(CL = 6), dose = d, times = c(0, 1, 2))
  expect_gt(length(ls(qspforge:::qsp_cache)), n_before)
  r3 <- simulate(m, dose = d, times = c(0, 1, 2), outputs = "amount(Drug)")
  expect_identical(colnames(r3$values), "amount(Drug)")
  # changing the model object is never served from a stale cache entry
  m2 <- add_parameter(m, "extra", 1, "1")
  expect_identical(simulate(m2, dose = d, times = c(0, 1, 2))$values,
                   r1$values)
  m3 <- m
  m3$parameters$CL$value <- 10
  expect_false(identical(simulate(m3, dose = d, times = c(0, 1, 2))$values,
                         r1$values))
  expect_identical(simulate(m, dose = d, times = c(0, 1, 2))$values,
                   r1$values)
})

test_that("variants and doses change values without recompiling", {
  m <- pk()
  d <- dose("Drug", 100, "mg")
  simulate(m, dose = d, times = c(0, 1))
  n_before <- length(ls(qspforge:::qsp_cache))
  a <- simulate(m, dose = d, times = c(0, 1), variant = variant(parameters = c(CL = 1)))
  b <- simulate(m, dose = dose("Drug", 50, "mg"), times = c(0, 1))
  expect_identical(length(ls(qspforge:::qsp_cache)), n_before)
  expect_false(identical(a$values, b$values))
})

# --- dosing --------------------------------------------------------------------

test_that("the UX example matches the analytic solution (spec 1.5)", {
  regimen <- dose(target = "Drug", amount = 100, unit = "mg", time = 0,
                  interval = 24, n = 7)
  r <- simulate(pk(), dose = regimen, end = 168, step = 0.1)
  ref <- bolus_ref(r$time, seq(0, 144, 24), 100, 3, 5 / 3)
  expect_lte(rel_err(r$values[, "Drug"], ref), 1e-6)
  expect_identical(nrow(r$diagnostics$dose_log), 7L)
})

test_that("outputs at dose times are post-dose values (right-continuous)", {
  r <- simulate(pk(), dose = dose("Drug", 30, "mg", time = 1), times = c(0, 1, 2))
  expect_identical(unname(r$values[1, "Drug"]), 0)
  expect_equal(unname(r$values[2, "Drug"]), 10, tolerance = 1e-12)
})

test_that("infusions match the analytic solution", {
  r <- simulate(pk(), dose = dose("Drug", 100, "mg", duration = 2),
                times = c(0, 0.5, 1, 2, 3, 5))
  k <- 5 / 3
  ref <- ifelse(r$time <= 2, 50 / 5 * (1 - exp(-k * r$time)),
                50 / 5 * (1 - exp(-k * 2)) * exp(-k * (r$time - 2)))
  expect_lte(rel_err(r$values[, "Drug"], ref), 1e-6)
  r2 <- simulate(pk(), dose = dose("Drug", 100, "mg", rate = 50),
                 times = c(0, 0.5, 1, 2, 3, 5))
  expect_lte(rel_err(r2$values[, "Drug"], ref), 1e-6)
})

test_that("dose units are converted and doses after the last time skipped", {
  r <- simulate(pk(), dose = list(dose("Drug", 3000, "ug"),
                                  dose("Drug", 1, "g", time = 50)),
                times = c(0, 1))
  expect_equal(unname(r$values[1, "Drug"]), 1, tolerance = 1e-12)
  expect_identical(r$diagnostics$skipped_doses$time, 50)
})

test_that("bioavailability and lag are applied", {
  r <- simulate(pk(), dose = dose("Drug", 30, "mg", lag = 0.5,
                                  bioavailability = 0.5),
                times = c(0, 0.5))
  expect_equal(unname(r$values[2, "Drug"]), 5, tolerance = 1e-12)
})

test_that("invalid dose targets are rejected", {
  expect_error(simulate(pk(), dose = dose("CL", 1, "mg"), times = 1),
               class = "qspforge_validation_error")
  expect_error(simulate(pk(), dose = dose("Drug", 1, "mol"), times = 1),
               class = "qspforge_unit_error")
})

# --- variants ------------------------------------------------------------------

test_that("variants change values without modifying the model", {
  m <- pk()
  r <- simulate(m, dose = dose("Drug", 100, "mg"), times = c(0, 2),
                variant = list(variant(parameters = c(CL = 1)),
                               variant(parameters = c(CL = 2),
                                       compartments = c(central = 4))))
  ref <- 100 / 4 * exp(-2 / 4 * 2)
  expect_equal(unname(r$values[2, "Drug"]), ref, tolerance = 1e-7)
  expect_identical(m$parameters$CL$value, 5)
  r2 <- simulate(m, times = c(0, 1), variant = variant(initials = c(Drug = 2)))
  expect_equal(unname(r2$values[2, "Drug"]), 2 * exp(-5 / 3), tolerance = 1e-7)
})

# --- reactions ----------------------------------------------------------------

test_that("first-order absorption via a depot matches the Bateman function", {
  m <- qsp_model("abs", "h") |>
    add_compartment("gut", 1, "L") |>
    add_compartment("central", 10, "L") |>
    add_species("Depot", "gut", 0, "mg", initial_type = "amount") |>
    add_species("Drug", "central", 0, "mg/L") |>
    add_parameter("ka", 1, "1/h") |>
    add_parameter("ke", 0.2, "1/h") |>
    add_reaction("absorption", "Depot -> Drug", rate = "ka * amount(Depot)",
                 rate_basis = "amount") |>
    add_reaction("elim", "Drug ->", rate = "ke * Drug")
  r <- simulate(m, dose = dose("Depot", 100, "mg"), times = seq(0, 24, 1))
  ref <- 100 / 10 / (1 - 0.2) * (exp(-0.2 * r$time) - exp(-r$time))
  expect_lte(rel_err(r$values[, "Drug"], ref), 1e-6)
})

test_that("reaction stoichiometry and unit factors are applied", {
  m <- qsp_model("dimer", "h") |>
    add_compartment("c", 1, "L") |>
    add_species("A", "c", 1, "umol/L") |>
    add_species("B", "c", 0, "nmol/L") |>
    add_parameter("k", 0.1, "L/umol/h") |>
    add_reaction("r", "2 A -> B", rate = "k * A^2")
  # dA/dt = -2 k A^2 (umol/L), dB/dt = k A^2 (umol/L/h) = 1000 * ... nmol/L/h
  r <- simulate(m, times = c(0, 1, 5))
  A_ref <- 1 / (1 + 2 * 0.1 * r$time)
  expect_lte(rel_err(r$values[, "A"], A_ref), 1e-6)
  expect_lte(rel_err(r$values[, "B"], 1000 * (1 - A_ref) / 2), 1e-6)
})

test_that("boundary species are not changed by reactions", {
  m <- qsp_model("b", "h") |>
    add_compartment("c", 1, "L") |>
    add_species("Src", "c", 5, "mg/L", boundary = TRUE) |>
    add_species("X", "c", 0, "mg/L") |>
    add_parameter("k", 1, "1/h") |>
    add_reaction("r", "Src -> X", rate = "k * Src")
  r <- simulate(m, times = c(0, 2))
  expect_identical(unname(r$values[, "Src"]), c(5, 5))
  expect_equal(unname(r$values[2, "X"]), 10, tolerance = 1e-7)
})

# --- rules -------------------------------------------------------------------

test_that("initial and assignment rules are applied", {
  m <- qsp_model("rules", "h") |>
    add_compartment("c", 2, "L") |>
    add_species("A", "c", 0, "mg/L") |>
    add_parameter("A0", 7, "mg") |>
    add_rule("initial", "amount(A)", "A0") |>
    add_parameter("Cdbl", 0, "mg/L") |>
    add_rule("assignment", "Cdbl", "2 * A")
  r <- simulate(m, times = c(0, 1), outputs = c("A", "Cdbl", "amount(A)"))
  expect_identical(unname(r$values[1, ]), c(3.5, 7, 7))
})

test_that("algebraic rules are solved with IDA", {
  m <- qsp_model("dae", "h") |>
    add_state("y", 1, "1") |>
    add_parameter("k", 1, "1/h") |>
    add_ode("y", "-k * y") |>
    add_parameter("z", 0.5, "1") |>
    add_rule("algebraic", "z", "z - 2 * y") |>
    add_observable("zobs", "z", "1")
  r <- simulate(m, times = c(0, 1, 2))
  expect_identical(r$diagnostics$solver, "ida")
  expect_lte(rel_err(r$values[, "zobs"], 2 * exp(-c(0, 1, 2))), 1e-6)
  expect_error(simulate(m, times = 1, solver = "cvode_bdf"),
               class = "qspforge_solver_error")
})

test_that("ODE models give the same answer with all deterministic solvers", {
  regimen <- dose("Drug", 100, "mg", interval = 12, n = 3)
  ref <- bolus_ref(seq(0, 30, 2), c(0, 12, 24), 100, 3, 5 / 3)
  for (solver in c("cvode_bdf", "cvode_adams", "ida")) {
    r <- simulate(pk(), dose = regimen, times = seq(0, 30, 2), solver = solver)
    expect_identical(r$diagnostics$solver, solver)
    expect_lte(rel_err(r$values[, "Drug"], ref), 1e-6, label = solver)
  }
})

# --- dynamic compartments -------------------------------------------------------

test_that("concentration-basis ODEs handle dynamic volumes", {
  m <- qsp_model("dyn", "h") |>
    add_compartment("V", 1, "L") |>
    add_species("S", "V", 10, "mg/L") |>
    add_parameter("g", 0.5, "L/h") |>
    add_ode("V", "g") |>
    add_ode("S", "-S * g / V", basis = "concentration")
  r <- simulate(m, times = c(0, 1, 2), outputs = c("S", "amount(S)", "V"))
  expect_equal(unname(r$values[, "amount(S)"]), c(10, 10, 10), tolerance = 1e-8)
  expect_equal(unname(r$values[, "S"]), 10 / (1 + 0.5 * c(0, 1, 2)),
               tolerance = 1e-8)
})

test_that("volumes that reach zero are solver errors", {
  m <- qsp_model("shrink", "h") |>
    add_compartment("V", 1, "L") |>
    add_parameter("g", 1, "L/h") |>
    add_ode("V", "-g")
  expect_error(simulate(m, times = c(0, 2), outputs = "V"),
               class = "qspforge_solver_error")
})

# --- events ------------------------------------------------------------------

decay <- function() {
  qsp_model("ev", "h") |>
    add_state("x", 1, "1") |>
    add_parameter("k", 1, "1/h") |>
    add_parameter("thr", 0.5, "1") |>
    add_ode("x", "-k * x")
}

test_that("state-dependent events fire at the root", {
  m <- decay() |> add_event("reset", "x < thr", c(x = "1"))
  r <- simulate(m, times = seq(0, 3, 0.5))
  expect_equal(r$diagnostics$event_log$time, log(2) * 1:4, tolerance = 1e-6)
  expect_equal(unname(r$values[2, "x"]), exp(-0.5), tolerance = 1e-6)
  expect_equal(unname(r$values[3, "x"]), exp(-(1 - log(2))), tolerance = 1e-6)
})

test_that("time-triggered events stop exactly at their time", {
  m <- decay() |>
    add_parameter("t_on", 1.25, "h") |>
    add_event("bump", "time >= t_on", c(x = "x + 1"))
  r <- simulate(m, times = c(0, 1.25, 2))
  expect_identical(r$diagnostics$event_log$time, 1.25)
  expect_equal(unname(r$values[2, "x"]), exp(-1.25) + 1, tolerance = 1e-8)
  expect_equal(unname(r$values[3, "x"]), (exp(-1.25) + 1) * exp(-0.75),
               tolerance = 1e-7)
})

test_that("events with a true trigger at time 0 fire at time 0", {
  m <- decay() |> add_event("start", "x > thr", c(x = "2"))
  r <- simulate(m, times = c(0, 1))
  expect_identical(r$diagnostics$event_log$time, 0)
  expect_identical(unname(r$values[1, "x"]), 2)
})

test_that("event priorities order simultaneous events", {
  m <- decay() |>
    add_parameter("a", 0, "1") |>
    add_parameter("t1", 1, "h") |>
    add_event("first", "time >= t1", c(a = "1"), priority = 2) |>
    add_event("second", "time >= t1", c(x = "a + 5"), priority = 1)
  r <- simulate(m, times = c(0, 1))
  expect_identical(r$diagnostics$event_log$event_id, c("first", "second"))
  expect_identical(unname(r$values[2, "x"]), 6)
})

test_that("delayed events use values from trigger time", {
  m <- decay() |>
    add_parameter("t1", 1, "h") |>
    add_event("later", "time >= t1", c(x = "x + 10"), delay = 0.5)
  r <- simulate(m, times = c(0, 1.5, 2))
  expect_identical(r$diagnostics$event_log$time, 1.5)
  expect_equal(unname(r$values[2, "x"]), exp(-1) + 10, tolerance = 1e-8)
})

test_that("events can change parameters", {
  m <- decay() |>
    add_parameter("t1", 1, "h") |>
    add_event("stop", "time >= t1", c(k = "0"))
  r <- simulate(m, times = c(0, 1, 3))
  expect_equal(unname(r$values[3, "x"]), exp(-1), tolerance = 1e-7)
})

test_that("event species assignments use concentration unless amount()", {
  m <- qsp_model("e", "h") |>
    add_compartment("c", 2, "L") |>
    add_species("A", "c", 1, "mg/L") |>
    add_species("B", "c", 1, "mg/L") |>
    add_parameter("t1", 1, "h") |>
    add_parameter("c5", 5, "mg/L") |>
    add_parameter("a5", 5, "mg") |>
    add_event("set", "time >= t1", c(A = "c5", "amount(B)" = "a5"))
  r <- simulate(m, times = c(0, 1), outputs = c("A", "B"))
  expect_identical(unname(r$values[2, ]), c(5, 2.5))
})

test_that("runaway event cascades raise qspforge_event_error", {
  m <- decay() |>
    add_parameter("t1", 0.5, "h") |>
    add_parameter("flag", 0, "1") |>
    add_event("on", "time >= t1 && flag < 0.5", c(flag = "1")) |>
    add_event("off", "flag > 0.5", c(flag = "0"), priority = 1)
  expect_error(simulate(m, times = c(0, 1)), class = "qspforge_event_error")
})

# --- numerical safety ----------------------------------------------------------

test_that("non-finite right-hand sides are solver errors naming the equation", {
  m <- qsp_model("bad", "h") |>
    add_state("x", 1, "1") |>
    add_parameter("k", 1, "1/h") |>
    add_ode("x", "k * log(x - 2)")
  cnd <- tryCatch(simulate(m, times = c(0, 1)),
                  qspforge_solver_error = function(e) e)
  expect_s3_class(cnd, "qspforge_solver_error")
  expect_match(conditionMessage(cnd), "non-finite value")
  expect_match(conditionMessage(cnd), "d\\(x\\)/dt")
})

test_that("large negative values of nonnegative states are errors", {
  m <- qsp_model("neg", "h") |>
    add_state("x", 1, "1", nonnegative = TRUE) |>
    add_parameter("r", 1, "1/h") |>
    add_ode("x", "-r")
  expect_error(simulate(m, times = c(0, 2)), class = "qspforge_solver_error")
})

test_that("small negative values are corrected and recorded", {
  # Exponential decay to ~1e-30 makes the solver produce tiny negatives.
  r <- simulate(pk(), dose = dose("Drug", 100, "mg"), times = c(0, 100))
  corr <- r$diagnostics$nonnegative_corrections
  expect_identical(names(corr),
                   c("component_id", "count", "first_time", "min_value"))
  if (nrow(corr) > 0L) {
    expect_true(all(corr$min_value >= -10 * 1e-10))
    expect_identical(corr$component_id, "Drug")
  }
  expect_true(all(r$values >= 0))
})

# --- many runs on one compiled model ----------------------------------------------

test_that("native batch runs agree with single runs and ignore the thread count", {
  m <- pk()
  d <- dose("Drug", 100, "mg", interval = 12, n = 2)
  times <- seq(0, 30, 3)
  ov <- cbind(CL = c(2, 4, 6, 8, 10), central = c(3, 3, 4, 4, 5))
  a <- qspforge:::qsp_simulate_many(m, ov, d, times, cores = 1)
  expect_identical(dim(a), c(length(times), 1L, 5L))
  for (i in 1:5) {
    single <- simulate(m, dose = d, times = times,
                       variant = variant(parameters = c(CL = unname(ov[i, "CL"])),
                                         compartments = c(central = unname(ov[i, "central"]))))
    expect_identical(a[, 1, i], unname(single$values[, "Drug"]))
  }
  expect_identical(qspforge:::qsp_simulate_many(m, ov, d, times, cores = 3), a)
  expect_error(qspforge:::qsp_simulate_many(m, unname(ov), d, times),
               class = "qspforge_error")
  expect_error(qspforge:::qsp_simulate_many(m, cbind(nope = 1:2), d, times),
               class = "qspforge_validation_error")
})

test_that("a failing run is reported with its index", {
  m <- qsp_model("neg", "h") |>
    add_state("x", 1, "1", nonnegative = TRUE) |>
    add_parameter("r", 0, "1/h") |>
    add_ode("x", "-r")
  ov <- cbind(r = c(0, 5))
  cnd <- tryCatch(qspforge:::qsp_simulate_many(m, ov, NULL, c(0, 2)),
                  qspforge_solver_error = function(e) e)
  expect_s3_class(cnd, "qspforge_solver_error")
  expect_match(conditionMessage(cnd), "1 of 2 runs failed; first (run 2)",
               fixed = TRUE)
})
