birth_death <- function(kb = 10, kd = 0.1, x0 = 0) {
  qsp_model("birth-death", "h") |>
    add_compartment("cell", 1, "L") |>
    add_species("X", "cell", x0, "item", initial_type = "amount") |>
    add_parameter("kb", kb, "item/h") |>
    add_parameter("kd", kd, "1/h") |>
    add_reaction("birth", "-> X", rate = "kb", rate_basis = "amount") |>
    add_reaction(
      "death",
      "X ->",
      rate = "kd * amount(X)",
      rate_basis = "amount"
    )
}

counts <- function(r) unname(r$values[, "amount(X)"])

test_that("stochastic results are reproducible and depend on the seed", {
  m <- birth_death()
  for (solver in c("ssa", "tau_explicit", "tau_implicit")) {
    a <- simulate(
      m,
      times = 0:10,
      solver = solver,
      seed = 7,
      outputs = "amount(X)"
    )
    b <- simulate(
      m,
      times = 0:10,
      solver = solver,
      seed = 7,
      outputs = "amount(X)"
    )
    expect_identical(a$values, b$values, info = solver)
    c <- simulate(
      m,
      times = 0:10,
      solver = solver,
      seed = 8,
      outputs = "amount(X)"
    )
    expect_false(identical(a$values, c$values), info = solver)
    expect_true(all(counts(a) == floor(counts(a))), info = solver)
    expect_identical(a$diagnostics$solver, solver)
  }
})

test_that("SSA results carry stochastic diagnostics", {
  r <- simulate(
    birth_death(),
    times = c(0, 5),
    solver = "ssa",
    seed = 1,
    outputs = "amount(X)"
  )
  st <- r$diagnostics$stochastic
  expect_identical(
    names(st),
    c("reactions", "ssa_steps", "leaps", "rejected_leaps", "random_draws")
  )
  expect_gt(st$reactions, 0)
  expect_identical(st$reactions, st$ssa_steps)
  expect_identical(st$leaps, 0)
  # two uniforms per reaction plus one for the final, discarded waiting time
  expect_identical(st$random_draws, 2 * st$reactions + 1)
})

test_that("explicit and implicit tau-leaping leap on large populations", {
  m <- birth_death(kb = 1000, kd = 0.1)
  times <- c(0, 20)
  mean_theory <- 10000 * (1 - exp(-0.1 * 20))
  for (solver in c("tau_explicit", "tau_implicit")) {
    vals <- vapply(
      1:60,
      function(s) {
        counts(simulate(
          m,
          times = times,
          solver = solver,
          seed = s,
          outputs = "amount(X)"
        ))[2]
      },
      numeric(1)
    )
    r <- simulate(
      m,
      times = times,
      solver = solver,
      seed = 1,
      outputs = "amount(X)"
    )
    expect_gt(r$diagnostics$stochastic$leaps, 0, label = solver)
    # Tau-leaping is approximate: with epsilon = 0.03 the mean is biased by
    # about 1% here, upwards for the explicit (forward-Euler-like) and
    # downwards for the implicit (backward-Euler-like) method.
    bias <- (mean(vals) - mean_theory) / mean_theory
    expect_lt(abs(bias), 0.02, label = solver)
    if (solver == "tau_explicit") {
      expect_gt(bias, 0)
    } else {
      expect_lt(bias, 0)
    }
    expect_lt(abs(stats::var(vals) / mean_theory - 1), 0.6, label = solver)
  }
})

test_that("reversible reactions are split into two channels", {
  m <- qsp_model("isomerisation", "h") |>
    add_compartment("cell", 1, "L") |>
    add_species("A", "cell", 100, "item", initial_type = "amount") |>
    add_species("B", "cell", 0, "item", initial_type = "amount") |>
    add_parameter("kf", 1, "1/h") |>
    add_parameter("kr", 3, "1/h") |>
    add_reaction(
      "iso",
      "A <-> B",
      forward_rate = "kf * amount(A)",
      reverse_rate = "kr * amount(B)",
      rate_basis = "amount"
    )
  r <- simulate(
    m,
    times = seq(0, 50, 1),
    solver = "ssa",
    seed = 2,
    outputs = c("amount(A)", "amount(B)")
  )
  total <- rowSums(r$values)
  expect_true(all(total == 100))
  # time average of B after equilibration is near 100 * kf / (kf + kr) = 25
  expect_lt(abs(mean(r$values[11:51, "amount(B)"]) - 25), 5)
})

test_that("concentration-basis rates are multiplied by the volume", {
  m <- qsp_model("decay", "h") |>
    add_compartment("cell", 2, "L") |>
    add_species("X", "cell", 50, "item/L") |>
    add_parameter("k", 0.5, "1/h") |>
    add_reaction("decay", "X ->", rate = "k * X")
  r <- simulate(
    m,
    times = c(0, 1000),
    solver = "ssa",
    seed = 1,
    outputs = c("X", "amount(X)")
  )
  expect_identical(unname(r$values[1, ]), c(50, 100))
  expect_identical(unname(r$values[2, ]), c(0, 0))
})

test_that("bolus doses and events work with stochastic solvers", {
  m <- birth_death() |>
    add_parameter("t_off", 5, "h") |>
    add_event("off", "time >= t_off", c(kb = "0"))
  r <- simulate(
    m,
    times = c(0, 5, 100),
    solver = "ssa",
    seed = 3,
    dose = dose("X", 20, "item"),
    outputs = "amount(X)"
  )
  expect_identical(counts(r)[1], 20)
  expect_identical(r$diagnostics$event_log$time, 5)
  expect_lt(counts(r)[3], counts(r)[2] + 1)
  cap <- birth_death() |>
    add_parameter("cap", 30, "item") |>
    add_event("stop_at_cap", "amount(X) >= cap", c(kb = "0"))
  r2 <- simulate(
    cap,
    times = seq(0, 100, 1),
    solver = "ssa",
    seed = 4,
    outputs = "amount(X)"
  )
  expect_identical(r2$diagnostics$event_log$event_id, "stop_at_cap")
  expect_lte(max(counts(r2)), 30)
})

test_that("models that stochastic solvers cannot handle are rejected", {
  ode_model <- qsp_model("ode", "h") |>
    add_state("x", 1, "1") |>
    add_parameter("k", 1, "1/h") |>
    add_ode("x", "-k * x")
  expect_error(
    simulate(ode_model, times = 1, solver = "ssa"),
    class = "qspforge_validation_error"
  )
  mass <- qsp_model("mass", "h") |>
    add_compartment("c", 1, "L") |>
    add_species("X", "c", 1, "mg/L") |>
    add_parameter("k", 1, "1/h") |>
    add_reaction("d", "X ->", rate = "k * X")
  expect_error(
    simulate(mass, times = 1, solver = "ssa"),
    class = "qspforge_validation_error"
  )
  half <- qsp_model("half", "h") |>
    add_compartment("c", 1, "L") |>
    add_species("X", "c", 10, "item", initial_type = "amount") |>
    add_species("Y", "c", 0, "item", initial_type = "amount") |>
    add_parameter("k", 1, "1/h") |>
    add_reaction(
      "d",
      "X -> 0.5 Y",
      rate = "k * amount(X)",
      rate_basis = "amount"
    )
  expect_error(
    simulate(half, times = 1, solver = "ssa"),
    class = "qspforge_validation_error"
  )
  fractional <- birth_death(x0 = 2.5)
  expect_error(
    simulate(fractional, times = 1, solver = "ssa"),
    class = "qspforge_validation_error"
  )
  expect_error(
    simulate(
      birth_death(),
      times = 1,
      solver = "ssa",
      dose = dose("X", 1, "item", duration = 1)
    ),
    class = "qspforge_validation_error"
  )
  expect_error(
    simulate(
      birth_death(),
      times = 1,
      solver = "ssa",
      dose = dose("X", 1, "item", bioavailability = 0.5)
    ),
    class = "qspforge_validation_error"
  )
  timed <- birth_death() |>
    add_parameter("growth", 0, "item/h") |>
    add_parameter("a", 1, "item/h^2") |>
    add_rule("assignment", "growth", "a * time") |>
    add_reaction("extra", "-> X", rate = "growth", rate_basis = "amount")
  expect_error(
    simulate(timed, times = 1, solver = "ssa"),
    class = "qspforge_validation_error"
  )
})

test_that("negative propensities and populations are solver errors", {
  neg <- birth_death() |>
    add_parameter("bad_rate", -1, "item/h") |>
    add_reaction("bad", "-> X", rate = "bad_rate", rate_basis = "amount")
  expect_error(
    simulate(neg, times = 1, solver = "ssa"),
    class = "qspforge_solver_error"
  )
  sink <- qsp_model("sink", "h") |>
    add_compartment("c", 1, "L") |>
    add_species("X", "c", 1, "item", initial_type = "amount") |>
    add_parameter("k", 5, "item/h") |>
    add_reaction("drain", "X ->", rate = "k", rate_basis = "amount")
  expect_error(
    simulate(sink, times = c(0, 10), solver = "ssa"),
    class = "qspforge_solver_error"
  )
})

test_that("nsim follows the documented rules", {
  m <- birth_death()
  expect_no_error(simulate(m, times = 1, solver = "ssa", nsim = 1))
  expect_error(
    simulate(m, times = 1, solver = "ssa", nsim = 2),
    class = "qspforge_error"
  )
  expect_error(simulate(m, times = 1, nsim = 1), class = "qspforge_error")
})

test_that("Poisson variates have the right mean and variance", {
  # Both branches: multiplication method (< 30) and PTRS (>= 30).
  for (lambda in c(0.5, 5, 29, 30, 50, 300, 1e4)) {
    x <- qspforge:::qsp_native(qspforge:::qspforge_poisson_, 1, 1, lambda, 2e4)
    expect_true(all(x == floor(x) & x >= 0))
    expect_lt(
      abs(mean(x) - lambda) / sqrt(lambda / 2e4),
      4,
      label = paste("mean, lambda =", lambda)
    )
    expect_lt(
      abs(stats::var(x) / lambda - 1),
      0.05,
      label = paste("variance, lambda =", lambda)
    )
  }
  expect_identical(
    qspforge:::qsp_native(qspforge:::qspforge_poisson_, 3, 1, 12, 10),
    qspforge:::qsp_native(qspforge:::qspforge_poisson_, 3, 1, 12, 10)
  )
})
