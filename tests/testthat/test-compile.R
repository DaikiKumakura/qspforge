compiled <- function(model, state = NULL, time = 0, optimize = TRUE,
                     variant = NULL, dose = NULL) {
  run <- qspforge:::qsp_prepare_run(model, dose, variant, NULL)
  qspforge:::qsp_native(qspforge:::qspforge_model_rhs_, run$spec, time, state,
                        optimize)
}

tmdd <- function() {
  qsp_model("TMDD", "h") |>
    add_compartment("central", 2, "L") |>
    add_species("L", "central", 10, "nmol/L") |>
    add_species("R", "central", 5, "nmol/L") |>
    add_species("P", "central", 1, "nmol/L") |>
    add_parameter("kon", 0.3, "L/nmol/h") |>
    add_parameter("koff", 0.1, "1/h") |>
    add_parameter("kel", 0.2, "1/h") |>
    add_parameter("ksyn", 1, "nmol/L/h") |>
    add_parameter("kdeg", 0.2, "1/h") |>
    add_parameter("kint", 0.05, "1/h") |>
    add_reaction("bind", "L + R <-> P", forward_rate = "kon * L * R",
                 reverse_rate = "koff * P") |>
    add_reaction("elim", "L ->", rate = "kel * L") |>
    add_reaction("syn", "-> R", rate = "ksyn") |>
    add_reaction("deg", "R ->", rate = "kdeg * R") |>
    add_reaction("int", "P ->", rate = "kint * P")
}

test_that("the compiled right-hand side matches hand-derived equations", {
  res <- compiled(tmdd())
  V <- 2
  L <- 10; R <- 5; P <- 1
  bind <- (0.3 * L * R - 0.1 * P) * V
  expected <- c(
    L = -bind - 0.2 * L * V,
    P = bind - 0.05 * P * V,
    R = -bind + 1 * V - 0.2 * R * V
  )
  expect_equal(res$rhs[names(expected)], expected, tolerance = 1e-14)
  expect_identical(res$initial[["L"]], 20)  # amount = 10 nmol/L * 2 L
  expect_identical(res$n_z, 0L)
})

test_that("the analytic Jacobian matches finite differences", {
  m <- tmdd()
  base <- compiled(m)
  y0 <- base$initial
  n <- length(y0)
  J <- matrix(0, n, n)
  J[cbind(base$jacobian$row, base$jacobian$col)] <- base$jacobian$value
  for (j in seq_len(n)) {
    h <- 1e-6 * max(1, abs(y0[[j]]))
    up <- y0
    down <- y0
    up[[j]] <- up[[j]] + h
    down[[j]] <- down[[j]] - h
    fd <- (compiled(m, state = unname(up))$rhs -
             compiled(m, state = unname(down))$rhs) / (2 * h)
    expect_equal(unname(J[, j]), unname(fd), tolerance = 1e-6, info = j)
  }
})

test_that("initial values follow base -> variant -> initial rules", {
  m <- qsp_model("init", "h") |>
    add_compartment("c", 2, "L") |>
    add_species("A", "c", 3, "mg/L") |>
    add_species("B", "c", 0, "mg/L") |>
    add_parameter("Bfactor", 2, "1") |>
    add_rule("initial", "B", "Bfactor * A")
  res <- compiled(m)
  expect_identical(res$initial[["A"]], 6)   # 3 mg/L * 2 L
  expect_identical(res$initial[["B"]], 12)  # 2 * 3 mg/L * 2 L
  res_v <- compiled(m, variant = variant(initials = c(A = 1),
                                         compartments = c(c = 4)))
  expect_identical(res_v$initial[["A"]], 4)
  expect_identical(res_v$initial[["B"]], 8)
})

test_that("optimisation does not change simulation results", {
  m <- tmdd()
  run <- qspforge:::qsp_prepare_run(m, dose("L", 50, "nmol", interval = 12,
                                            n = 3), NULL, NULL)
  opts <- list(solver = "cvode_bdf", rtol = 1e-8, atol = 1e-10,
               times = seq(0, 48, 0.5))
  a <- qspforge:::qsp_native(qspforge:::qspforge_simulate_, run$spec,
                             c(opts, optimize = TRUE))
  b <- qspforge:::qsp_native(qspforge:::qspforge_simulate_, run$spec,
                             c(opts, optimize = FALSE))
  expect_identical(a$values, b$values)
  expect_identical(a$stats, b$stats)
})

test_that("plot.qsp_result draws every output and checks its arguments", {
  r <- simulate(tmdd(), times = seq(0, 10, 1))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_identical(plot(r), r)
  expect_invisible(plot(r, outputs = "L", log = "y"))
  expect_error(plot(r, outputs = "nope"), class = "qspforge_error")
  expect_error(plot(r, col = "red"), class = "qspforge_error")
})
