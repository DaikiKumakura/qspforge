# Builds the reference models (inst/examples/*.qsp.json) and the numerical
# reference solutions (tests/testthat/reference/*.csv) (spec 07 §7.2).
#
# Usage (from the package root, with qspforge installed):
#   Rscript tools/make-reference.R
#
# Models with an analytic solution are compared with it directly in
# tests/testthat/test-reference.R. For R07-R09 the reference is computed
# twice, independently:
#   (a) qspforge with rtol = 1e-12, atol = 1e-14;
#   (b) the model equations written out by hand below and integrated with a
#       fixed-step classical RK4, Richardson-extrapolated from steps h and h/2.
# A reference is accepted only if (a) and (b) agree to 1e-9 (error metric of
# spec 07 §7.3) and the RK4 Richardson error estimate is below 1e-11. The
# extrapolated RK4 values are written with 17 significant digits, and the
# SHA-256 of every generated file is recorded in reference/MANIFEST.

suppressPackageStartupMessages(library(qspforge))
stopifnot("run from the package root" = file.exists("DESCRIPTION"))

examples_dir <- file.path("inst", "examples")
reference_dir <- file.path("tests", "testthat", "reference")
dir.create(examples_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(reference_dir, showWarnings = FALSE, recursive = TRUE)

# --- reference models ---------------------------------------------------------

one_compartment <- function(name) {
  qsp_model(name, time_unit = "h") |>
    add_compartment("central", volume = 10, unit = "L") |>
    add_species("Drug", "central", initial = 0, unit = "mg/L") |>
    add_parameter("CL", value = 2, unit = "L/h") |>
    add_reaction("elimination", "Drug ->", rate = "CL / central * Drug")
}

models <- list()

models$R01_iv_bolus <- one_compartment("R01 one-compartment IV bolus")
models$R02_infusion <- one_compartment("R02 one-compartment infusion")

models$R03_two_compartment <-
  qsp_model("R03 two-compartment PK", time_unit = "h") |>
  add_compartment("central", volume = 10, unit = "L") |>
  add_compartment("peripheral", volume = 20, unit = "L") |>
  add_species("Drug_c", "central", initial = 0, unit = "mg/L") |>
  add_species("Drug_p", "peripheral", initial = 0, unit = "mg/L") |>
  add_parameter("CL", value = 2, unit = "L/h") |>
  add_parameter("Q", value = 3, unit = "L/h") |>
  add_reaction("elimination", "Drug_c ->", rate = "CL / central * Drug_c") |>
  add_reaction(
    "distribution",
    "Drug_c -> Drug_p",
    rate = "Q * Drug_c",
    rate_basis = "amount"
  ) |>
  add_reaction(
    "redistribution",
    "Drug_p -> Drug_c",
    rate = "Q * Drug_p",
    rate_basis = "amount"
  )

models$R04_first_order_absorption <-
  qsp_model("R04 first-order absorption", time_unit = "h") |>
  add_compartment("gut", volume = 1, unit = "L") |>
  add_compartment("central", volume = 10, unit = "L") |>
  add_species(
    "Depot",
    "gut",
    initial = 0,
    unit = "mg",
    initial_type = "amount"
  ) |>
  add_species("Drug", "central", initial = 0, unit = "mg/L") |>
  add_parameter("ka", value = 1, unit = "1/h") |>
  add_parameter("ke", value = 0.2, unit = "1/h") |>
  add_reaction(
    "absorption",
    "Depot -> Drug",
    rate = "ka * amount(Depot)",
    rate_basis = "amount"
  ) |>
  add_reaction("elimination", "Drug ->", rate = "ke * Drug")

models$R05_michaelis_menten <-
  qsp_model("R05 Michaelis-Menten elimination", time_unit = "h") |>
  add_compartment("central", volume = 10, unit = "L") |>
  add_species("Drug", "central", initial = 0, unit = "mg/L") |>
  add_parameter("Vmax", value = 2, unit = "mg/L/h") |>
  add_parameter("Km", value = 5, unit = "mg/L") |>
  add_reaction("elimination", "Drug ->", rate = "Vmax * Drug / (Km + Drug)")

models$R06_receptor_binding <-
  qsp_model("R06 receptor-ligand binding", time_unit = "h") |>
  add_compartment("central", volume = 1, unit = "L") |>
  add_species("L", "central", initial = 10, unit = "nmol/L") |>
  add_species("R", "central", initial = 5, unit = "nmol/L") |>
  add_species("C", "central", initial = 0, unit = "nmol/L") |>
  add_parameter("kon", value = 0.5, unit = "L/nmol/h") |>
  add_parameter("koff", value = 0.05, unit = "1/h") |>
  add_reaction(
    "binding",
    "L + R <-> C",
    forward_rate = "kon * L * R",
    reverse_rate = "koff * C"
  )

models$R07_tmdd <-
  qsp_model("R07 target-mediated drug disposition", time_unit = "h") |>
  add_compartment("central", volume = 2, unit = "L") |>
  add_species("L", "central", initial = 0, unit = "nmol/L") |>
  add_species("R", "central", initial = 4, unit = "nmol/L") |>
  add_species("P", "central", initial = 0, unit = "nmol/L") |>
  add_parameter("kon", value = 0.1, unit = "L/nmol/h") |>
  add_parameter("koff", value = 0.01, unit = "1/h") |>
  add_parameter("kel", value = 0.05, unit = "1/h") |>
  add_parameter("ksyn", value = 1, unit = "nmol/L/h") |>
  add_parameter("kdeg", value = 0.25, unit = "1/h") |>
  add_parameter("kint", value = 0.1, unit = "1/h") |>
  add_reaction(
    "binding",
    "L + R <-> P",
    forward_rate = "kon * L * R",
    reverse_rate = "koff * P"
  ) |>
  add_reaction("elimination", "L ->", rate = "kel * L") |>
  add_reaction("synthesis", "-> R", rate = "ksyn") |>
  add_reaction("degradation", "R ->", rate = "kdeg * R") |>
  add_reaction("internalization", "P ->", rate = "kint * P")

models$R08_indirect_response <-
  qsp_model("R08 indirect response models I-IV", time_unit = "h") |>
  add_state("C", initial = 5, unit = "mg/L") |>
  add_state("R1", initial = 10, unit = "1") |>
  add_state("R2", initial = 10, unit = "1") |>
  add_state("R3", initial = 10, unit = "1") |>
  add_state("R4", initial = 10, unit = "1") |>
  add_parameter("k", value = 0.3, unit = "1/h") |>
  add_parameter("kin", value = 2, unit = "1/h") |>
  add_parameter("kout", value = 0.2, unit = "1/h") |>
  add_parameter("Imax", value = 0.8, unit = "1") |>
  add_parameter("IC50", value = 1, unit = "mg/L") |>
  add_parameter("Emax", value = 3, unit = "1") |>
  add_parameter("EC50", value = 2, unit = "mg/L") |>
  add_parameter("unit_rate", value = 1, unit = "1") |>
  add_ode("C", "-k * C") |>
  add_ode("R1", "kin * (1 - Imax * C / (IC50 + C)) - kout * R1") |>
  add_ode("R2", "kin - kout * (1 - Imax * C / (IC50 + C)) * R2") |>
  add_ode("R3", "kin * (1 + Emax * C / (EC50 + C)) - kout * R3") |>
  add_ode("R4", "kin - kout * (1 + Emax * C / (EC50 + C)) * R4")

models$R09_tumor_growth_inhibition <-
  qsp_model("R09 tumor growth inhibition (Simeoni)", time_unit = "day") |>
  add_state("C", initial = 5, unit = "mg/L", nonnegative = TRUE) |>
  add_state("x1", initial = 100, unit = "mm3", nonnegative = TRUE) |>
  add_state("x2", initial = 0, unit = "mm3", nonnegative = TRUE) |>
  add_state("x3", initial = 0, unit = "mm3", nonnegative = TRUE) |>
  add_state("x4", initial = 0, unit = "mm3", nonnegative = TRUE) |>
  add_parameter("k", value = 0.5, unit = "1/day") |>
  add_parameter("lambda0", value = 0.3, unit = "1/day") |>
  add_parameter("lambda1", value = 50, unit = "mm3/day") |>
  add_parameter("psi", value = 20, unit = "1") |>
  add_parameter("k1", value = 0.8, unit = "1/day") |>
  add_parameter("k2", value = 0.05, unit = "L/mg/day") |>
  add_observable("w", "x1 + x2 + x3 + x4", "mm3") |>
  add_rule("assignment", "wtot", "x1 + x2 + x3 + x4") |>
  add_parameter("wtot", value = 100, unit = "mm3") |>
  add_ode("C", "-k * C") |>
  add_ode(
    "x1",
    paste0(
      "lambda0 * x1 / (1 + (lambda0 / lambda1 * wtot)^psi)",
      "^(1 / psi) - k2 * C * x1"
    )
  ) |>
  add_ode("x2", "k2 * C * x1 - k1 * x2") |>
  add_ode("x3", "k1 * (x2 - x3)") |>
  add_ode("x4", "k1 * (x3 - x4)")

models$R10_dynamic_compartment <-
  qsp_model("R10 dynamic compartment", time_unit = "h") |>
  add_compartment("V", volume = 2, unit = "L") |>
  add_species("S", "V", initial = 10, unit = "mg/L") |>
  add_parameter("g", value = 0.5, unit = "L/h") |>
  add_parameter("k", value = 0.1, unit = "1/h") |>
  add_ode("V", "g") |>
  add_ode("S", "-k * S - S * g / V", basis = "concentration")

models$R11_assignment_rule <-
  qsp_model("R11 assignment rules", time_unit = "h") |>
  add_compartment("central", volume = 10, unit = "L") |>
  add_species("Drug", "central", initial = 5, unit = "mg/L") |>
  add_parameter("k0", value = 0.2, unit = "1/h") |>
  add_parameter("a", value = 0.1, unit = "1/h") |>
  add_parameter("kel", value = 0, unit = "1/h") |>
  add_rule("assignment", "kel", "k0 * (1 + a * time)") |>
  add_parameter("WT", value = 70, unit = "kg") |>
  add_parameter("dose_per_kg", value = 0.5, unit = "mg/kg") |>
  add_parameter("total_dose", value = 0, unit = "mg") |>
  add_rule("assignment", "total_dose", "dose_per_kg * WT") |>
  add_ode("Drug", "-kel * Drug", basis = "concentration") |>
  add_observable("Drug_ug_mL", "Drug", "ug/mL")

models$R12_events <-
  qsp_model("R12 state and time events", time_unit = "h") |>
  add_state("x", initial = 1, unit = "1") |>
  add_parameter("k", value = 1, unit = "1/h") |>
  add_parameter("k_late", value = 0.5, unit = "1/h") |>
  add_parameter("thr", value = 0.4, unit = "1") |>
  add_parameter("x_reset", value = 1, unit = "1") |>
  add_parameter("t_switch", value = 2.5, unit = "h") |>
  add_ode("x", "-k * x") |>
  add_event("reset", "x < thr", c(x = "x_reset")) |>
  add_event("switch", "time >= t_switch", c(k = "k_late"), priority = 1)

models$R13_dae <-
  qsp_model("R13 differential-algebraic model", time_unit = "h") |>
  add_state("y", initial = 1, unit = "1") |>
  add_parameter("k", value = 0.7, unit = "1/h") |>
  add_parameter("w", value = 0.9, unit = "1") |>
  add_parameter("u", value = 0.5, unit = "1") |>
  add_rule("algebraic", "w", "w - y") |>
  add_rule("algebraic", "u", "u - y^2") |>
  add_ode("y", "-k * w") |>
  add_observable("w_obs", "w", "1") |>
  add_observable("u_obs", "u", "1")

models$R14_birth_death <-
  qsp_model("R14 stochastic birth-death", time_unit = "h") |>
  add_compartment("cell", volume = 1, unit = "L") |>
  add_species(
    "X",
    "cell",
    initial = 0,
    unit = "item",
    initial_type = "amount"
  ) |>
  add_parameter("kb", value = 10, unit = "item/h") |>
  add_parameter("kd", value = 0.1, unit = "1/h") |>
  add_reaction("birth", "-> X", rate = "kb", rate_basis = "amount") |>
  add_reaction("death", "X ->", rate = "kd * amount(X)", rate_basis = "amount")

models$R15_ux_example <-
  qsp_model("PK model", time_unit = "h") |>
  add_compartment("central", volume = 3, unit = "L") |>
  add_species("Drug", compartment = "central", initial = 0, unit = "mg/L") |>
  add_parameter("CL", value = 5, unit = "L/h") |>
  add_ode(
    target = "Drug",
    rhs = "-CL / central * Drug",
    basis = "concentration"
  )

models$R16_initialisation_order <-
  qsp_model("R16 initialisation order", time_unit = "h") |>
  add_compartment("central", volume = 2, unit = "L") |>
  add_species("S", "central", initial = 1, unit = "mg/L") |>
  add_parameter("p", value = 1, unit = "mg") |>
  add_parameter("q", value = 0, unit = "mg") |>
  add_rule("initial", "q", "10 * p") |>
  add_rule("initial", "amount(S)", "q") |>
  add_parameter("S_double", value = 0, unit = "mg/L") |>
  add_rule("assignment", "S_double", "2 * S") |>
  add_state("E", initial = 0, unit = "mg") |>
  add_parameter("t_zero", value = 0, unit = "h") |>
  add_event("record", "time >= t_zero", c(E = "amount(S)"))

for (name in names(models)) {
  validate(models[[name]])
  write_model(
    models[[name]],
    file.path(examples_dir, paste0(name, ".qsp.json")),
    overwrite = TRUE
  )
}

# --- independent RK4 references --------------------------------------------------

# Binary connections keep LF line endings on Windows.
write_lf <- function(lines, path) {
  con <- file(path, open = "wb")
  on.exit(close(con))
  writeLines(lines, con, sep = "\n", useBytes = TRUE)
}

rk4 <- function(f, y0, times, h) {
  out <- matrix(NA_real_, length(times), length(y0))
  y <- y0
  t <- 0
  out_i <- 1L
  if (times[1] == 0) {
    out[1, ] <- y
    out_i <- 2L
  }
  n_steps <- round(max(times) / h)
  stopifnot(abs(n_steps * h - max(times)) < 1e-9)
  for (s in seq_len(n_steps)) {
    k1 <- f(t, y)
    k2 <- f(t + h / 2, y + h / 2 * k1)
    k3 <- f(t + h / 2, y + h / 2 * k2)
    k4 <- f(t + h, y + h * k3)
    y <- y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    t <- s * h
    while (out_i <= length(times) && abs(times[out_i] - t) < h / 2) {
      out[out_i, ] <- y
      out_i <- out_i + 1L
    }
  }
  out
}

richardson <- function(f, y0, times, h) {
  coarse <- rk4(f, y0, times, h)
  fine <- rk4(f, y0, times, h / 2)
  list(value = fine + (fine - coarse) / 15, error = abs(fine - coarse) / 15)
}

metric <- function(y, ref) {
  max(abs(y - ref) / pmax(abs(ref), 1e-3 * max(abs(ref))))
}

numerical <- list(
  R07_tmdd = list(
    times = seq(0, 168, by = 2),
    dose = dose("L", amount = 100, unit = "nmol"),
    outputs = c("L", "R", "P"),
    h = 0.002,
    y0 = c(L = 50, R = 4, P = 0),
    f = function(t, y) {
      kon <- 0.1
      koff <- 0.01
      kel <- 0.05
      ksyn <- 1
      kdeg <- 0.25
      kint <- 0.1
      bind <- kon * y[1] * y[2] - koff * y[3]
      c(-bind - kel * y[1], ksyn - kdeg * y[2] - bind, bind - kint * y[3])
    }
  ),
  R08_indirect_response = list(
    times = seq(0, 48, by = 1),
    dose = NULL,
    outputs = c("C", "R1", "R2", "R3", "R4"),
    h = 0.002,
    y0 = c(C = 5, R1 = 10, R2 = 10, R3 = 10, R4 = 10),
    f = function(t, y) {
      k <- 0.3
      kin <- 2
      kout <- 0.2
      Imax <- 0.8
      IC50 <- 1
      Emax <- 3
      EC50 <- 2
      C <- y[1]
      inh <- Imax * C / (IC50 + C)
      sti <- Emax * C / (EC50 + C)
      c(
        -k * C,
        kin * (1 - inh) - kout * y[2],
        kin - kout * (1 - inh) * y[3],
        kin * (1 + sti) - kout * y[4],
        kin - kout * (1 + sti) * y[5]
      )
    }
  ),
  R09_tumor_growth_inhibition = list(
    times = seq(0, 30, by = 0.5),
    dose = NULL,
    outputs = c("C", "x1", "x2", "x3", "x4", "w"),
    h = 0.0005,
    y0 = c(C = 5, x1 = 100, x2 = 0, x3 = 0, x4 = 0),
    f = function(t, y) {
      k <- 0.5
      l0 <- 0.3
      l1 <- 50
      psi <- 20
      k1 <- 0.8
      k2 <- 0.05
      w <- sum(y[2:5])
      growth <- l0 * y[2] / (1 + (l0 / l1 * w)^psi)^(1 / psi)
      c(
        -k * y[1],
        growth - k2 * y[1] * y[2],
        k2 * y[1] * y[2] - k1 * y[3],
        k1 * (y[3] - y[4]),
        k1 * (y[4] - y[5])
      )
    }
  )
)

manifest <- character()
for (name in names(numerical)) {
  spec <- numerical[[name]]
  model <- models[[name]]
  hi <- simulate(
    model,
    times = spec$times,
    dose = spec$dose,
    outputs = spec$outputs,
    rtol = 1e-12,
    atol = 1e-14
  )
  ref <- richardson(spec$f, spec$y0, spec$times, spec$h)
  values <- ref$value
  colnames(values) <- names(spec$y0)
  if ("w" %in% spec$outputs) {
    values <- cbind(values, w = rowSums(values[, c("x1", "x2", "x3", "x4")]))
  }
  values <- values[, spec$outputs, drop = FALSE]
  for (out in spec$outputs) {
    agreement <- metric(hi$values[, out], values[, out])
    estimate <- if (out %in% names(spec$y0)) {
      max(
        ref$error[, match(out, names(spec$y0))] /
          pmax(abs(values[, out]), 1e-3 * max(abs(values[, out])))
      )
    } else {
      0
    }
    cat(sprintf(
      "%-28s %-3s agreement %.2e  RK4 error estimate %.2e\n",
      name,
      out,
      agreement,
      estimate
    ))
    if (agreement > 1e-9 || estimate > 1e-11) {
      stop("reference for ", name, "/", out, " not accepted")
    }
  }
  csv <- file.path(reference_dir, paste0(name, ".csv"))
  df <- data.frame(time = spec$times, values, check.names = FALSE)
  lines <- c(
    paste(names(df), collapse = ","),
    apply(df, 1, function(row) paste(sprintf("%.17g", row), collapse = ","))
  )
  write_lf(lines, csv)
}

files <- c(
  list.files(examples_dir, pattern = "\\.qsp\\.json$", full.names = TRUE),
  list.files(reference_dir, pattern = "\\.csv$", full.names = TRUE)
)
manifest <- sprintf(
  "%s  %s",
  tools::sha256sum(files),
  sub("^.*/(inst|tests)/", "\\1/", files)
)
write_lf(
  c(
    "# SHA-256 of files generated by tools/make-reference.R",
    manifest
  ),
  file.path(reference_dir, "MANIFEST")
)
cat(
  "Wrote",
  length(models),
  "models and",
  length(numerical),
  "numerical references.\n"
)
