# --- dose() --------------------------------------------------------------------

test_that("repeated dosing uses n as the total number of doses (spec 19.3)", {
  d <- dose(target = "Drug", amount = 100, unit = "mg", time = 0,
            interval = 24, n = 7)
  expect_s3_class(d, "qsp_dose")
  sched <- as.data.frame(d)
  expect_identical(sched$time, c(0, 24, 48, 72, 96, 120, 144))
  expect_identical(sched$type, rep("bolus", 7))
  expect_identical(sched$amount_applied, rep(100, 7))
  expect_true(all(is.na(sched$rate)))
})

test_that("lag and bioavailability are applied", {
  d <- dose("Depot", 200, "mg", time = 1, interval = 12, n = 2, lag = 0.5,
            bioavailability = 0.8)
  sched <- as.data.frame(d)
  expect_identical(sched$time, c(1.5, 13.5))
  expect_identical(sched$amount_applied, c(160, 160))
})

test_that("infusions are defined by rate or duration", {
  by_duration <- dose("Drug", 100, "mg", duration = 2)
  expect_identical(by_duration$type, "infusion")
  expect_identical(by_duration$infusion_duration, 2)
  s <- as.data.frame(by_duration)
  expect_identical(s$rate, 50)
  expect_identical(s$end_time, 2)
  by_rate <- dose("Drug", 100, "mg", rate = 25, time = 1)
  expect_identical(by_rate$infusion_duration, 4)
  expect_identical(as.data.frame(by_rate)$end_time, 5)
  f <- as.data.frame(dose("Drug", 100, "mg", duration = 2,
                          bioavailability = 0.5))
  expect_identical(f$rate, 25)
  expect_error(dose("Drug", 100, "mg", rate = 25, duration = 4),
               class = "qspforge_error")
})

test_that("dose arguments are validated", {
  expect_error(dose("Drug", 0, "mg"), class = "qspforge_error")
  expect_error(dose("Drug", -1, "mg"), class = "qspforge_error")
  expect_error(dose("Drug", 1, "mg/L"), class = "qspforge_unit_error")
  expect_error(dose("Drug", 1, "kilo"), class = "qspforge_unit_error")
  expect_error(dose("Drug", 1, "mg", time = -1), class = "qspforge_error")
  expect_error(dose("Drug", 1, "mg", n = 2), class = "qspforge_error")
  expect_error(dose("Drug", 1, "mg", n = 2.5, interval = 1),
               class = "qspforge_error")
  expect_error(dose("Drug", 1, "mg", n = 0), class = "qspforge_error")
  expect_error(dose("Drug", 1, "mg", interval = 24), class = "qspforge_error")
  expect_error(dose("Drug", 1, "mg", n = 2, interval = 0),
               class = "qspforge_error")
  expect_error(dose("Drug", 1, "mg", lag = -1), class = "qspforge_error")
  expect_error(dose("Drug", 1, "mg", bioavailability = 0),
               class = "qspforge_error")
  expect_error(dose("Drug", 1, "mg", bioavailability = 1.1),
               class = "qspforge_error")
  expect_error(dose("Drug", 1, "mg", rate = 0), class = "qspforge_error")
  expect_error(dose("Drug", 1, "mg", duration = -1), class = "qspforge_error")
  expect_error(dose(1, 1, "mg"), class = "qspforge_error")
})

test_that("dose print and list normalisation", {
  expect_output(print(dose("Drug", 100, "mg", interval = 24, n = 3)),
                "3 doses every 24")
  expect_output(print(dose("Drug", 100, "mg", duration = 2)), "infusion")
  d <- dose("Drug", 1, "mg")
  expect_identical(qspforge:::qsp_as_dose_list(NULL), list())
  expect_identical(qspforge:::qsp_as_dose_list(d), list(d))
  expect_identical(qspforge:::qsp_as_dose_list(list(a = d, d)), list(d, d))
  expect_error(qspforge:::qsp_as_dose_list(list(d, 1)), class = "qspforge_error")
  expect_error(qspforge:::qsp_as_dose_list(list()), class = "qspforge_error")
})

# --- variant() -------------------------------------------------------------------

test_that("variants store named values", {
  v <- variant(parameters = c(CL = 4.2, V = 35), initials = c(Target = 12))
  expect_s3_class(v, "qsp_variant")
  expect_identical(v$parameters, c(CL = 4.2, V = 35))
  expect_identical(v$initials, c(Target = 12))
  expect_length(v$compartments, 0)
  df <- as.data.frame(v)
  expect_identical(df$kind, c("parameter", "parameter", "initial"))
  expect_output(print(v), "parameters: CL = ")
})

test_that("variant arguments are validated", {
  expect_error(variant(), class = "qspforge_error")
  expect_error(variant(parameters = c(1, 2)), class = "qspforge_error")
  expect_error(variant(parameters = c(CL = "1")), class = "qspforge_error")
  expect_error(variant(parameters = c(CL = NA)), class = "qspforge_error")
  expect_error(variant(parameters = c(CL = Inf)), class = "qspforge_error")
  expect_error(variant(parameters = c(CL = 1, CL = 2)), class = "qspforge_error")
  expect_error(variant(parameters = c("C L" = 1)),
               class = "qspforge_validation_error")
  expect_error(variant(compartments = c(central = 0)), class = "qspforge_error")
})

test_that("multiple variants are applied left to right", {
  v1 <- variant(parameters = c(CL = 1, V = 10))
  v2 <- variant(parameters = c(CL = 2), initials = c(Drug = 5))
  merged <- qspforge:::qsp_merge_variants(list(v1, v2))
  expect_identical(merged$parameters, c(CL = 2, V = 10))
  expect_identical(merged$initials, c(Drug = 5))
  expect_identical(qspforge:::qsp_merge_variants(list(v2, v1))$parameters,
                   c(CL = 1, V = 10))
})

# --- checks against a model ------------------------------------------------------

scenario_model <- function() {
  qsp_model("m", "h") |>
    add_compartment("central", 3, "L") |>
    add_species("Drug", "central", 0, "mg/L") |>
    add_species("Mol", "central", 0, "nmol", initial_type = "amount") |>
    add_species("Bound", "central", 0, "mg/L") |>
    add_state("Tumor", 100, "mm3", nonnegative = TRUE) |>
    add_parameter("CL", 5, "L/h") |>
    add_parameter("CLi", 5, "L/h") |>
    add_parameter("Vx", 1, "L") |>
    add_rule("assignment", "Bound", "Drug") |>
    add_rule("initial", "CLi", "CL")
}

test_that("species amount units are derived from the compartment", {
  m <- scenario_model()
  expect_identical(qspforge:::qsp_species_amount_unit(m, "Drug"), "mg")
  expect_identical(qspforge:::qsp_species_amount_unit(m, "Mol"), "nmol")
  expect_identical(qspforge:::qsp_species_concentration_unit(m, "Mol"), "nmol/L")
})

test_that("doses must target non-rule species with compatible units", {
  m <- scenario_model()
  ok <- qspforge:::qsp_check_doses(m, list(dose("Drug", 100, "mg"),
                                           dose("Drug", 1, "g"),
                                           dose("Mol", 2, "umol")))
  expect_true(ok)
  expect_error(qspforge:::qsp_check_doses(m, list(dose("Nope", 1, "mg"))),
               class = "qspforge_validation_error")
  cnd <- tryCatch(qspforge:::qsp_check_doses(m, list(dose("CL", 1, "mg"))),
                  qspforge_error = function(e) e)
  expect_match(conditionMessage(cnd), "it is a parameter, not a species")
  expect_error(qspforge:::qsp_check_doses(m, list(dose("Tumor", 1, "mg"))),
               class = "qspforge_validation_error")
  expect_error(qspforge:::qsp_check_doses(m, list(dose("Bound", 1, "mg"))),
               class = "qspforge_validation_error")
  expect_error(qspforge:::qsp_check_doses(m, list(dose("Drug", 1, "nmol"))),
               class = "qspforge_unit_error")
})

test_that("variants are checked against the model", {
  m <- scenario_model()
  check <- function(v) qspforge:::qsp_check_variants(m, list(v))
  expect_true(check(variant(parameters = c(CL = 2), initials = c(Drug = 1),
                            compartments = c(central = 5))))
  expect_true(check(variant(initials = c(Tumor = 50))))
  expect_error(check(variant(parameters = c(Nope = 1))),
               class = "qspforge_validation_error")
  expect_error(check(variant(parameters = c(Drug = 1))),
               class = "qspforge_validation_error")
  expect_error(check(variant(initials = c(CL = 1))),
               class = "qspforge_validation_error")
  expect_error(check(variant(compartments = c(Drug = 1))),
               class = "qspforge_validation_error")
  expect_error(check(variant(initials = c(Bound = 1))),
               class = "qspforge_validation_error")
  # D-031: a variant must not set a target of an initial rule
  cnd <- tryCatch(check(variant(parameters = c(CLi = 1))),
                  qspforge_error = function(e) e)
  expect_s3_class(cnd, "qspforge_validation_error")
  expect_match(conditionMessage(cnd), "initial rule")
  expect_error(check(variant(initials = c(Tumor = -1))),
               class = "qspforge_validation_error")
})
