nm_model <- function() {
  qsp_model("PK", time_unit = "h") |>
    add_compartment("central", volume = 10, unit = "L") |>
    add_species("Drug", compartment = "central", initial = 0, unit = "mg/L") |>
    add_parameter("CL", value = 3, unit = "L/h") |>
    add_parameter("WT", value = 70, unit = "1") |>
    add_ode(
      target = "Drug",
      rhs = "-CL * (WT / 70) / central * Drug",
      basis = "concentration"
    )
}

test_that("nonmem_data converts doses, observations and covariates", {
  nm <- data.frame(
    id = c(1, 1, 1, 1, 2, 2, 2),
    time = c(0, 1, 2, 4, 0, 2, 4),
    evid = c(1, 0, 0, 0, 1, 0, 0),
    amt = c(100, 0, 0, 0, 50, 0, 0),
    rate = c(0, 0, 0, 0, 25, 0, 0),
    addl = c(2, 0, 0, 0, 0, 0, 0),
    ii = c(12, 0, 0, 0, 0, 0, 0),
    cmt = 1,
    dv = c(NA, 8, 6, NA, NA, 3, 2),
    mdv = c(1, 0, 0, 1, 1, 0, 0),
    wt = c(60, 60, 60, 60, 90, 90, 90)
  )
  d <- nonmem_data(nm, c("1" = "Drug"), "mg", covariates = "WT")
  expect_s3_class(d, "qsp_nonmem")
  expect_named(d$doses, c("1", "2"))
  d1 <- d$doses[["1"]][[1]]
  expect_equal(d1$n, 3)
  expect_equal(d1$interval, 12)
  expect_identical(d1$type, "bolus")
  d2 <- d$doses[["2"]][[1]]
  expect_identical(d2$type, "infusion")
  expect_equal(d2$infusion_duration, 2)
  expect_equal(d$observations$value, c(8, 6, 3, 2))
  expect_equal(d$observations$id, c(1L, 1L, 2L, 2L))
  expect_identical(unique(d$observations$observable), "Drug")
  expect_equal(d$covariates, data.frame(id = 1:2, WT = c(60, 90)))
  expect_output(print(d), "2 subjects, 2 dose records, 4 observations")
})

test_that("nonmem_data infers EVID from AMT and keeps LLOQ and DV unit", {
  nm <- data.frame(
    ID = c(1, 1, 1),
    TIME = c(0, 1, 2),
    AMT = c(10, 0, 0),
    CMT = c(1, 2, 2),
    DV = c(NA, 500, NA),
    LLOQ = c(NA, 1, 1)
  )
  d <- nonmem_data(
    nm,
    c("1" = "Drug"),
    "mg",
    observables = c("2" = "Drug"),
    dv_unit = "ug/L"
  )
  expect_length(d$doses[["1"]], 1L)
  expect_equal(nrow(d$observations), 2L)
  expect_true(is.na(d$observations$value[2]))
  expect_equal(d$observations$lloq, c(1, 1))
  expect_identical(d$observations$unit, c("ug/L", "ug/L"))
})

test_that("nonmem_data rejects unsupported records", {
  base <- data.frame(
    ID = c(1, 1),
    TIME = c(0, 1),
    EVID = c(1, 0),
    AMT = c(10, 0),
    CMT = 1,
    DV = c(NA, 1)
  )
  map <- c("1" = "Drug")
  expect_error(
    nonmem_data(transform(base, SS = c(1, 0)), map, "mg"),
    "Steady-state"
  )
  expect_error(
    nonmem_data(transform(base, EVID = c(4, 0)), map, "mg"),
    "EVID 4"
  )
  expect_error(
    nonmem_data(transform(base, RATE = c(-2, 0)), map, "mg"),
    "RATE -1"
  )
  expect_error(nonmem_data(transform(base, CMT = c(3, 1)), map, "mg"), "CMT 3")
  expect_error(nonmem_data(transform(base, ADDL = c(2, 0)), map, "mg"), "II")
  expect_error(
    nonmem_data(transform(base, DV = c(NA, NA)), map, "mg"),
    "missing DV"
  )
  expect_error(
    nonmem_data(transform(base, WT = c(60, 61)), map, "mg", covariates = "WT"),
    "time-varying"
  )
  expect_error(nonmem_data(base[, -2], map, "mg"), "TIME")
  expect_error(nonmem_data(base, c("Drug"), "mg"), "named by CMT")
})

test_that("population() keeps subject IDs and simulates per-subject doses", {
  model <- nm_model()
  nm <- data.frame(
    ID = c(3, 3, 7, 7),
    TIME = c(0, 2, 0, 2),
    AMT = c(100, 0, 200, 0),
    CMT = 1,
    DV = c(NA, 1, NA, 1),
    WT = c(50, 50, 100, 100)
  )
  d <- nonmem_data(nm, c("1" = "Drug"), "mg", covariates = "WT")
  pop <- population(model, parameters = d$covariates)
  expect_identical(pop$subject, c(3L, 7L))
  res <- simulate(pop, dose = d$doses, times = c(1, 4), outputs = "Drug")
  df <- as.data.frame(res)
  expect_identical(unique(df$subject), c(3L, 7L))
  one <- simulate(
    model,
    dose = dose("Drug", 200, "mg"),
    times = c(1, 4),
    outputs = "Drug",
    variant = variant(parameters = c(WT = 100))
  )
  expect_equal(
    unname(res$values[res$subject == 7L, "Drug"]),
    unname(one$values[, "Drug"]),
    tolerance = 1e-10
  )
  expect_error(
    population(model, parameters = data.frame(id = c(1, 1), WT = 1:2)),
    "distinct"
  )
})

test_that("fit() uses doses and covariates from nonmem_data", {
  model <- nm_model()
  times <- c(0.5, 2, 6, 12)
  wt <- c(50, 70, 100)
  amt <- c(100, 150, 200)
  rows <- list()
  for (i in 1:3) {
    s <- simulate(
      model,
      dose = dose("Drug", amt[i], "mg"),
      times = times,
      outputs = "Drug",
      variant = variant(parameters = c(CL = 5, WT = wt[i]))
    )
    rows[[i]] <- data.frame(
      ID = i,
      TIME = c(0, times),
      EVID = c(1, rep(0, 4)),
      AMT = c(amt[i], rep(0, 4)),
      CMT = 1,
      DV = c(NA, unname(s$values[, "Drug"])),
      WT = wt[i]
    )
  }
  d <- nonmem_data(
    do.call(rbind, rows),
    c("1" = "Drug"),
    "mg",
    covariates = "WT"
  )
  f <- fit(model, d, parameters = "CL")
  expect_equal(f$estimates$estimate, 5, tolerance = 1e-6)
  # Ignoring the covariate gives a worse fit.
  g <- fit(model, d$observations, parameters = "CL", dose = d$doses)
  expect_gt(g$objective, f$objective)
  expect_error(fit(model, d, parameters = c("CL", "WT")), "both a covariate")
  expect_error(
    fit(
      model,
      d$observations,
      parameters = "CL",
      dose = d$doses,
      covariates = d$covariates[1:2, ]
    ),
    "subject 3"
  )
})
