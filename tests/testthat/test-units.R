unit_info <- function(x) qspforge:::qsp_unit_info(x)
factor <- function(from, to) qspforge:::qsp_unit_factor(from, to)

test_that("every recognised unit parses with the right category", {
  amount <- c(
    "kg",
    "g",
    "mg",
    "ug",
    "ng",
    "pg",
    "mol",
    "mmol",
    "umol",
    "nmol",
    "pmol",
    "fmol",
    "item"
  )
  volume <- c("L", "dL", "mL", "uL")
  time <- c("s", "min", "h", "day", "week")
  for (u in amount) {
    expect_identical(unit_info(u)$category, "amount", info = u)
  }
  for (u in volume) {
    expect_identical(unit_info(u)$category, "volume", info = u)
  }
  for (u in time) {
    expect_identical(unit_info(u)$category, "time", info = u)
  }
  for (u in c("m", "cm", "mm")) {
    expect_identical(unit_info(u)$category, "other", info = u)
  }
  expect_identical(unit_info("1")$category, "dimensionless")
})

test_that("compound units parse with the documented associativity", {
  expect_identical(unit_info("mg/L")$category, "concentration")
  expect_identical(unit_info("nmol/L")$category, "concentration")
  expect_identical(unit_info("item/uL")$category, "concentration")
  expect_identical(
    unit_info("L/h")$dimensions,
    c(mass = 0L, substance = 0L, item = 0L, length = 3L, time = -1L)
  )
  expect_identical(
    unit_info("1/h")$dimensions,
    c(mass = 0L, substance = 0L, item = 0L, length = 0L, time = -1L)
  )
  # Left-associative: L/nmol/h = L / (nmol * h)
  expect_identical(
    unit_info("L/nmol/h")$dimensions,
    c(mass = 0L, substance = -1L, item = 0L, length = 3L, time = -1L)
  )
  # mg/kg/day = (mass/mass)/time
  expect_identical(
    unit_info("mg/kg/day")$dimensions,
    c(mass = 0L, substance = 0L, item = 0L, length = 0L, time = -1L)
  )
  expect_identical(
    unit_info("mg/(L*h)")$dimensions,
    unit_info("mg/L/h")$dimensions
  )
})

test_that("mm3 and mm^3 are the same volume unit", {
  expect_identical(unit_info("mm3")$category, "volume")
  expect_identical(unit_info("mm3")$dimensions, unit_info("mm^3")$dimensions)
  expect_identical(factor("mm3", "mm^3"), 1)
  expect_identical(factor("cm3", "mL"), 1)
  expect_identical(unit_info("m^-1")$dimensions[["length"]], -1L)
})

test_that("conversion factors are exact", {
  expect_identical(factor("mg", "ug"), 1000)
  expect_identical(factor("ug", "mg"), 0.001)
  expect_identical(factor("ng/mL", "mg/L"), 0.001)
  expect_identical(factor("mg/L", "ug/mL"), 1)
  expect_identical(factor("h", "min"), 60)
  expect_identical(factor("day", "h"), 24)
  expect_identical(factor("week", "day"), 7)
  expect_identical(factor("1/h", "1/min"), 1 / 60)
  expect_identical(factor("L", "mL"), 1000)
  expect_identical(factor("dL", "mL"), 100)
  expect_identical(factor("nmol/L", "pmol/mL"), 1)
  expect_identical(factor("mg/kg", "1"), 1e-6)
  expect_identical(factor("L/h", "mL/min"), 1000 / 60)
})

test_that("conversion between different dimensions is a unit error", {
  expect_error(factor("mg", "mol"), class = "qspforge_unit_error")
  expect_error(factor("item", "mol"), class = "qspforge_unit_error")
  expect_error(factor("mg", "h"), class = "qspforge_unit_error")
  expect_error(factor("L", "m"), class = "qspforge_unit_error")
})

test_that("invalid unit strings are rejected with a unit error", {
  bad <- c(
    "",
    "l",
    "ml",
    "mcg",
    "hr",
    "mg /L",
    " mg",
    "mg/",
    "/L",
    "mg//L",
    "2",
    "10",
    "1mg",
    "mg^0",
    "mg^",
    "mg^x",
    "(mg/L",
    "mg/L)",
    "mg*",
    "kg-1",
    "%",
    "µg",
    "mg/L ",
    "m^1000"
  )
  for (u in bad) {
    expect_error(unit_info(u), class = "qspforge_unit_error", info = u)
  }
})

test_that("unknown symbols suggest the recognised units", {
  cnd <- tryCatch(unit_info("mcg"), qspforge_unit_error = function(e) e)
  expect_match(conditionMessage(cnd), "unknown unit symbol 'mcg'")
  expect_match(cnd$suggestion, "Recognised units: kg, g, mg")
  expect_match(cnd$suggestion, "case-sensitive")
})

test_that("combined units simplify identical symbols for display", {
  combine <- qspforge:::qsp_unit_combine
  expect_identical(combine("mg/L", "*", "L")$display, "mg")
  expect_identical(combine("mg/L", "*", "L")$category, "amount")
  expect_identical(combine("nmol/L", "*", "mL")$display, "nmol*mL/L")
  expect_identical(combine("nmol/L", "*", "mL")$category, "amount")
  expect_identical(combine("nmol/L", "*", "mL")$scale, 1e-12)
  expect_identical(combine("mg", "/", "L")$display, "mg/L")
  expect_identical(combine("L", "/", "h")$display, "L/h")
  expect_identical(combine("1", "/", "h")$display, "1/h")
  expect_identical(combine("h", "/", "h")$display, "1")
  expect_identical(combine("mm", "*", "mm^2")$display, "mm^3")
})

test_that("qsp_check_unit enforces categories with component context", {
  info <- qspforge:::qsp_check_unit(
    "L",
    "volume",
    "compartment",
    "central",
    "Compartment volume"
  )
  expect_identical(info$category, "volume")
  cnd <- tryCatch(
    qspforge:::qsp_check_unit(
      "mg",
      "volume",
      "compartment",
      "central",
      "Compartment volume"
    ),
    qspforge_unit_error = function(e) e
  )
  expect_identical(cnd$component, "compartment")
  expect_identical(cnd$component_id, "central")
  expect_match(conditionMessage(cnd), "must have volume units")
  cnd <- tryCatch(
    qspforge:::qsp_check_unit(
      "lit",
      "volume",
      "compartment",
      "central",
      "Compartment volume"
    ),
    qspforge_unit_error = function(e) e
  )
  expect_identical(cnd$component_id, "central")
  expect_match(cnd$suggestion, "Recognised units")
})
