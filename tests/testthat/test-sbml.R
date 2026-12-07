skip_if_not_installed("xml2")

sbml_file <- function(body, level = 3, version = 2, model_attrs = "") {
  ns <- if (level == 3) {
    sprintf("http://www.sbml.org/sbml/level3/version%d/core", version)
  } else {
    sprintf("http://www.sbml.org/sbml/level2/version%d", version)
  }
  path <- withr::local_tempfile(fileext = ".xml", .local_envir = parent.frame())
  writeLines(
    c(
      '<?xml version="1.0" encoding="UTF-8"?>',
      sprintf(
        '<sbml xmlns="%s" level="%d" version="%d"><model id="m" name="test" %s>',
        ns,
        level,
        version,
        model_attrs
      ),
      body,
      "</model></sbml>"
    ),
    path
  )
  path
}

mathml <- function(x) {
  paste0('<math xmlns="http://www.w3.org/1998/Math/MathML">', x, "</math>")
}

decay_body <- function(param_units = ' units="per_second"') {
  paste0(
    '<listOfUnitDefinitions><unitDefinition id="per_second"><listOfUnits>',
    '<unit kind="second" exponent="-1" scale="0" multiplier="1"/>',
    "</listOfUnits></unitDefinition></listOfUnitDefinitions>",
    '<listOfCompartments><compartment id="c" size="2" units="litre" ',
    'spatialDimensions="3" constant="true"/></listOfCompartments>',
    '<listOfSpecies><species id="A" compartment="c" initialConcentration="10" ',
    'substanceUnits="mole" hasOnlySubstanceUnits="false" ',
    'boundaryCondition="false" constant="false"/></listOfSpecies>',
    '<listOfParameters><parameter id="k" value="0.5"',
    param_units,
    ' constant="true"/></listOfParameters>',
    '<listOfReactions><reaction id="r1" reversible="false">',
    '<listOfReactants><speciesReference species="A" stoichiometry="1" ',
    'constant="true"/></listOfReactants><kineticLaw>',
    mathml("<apply><times/><ci>c</ci><ci>k</ci><ci>A</ci></apply>"),
    "</kineticLaw></reaction></listOfReactions>"
  )
}

test_that("a Level 3 model is imported and matches the analytic solution", {
  m <- read_model(
    sbml_file(decay_body(), model_attrs = 'timeUnits="second"'),
    format = "sbml"
  )
  expect_s3_class(m, "qsp_model")
  expect_identical(m$time_unit, "s")
  expect_identical(m$compartments$c$unit, "L")
  validate(m)
  r <- as.data.frame(simulate(
    m,
    times = c(0, 1, 2),
    rtol = 1e-10,
    atol = 1e-12
  ))
  expect_equal(
    r$A,
    10 * exp(-0.5 * c(0, 1, 2)),
    tolerance = 1e-7,
    ignore_attr = TRUE
  )
})

test_that("missing parameter units are inferred from the equations", {
  m <- read_model(
    sbml_file(decay_body(""), model_attrs = 'timeUnits="second"'),
    format = "sbml"
  )
  expect_identical(m$parameters$k$unit, "1/s")
  rep <- import_report(m)
  expect_true(any(rep$id == "k" & rep$action == "unit inferred"))
})

test_that("Level 2 defaults and a redefined time unit are used", {
  body <- sub(
    '<listOfUnitDefinitions>',
    paste0(
      '<listOfUnitDefinitions><unitDefinition id="time"><listOfUnits>',
      '<unit kind="second" multiplier="3600"/></listOfUnits></unitDefinition>'
    ),
    decay_body(""),
    fixed = TRUE
  )
  m <- read_model(sbml_file(body, level = 2, version = 4), format = "sbml")
  expect_identical(m$time_unit, "h")
  expect_identical(m$parameters$k$unit, "1/h")
})

test_that("report mode keeps the numbers of the file despite declared units", {
  # k is declared per minute, but SBML simulators use 0.5 per second as
  # written (the model time unit is the second)
  body <- sub(
    'scale="0" multiplier="1"',
    'scale="0" multiplier="60"',
    decay_body(),
    fixed = TRUE
  )
  path <- sbml_file(body, model_attrs = 'timeUnits="second"')
  m <- read_model(path, format = "sbml")
  r <- as.data.frame(simulate(m, times = c(0, 1), rtol = 1e-10, atol = 1e-12))
  expect_equal(r$A[[2]], 10 * exp(-0.5), tolerance = 1e-7, ignore_attr = TRUE)
  expect_true(any(import_report(m)$action == "declared unit not used"))
  # strict mode honours the declared unit and converts it
  s <- read_model(path, format = "sbml", unit_check = "strict")
  expect_identical(s$parameters$k$unit, "1/min")
  r2 <- as.data.frame(simulate(s, times = c(0, 60), rtol = 1e-10, atol = 1e-12))
  expect_equal(r2$A[[2]], 10 * exp(-0.5), tolerance = 1e-6, ignore_attr = TRUE)
})

test_that("report mode lists unit mismatches as notes and still simulates", {
  # the rate k * A has unit 1/s * mol/L but must be mol/s: inconsistent
  body <- sub(
    "<apply><times/><ci>c</ci><ci>k</ci><ci>A</ci></apply>",
    "<apply><plus/><apply><times/><ci>c</ci><ci>k</ci><ci>A</ci></apply><ci>A</ci></apply>",
    decay_body(),
    fixed = TRUE
  )
  path <- sbml_file(body, model_attrs = 'timeUnits="second"')
  m <- read_model(path, format = "sbml")
  v <- qspforge:::qsp_validate_model(m)
  expect_equal(nrow(v$issues), 0L)
  expect_true(any(grepl("Unit mismatch", v$notes)))
  expect_no_error(simulate(m, end = 1, step = 0.5))
  strict <- set_unit_check(m, "strict")
  expect_error(validate(strict), class = "qspforge_error")
})

test_that("hasOnlySubstanceUnits species are amounts in expressions", {
  body <- gsub(
    'hasOnlySubstanceUnits="false"',
    'hasOnlySubstanceUnits="true"',
    decay_body(),
    fixed = TRUE
  )
  body <- sub("initialConcentration", "initialAmount", body, fixed = TRUE)
  body <- sub("<ci>c</ci><ci>k</ci>", "<ci>k</ci>", body, fixed = TRUE)
  m <- read_model(
    sbml_file(body, model_attrs = 'timeUnits="second"'),
    format = "sbml"
  )
  expect_match(m$reactions$r1$rate, "amount(A)", fixed = TRUE)
  r <- as.data.frame(simulate(
    m,
    times = c(0, 1),
    outputs = "amount(A)",
    rtol = 1e-10,
    atol = 1e-12
  ))
  expect_equal(
    r[["amount(A)"]][[2]],
    10 * exp(-0.5),
    tolerance = 1e-7,
    ignore_attr = TRUE
  )
})

test_that("function definitions are inlined and local parameters promoted", {
  body <- paste0(
    '<listOfFunctionDefinitions><functionDefinition id="mm">',
    mathml(paste0(
      "<lambda><bvar><ci>v</ci></bvar><bvar><ci>s</ci></bvar><bvar><ci>km</ci></bvar>",
      "<apply><divide/><apply><times/><ci>v</ci><ci>s</ci></apply>",
      "<apply><plus/><ci>km</ci><ci>s</ci></apply></apply></lambda>"
    )),
    "</functionDefinition></listOfFunctionDefinitions>",
    '<listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>',
    '<listOfSpecies><species id="S" compartment="c" initialConcentration="5" ',
    'hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/></listOfSpecies>',
    '<listOfReactions><reaction id="r" reversible="false">',
    '<listOfReactants><speciesReference species="S" stoichiometry="1" constant="true"/>',
    "</listOfReactants><kineticLaw>",
    mathml(
      "<apply><times/><ci>c</ci><apply><ci>mm</ci><ci>Vm</ci><ci>S</ci><ci>Km</ci></apply></apply>"
    ),
    '<listOfLocalParameters><localParameter id="Vm" value="2"/>',
    '<localParameter id="Km" value="1"/></listOfLocalParameters>',
    "</kineticLaw></reaction></listOfReactions>"
  )
  m <- read_model(
    sbml_file(
      body,
      model_attrs = 'substanceUnits="mole" volumeUnits="litre" timeUnits="second"'
    ),
    format = "sbml"
  )
  expect_true(all(c("r_Vm", "r_Km") %in% names(m$parameters)))
  expect_identical(m$parameters$r_Km$unit, "mol/L")
  expect_equal(qspforge:::qsp_unit_factor(m$parameters$r_Vm$unit, "mol/L/s"), 1)
  expect_true(any(import_report(m)$action == "promoted"))
  validate(m)
})

test_that("rules, rate rules on parameters, initial assignments and events", {
  body <- paste0(
    '<listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>',
    '<listOfParameters>',
    '<parameter id="x" value="1" constant="false"/>',
    '<parameter id="k" value="0.1" constant="true"/>',
    '<parameter id="y" value="0" constant="false"/>',
    '<parameter id="x0" value="3" constant="true"/>',
    "</listOfParameters>",
    '<listOfInitialAssignments><initialAssignment symbol="x">',
    mathml("<ci>x0</ci>"),
    "</initialAssignment></listOfInitialAssignments>",
    "<listOfRules>",
    '<rateRule variable="x">',
    mathml(
      "<apply><minus/><apply><times/><ci>k</ci><ci>x</ci></apply></apply>"
    ),
    "</rateRule>",
    '<assignmentRule variable="y">',
    mathml("<apply><times/><cn>2</cn><ci>x</ci></apply>"),
    "</assignmentRule></listOfRules>",
    '<listOfEvents><event id="e1" useValuesFromTriggerTime="true">',
    '<trigger initialValue="false" persistent="true">',
    mathml(
      '<apply><geq/><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">t</csymbol><cn>5</cn></apply>'
    ),
    "</trigger><listOfEventAssignments>",
    '<eventAssignment variable="x">',
    mathml("<cn>10</cn>"),
    "</eventAssignment></listOfEventAssignments></event></listOfEvents>"
  )
  m <- read_model(
    sbml_file(
      body,
      model_attrs = 'substanceUnits="mole" volumeUnits="litre" timeUnits="second"'
    ),
    format = "sbml"
  )
  expect_true("x" %in% names(m$states))
  r <- as.data.frame(simulate(
    m,
    times = c(0, 4, 6),
    outputs = c("x", "y"),
    rtol = 1e-10,
    atol = 1e-12
  ))
  expect_equal(r$x[[2]], 3 * exp(-0.4), tolerance = 1e-6, ignore_attr = TRUE)
  expect_equal(r$x[[3]], 10 * exp(-0.1), tolerance = 1e-6, ignore_attr = TRUE)
  expect_equal(r$y, 2 * r$x, tolerance = 1e-8, ignore_attr = TRUE)
})

test_that("piecewise and logical MathML are translated", {
  body <- sub(
    "<apply><times/><ci>c</ci><ci>k</ci><ci>A</ci></apply>",
    paste0(
      "<piecewise><piece><apply><times/><ci>c</ci><ci>k</ci><ci>A</ci></apply>",
      '<apply><and/><apply><gt/><ci>A</ci><cn type="e-notation">1<sep/>0</cn></apply>',
      "<apply><lt/><ci>A</ci><cn>100</cn></apply></apply></piece>",
      "<otherwise><cn>0</cn></otherwise></piecewise>"
    ),
    decay_body(),
    fixed = TRUE
  )
  m <- read_model(
    sbml_file(body, model_attrs = 'timeUnits="second"'),
    format = "sbml"
  )
  expect_match(m$reactions$r1$rate, "piecewise(", fixed = TRUE)
  r <- as.data.frame(simulate(m, times = c(0, 1), rtol = 1e-10, atol = 1e-12))
  expect_equal(r$A[[2]], 10 * exp(-0.5), tolerance = 1e-7, ignore_attr = TRUE)
})

test_that("unsupported constructs and bad files are clear errors", {
  bad_math <- sub(
    "<apply><times/><ci>c</ci><ci>k</ci><ci>A</ci></apply>",
    "<apply><sin/><ci>A</ci></apply>",
    decay_body(),
    fixed = TRUE
  )
  expect_error(
    read_model(
      sbml_file(bad_math, model_attrs = 'timeUnits="second"'),
      format = "sbml"
    ),
    "Unsupported SBML math"
  )
  txt <- withr::local_tempfile(fileext = ".xml")
  writeLines("not xml", txt)
  expect_error(read_model(txt, format = "sbml"), class = "qspforge_io_error")
  expect_error(
    read_model(
      sbml_file(decay_body()),
      format = "sbml",
      parameter_units = c(nope = "1/s")
    ),
    "unknown parameter"
  )
})

test_that("a BioModels TMDD model matches libRoadRunner", {
  path <- system.file(
    "extdata",
    "sbml",
    "BIOMD0000000765.xml",
    package = "qspforge"
  )
  ref <- utils::read.csv(test_path(
    "fixtures",
    "BIOMD0000000765_roadrunner.csv"
  ))
  m <- read_model(path, format = "sbml")
  r <- as.data.frame(simulate(
    m,
    times = ref$time,
    outputs = c("C", "A_T", "R", "RC"),
    rtol = 1e-10,
    atol = 1e-12
  ))
  r <- r[!duplicated(r$time), ]
  for (v in c("C", "R", "RC")) {
    scale <- pmax(abs(ref[[v]]), 1e-6 * max(abs(ref[[v]])))
    expect_lt(max(abs(r[[v]] - ref[[v]]) / scale), 1e-6)
  }
})

round_trip_diff <- function(m, outs, times = 0:24) {
  f <- withr::local_tempfile(fileext = ".xml")
  write_model(m, f, format = "sbml")
  b <- read_model(f, format = "sbml")
  a1 <- simulate(m, times = times, outputs = outs, rtol = 1e-12, atol = 1e-14)
  b1 <- simulate(b, times = times, outputs = outs, rtol = 1e-12, atol = 1e-14)
  max(vapply(
    outs,
    function(o) {
      x <- as.numeric(a1$values[, o])
      y <- as.numeric(b1$values[, o])
      max(abs(x - y)) / max(abs(x), 1e-300)
    },
    0
  ))
}

test_that("SBML export round-trips within 1e-10 (mixed units, ODE, event)", {
  pk <- qsp_model("PK", time_unit = "h") |>
    add_compartment("central", 3, "L") |>
    add_species("Drug", "central", 10, "mg/L") |>
    add_parameter("CL", 5, "L/h") |>
    add_ode("Drug", "-CL / central * Drug", basis = "concentration")
  expect_lt(round_trip_diff(pk, "amount(Drug)"), 1e-10)
  mixed <- qsp_model("mixed", time_unit = "h") |>
    add_compartment("c", 500, "mL") |>
    add_species("A", "c", 2, "umol/L") |>
    add_species("B", "c", 0, "umol/L") |>
    add_parameter("k", 0.05, "1/min") |>
    add_reaction(
      "conv",
      "A <-> B",
      forward_rate = "k * A",
      reverse_rate = "k / 2 * B"
    ) |>
    add_event("e", "time >= 5", c(A = "A * 2"))
  expect_lt(round_trip_diff(mixed, c("amount(A)", "amount(B)")), 1e-10)
  path <- system.file(
    "extdata",
    "sbml",
    "BIOMD0000000765.xml",
    package = "qspforge"
  )
  m <- read_model(path, format = "sbml")
  expect_lt(
    round_trip_diff(m, c("amount(C)", "amount(R)", "amount(RC)")),
    1e-10
  )
})

test_that("the exported file is SBML Level 3 Version 2 with amounts", {
  m <- tmdd_model(amount_unit = "nmol")
  f <- withr::local_tempfile(fileext = ".xml")
  write_model(m, f, format = "sbml")
  doc <- xml2::xml_ns_strip(xml2::read_xml(f))
  expect_identical(xml2::xml_attr(doc, "level"), "3")
  expect_identical(xml2::xml_attr(doc, "version"), "2")
  sp <- xml2::xml_find_all(doc, "//species")
  expect_true(all(xml2::xml_attr(sp, "hasOnlySubstanceUnits") == "true"))
})

test_that("simultaneous SBML events use trigger-time values (test suite 01330)", {
  ev <- function(id, prio, var, val) {
    paste0(
      '<event id="',
      id,
      '" useValuesFromTriggerTime="true">',
      '<trigger initialValue="true" persistent="true">',
      mathml(
        '<apply><gt/><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">t</csymbol><cn>3.5</cn></apply>'
      ),
      "</trigger><priority>",
      mathml(paste0("<cn>", prio, "</cn>")),
      "</priority>",
      '<listOfEventAssignments><eventAssignment variable="',
      var,
      '">',
      mathml(val),
      "</eventAssignment></listOfEventAssignments></event>"
    )
  }
  body <- paste0(
    '<listOfParameters><parameter id="x" value="3" constant="false"/>',
    '<parameter id="y" value="0" constant="false"/></listOfParameters>',
    "<listOfEvents>",
    ev("E1", 10, "x", "<cn>7</cn>"),
    ev("E2", 5, "y", "<ci>x</ci>"),
    "</listOfEvents>"
  )
  m <- read_model(
    sbml_file(body, model_attrs = 'timeUnits="second"'),
    format = "sbml"
  )
  r <- as.data.frame(simulate(m, times = c(0, 4), outputs = c("x", "y")))
  expect_equal(as.numeric(r$x[2]), 7)
  expect_equal(as.numeric(r$y[2]), 3)
})
