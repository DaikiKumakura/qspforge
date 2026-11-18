sbml_file <- function(xml, env = parent.frame()) {
  path <- withr::local_tempfile(fileext = ".xml", .local_envir = env)
  con <- file(path, "wb")
  writeBin(charToRaw(enc2utf8(xml)), con)
  close(con)
  path
}

units_xml <- paste0(
  '<listOfUnitDefinitions>',
  '<unitDefinition id="per_second"><listOfUnits>',
  '<unit kind="second" exponent="-1" scale="0" multiplier="1"/>',
  '</listOfUnits></unitDefinition>',
  '<unitDefinition id="mmol_per_litre"><listOfUnits>',
  '<unit kind="mole" exponent="1" scale="-3" multiplier="1"/>',
  '<unit kind="litre" exponent="-1" scale="0" multiplier="1"/>',
  '</listOfUnits></unitDefinition>',
  '<unitDefinition id="mole_per_second"><listOfUnits>',
  '<unit kind="mole" exponent="1" scale="0" multiplier="1"/>',
  '<unit kind="second" exponent="-1" scale="0" multiplier="1"/>',
  '</listOfUnits></unitDefinition>',
  '</listOfUnitDefinitions>'
)

l3 <- function(body, model_attrs = paste0(
  'substanceUnits="mole" timeUnits="second" volumeUnits="litre" ',
  'extentUnits="mole"')) {
  paste0(
    '<?xml version="1.0" encoding="UTF-8"?>',
    '<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" ',
    'version="2"><model id="m" name="test model" ', model_attrs, '>',
    body, '</model></sbml>'
  )
}

decay_body <- function(extra = "", kinetic = "<ci>k</ci>") {
  paste0(
    units_xml,
    '<listOfCompartments>',
    '<compartment id="c" spatialDimensions="3" size="2" units="litre" ',
    'constant="true"/></listOfCompartments>',
    '<listOfSpecies><species id="S" compartment="c" initialConcentration="10" ',
    'substanceUnits="mole" hasOnlySubstanceUnits="false" ',
    'boundaryCondition="false" constant="false"/></listOfSpecies>',
    '<listOfParameters><parameter id="k" value="0.3" units="per_second" ',
    'constant="true"/>', extra, '</listOfParameters>',
    '<listOfReactions><reaction id="r" reversible="false">',
    '<listOfReactants><speciesReference species="S" stoichiometry="1" ',
    'constant="true"/></listOfReactants>',
    '<kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">',
    '<apply><times/>', kinetic, '<ci>S</ci><ci>c</ci></apply>',
    '</math></kineticLaw></reaction></listOfReactions>'
  )
}

test_that("an SBML Level 3 Version 2 model is imported and simulates", {
  m <- read_model(sbml_file(l3(decay_body())), format = "sbml")
  expect_s3_class(m, "qsp_model")
  expect_identical(m$name, "test model")
  expect_identical(m$time_unit, "s")
  expect_identical(m$compartments$c$unit, "L")
  expect_identical(m$species$S$initial_type, "concentration")
  expect_identical(m$species$S$initial, 10)
  expect_identical(m$parameters$k$unit, "1/s")
  expect_identical(m$reactions$r$reaction, "S ->")
  expect_identical(m$reactions$r$rate_basis, "amount")
  expect_s3_class(attr(m, "import_report"), "data.frame")
  r <- simulate(m, times = c(0, 5, 10))
  expect_equal(unname(r$values[, "S"]), 10 * exp(-0.3 * c(0, 5, 10)),
               tolerance = 1e-6)
})

test_that("elements without units are unit errors (Q-03)", {
  no_units <- sub(' units="litre"', "", decay_body(), fixed = TRUE)
  expect_error(
    read_model(sbml_file(l3(no_units, 'timeUnits="second"')), format = "sbml"),
    class = "qspforge_unit_error"
  )
  bad_param <- sub(' units="per_second"', "", decay_body(), fixed = TRUE)
  cnd <- tryCatch(
    read_model(sbml_file(l3(bad_param)), format = "sbml"),
    qspforge_unit_error = function(e) e
  )
  expect_s3_class(cnd, "qspforge_unit_error")
  expect_identical(cnd$component_id, "k")
  expect_error(
    read_model(sbml_file(l3(decay_body(), "")), format = "sbml"),
    class = "qspforge_unit_error"
  )
})

test_that("the test harness may supply default units", {
  xml <- l3(sub(' units="litre"', "", sub(' units="per_second"', "",
                                           decay_body(), fixed = TRUE),
                fixed = TRUE), "")
  m <- qspforge:::qsp_read_sbml(
    sbml_file(xml),
    defaults = list(substance = "mol", volume = "L", time = "s", other = "1/s")
  )
  expect_identical(m$compartments$c$unit, "L")
  expect_identical(m$parameters$k$unit, "1/s")
  expect_identical(m$time_unit, "s")
})

test_that("hasOnlySubstanceUnits species use amount in expressions", {
  body <- decay_body(kinetic = "<ci>k</ci>")
  body <- sub('hasOnlySubstanceUnits="false"', 'hasOnlySubstanceUnits="true"',
              body, fixed = TRUE)
  body <- sub('initialConcentration="10"', 'initialAmount="20"', body,
              fixed = TRUE)
  # kinetic law: k * S * c with S an amount -> use k * S only
  body <- sub('<ci>S</ci><ci>c</ci>', '<ci>S</ci><cn>1</cn>', body, fixed = TRUE)
  m <- read_model(sbml_file(l3(body)), format = "sbml")
  expect_identical(m$species$S$initial_type, "amount")
  expect_match(m$reactions$r$rate, "amount\\(S\\)")
  r <- simulate(m, times = c(0, 5), outputs = "amount(S)")
  expect_equal(unname(r$values[2, 1]), 20 * exp(-0.3 * 5), tolerance = 1e-6)
})

test_that("function definitions are inlined and local parameters promoted", {
  fd <- paste0(
    '<listOfFunctionDefinitions><functionDefinition id="mass_action">',
    '<math xmlns="http://www.w3.org/1998/Math/MathML"><lambda>',
    '<bvar><ci>a</ci></bvar><bvar><ci>b</ci></bvar>',
    '<apply><times/><ci>a</ci><ci>b</ci></apply></lambda></math>',
    '</functionDefinition></listOfFunctionDefinitions>'
  )
  body <- decay_body()
  body <- sub('<apply><times/><ci>k</ci><ci>S</ci><ci>c</ci></apply>',
              paste0('<apply><times/><apply><ci>mass_action</ci><ci>kl</ci>',
                     '<ci>S</ci></apply><ci>c</ci></apply>'),
              body, fixed = TRUE)
  body <- sub('<kineticLaw>',
              paste0('<kineticLaw><listOfLocalParameters>',
                     '<localParameter id="kl" value="0.3" units="per_second"/>',
                     '</listOfLocalParameters>'),
              body, fixed = TRUE)
  xml <- l3(paste0(fd, body))
  m <- read_model(sbml_file(xml), format = "sbml")
  expect_true("r_kl" %in% names(m$parameters))
  expect_match(m$reactions$r$rate, "r_kl")
  r <- simulate(m, times = c(0, 5))
  expect_equal(unname(r$values[2, "S"]), 10 * exp(-1.5), tolerance = 1e-6)
})

test_that("an SBML Level 2 file is converted and gets default units", {
  xml <- paste0(
    '<?xml version="1.0" encoding="UTF-8"?>',
    '<sbml xmlns="http://www.sbml.org/sbml/level2/version4" level="2" ',
    'version="4"><model id="m2">',
    '<listOfCompartments><compartment id="c" size="1"/></listOfCompartments>',
    '<listOfSpecies><species id="A" compartment="c" initialConcentration="4"/>',
    '<species id="B" compartment="c" initialConcentration="0"/></listOfSpecies>',
    '<listOfParameters><parameter id="k" value="0.5"/></listOfParameters>',
    '<listOfReactions><reaction id="r1"><listOfReactants>',
    '<speciesReference species="A"/></listOfReactants><listOfProducts>',
    '<speciesReference species="B"/></listOfProducts><kineticLaw>',
    '<math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/>',
    '<ci>k</ci><ci>A</ci></apply></math></kineticLaw></reaction>',
    '</listOfReactions></model></sbml>'
  )
  m <- tryCatch(read_model(sbml_file(xml), format = "sbml"),
                qspforge_error = function(e) e)
  # Level 2 parameters have no default units; the conversion gives defaults
  # to compartments, species and time only, so the parameter is a unit error.
  expect_s3_class(m, "qspforge_unit_error")
  expect_identical(m$component_id, "k")
  xml_units <- sub('<parameter id="k" value="0.5"/>',
                   paste0('<parameter id="k" value="0.5" units="per_s"/>'),
                   sub('<model id="m2">',
                       paste0('<model id="m2"><listOfUnitDefinitions>',
                              '<unitDefinition id="per_s"><listOfUnits>',
                              '<unit kind="second" exponent="-1"/>',
                              '</listOfUnits></unitDefinition>',
                              '</listOfUnitDefinitions>'), xml, fixed = TRUE),
                   fixed = TRUE)
  xml_units <- sub('<ci>k</ci><ci>A</ci>', '<ci>k</ci><ci>A</ci><ci>c</ci>',
                   xml_units, fixed = TRUE)
  m2 <- read_model(sbml_file(xml_units), format = "sbml")
  expect_identical(m2$time_unit, "s")
  expect_identical(m2$compartments$c$unit, "L")
  r <- simulate(m2, times = c(0, 2))
  expect_equal(unname(r$values[2, "A"]), 4 * exp(-1), tolerance = 1e-6)
})

rule_body <- function() {
  paste0(
    units_xml,
    '<listOfCompartments><compartment id="c" spatialDimensions="3" size="1" ',
    'units="litre" constant="true"/></listOfCompartments>',
    '<listOfParameters>',
    '<parameter id="x" value="1" units="mmol_per_litre" constant="false"/>',
    '<parameter id="y" value="0" units="mmol_per_litre" constant="false"/>',
    '<parameter id="z" value="0" units="mmol_per_litre" constant="false"/>',
    '<parameter id="g" value="0.2" units="per_second" constant="true"/>',
    '<parameter id="w" value="3" units="mmol_per_litre" constant="false"/>',
    '</listOfParameters>',
    '<listOfInitialAssignments><initialAssignment symbol="w"><math ',
    'xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><cn>2</cn>',
    '<ci>x</ci></apply></math></initialAssignment></listOfInitialAssignments>',
    '<listOfRules>',
    '<rateRule variable="x"><math xmlns="http://www.w3.org/1998/Math/MathML">',
    '<apply><times/><apply><minus/><ci>g</ci></apply><ci>x</ci></apply>',
    '</math></rateRule>',
    '<assignmentRule variable="y"><math ',
    'xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><cn>3</cn>',
    '<ci>x</ci></apply></math></assignmentRule>',
    '<algebraicRule><math xmlns="http://www.w3.org/1998/Math/MathML">',
    '<apply><minus/><ci>z</ci><apply><plus/><ci>x</ci><ci>y</ci></apply>',
    '</apply></math></algebraicRule>',
    '</listOfRules>'
  )
}

test_that("rules and initial assignments are mapped", {
  m <- read_model(sbml_file(l3(rule_body())), format = "sbml")
  expect_identical(m$odes$x$rhs, "((-g) * x)")
  expect_identical(m$rules$y$type, "assignment")
  expect_identical(m$rules$z$type, "algebraic")
  expect_identical(m$rules$w$type, "initial")
  expect_identical(m$parameters$x$unit, "mmol/L")
  r <- simulate(m, times = c(0, 2, 4), outputs = c("x", "y", "z", "w"))
  x <- exp(-0.2 * c(0, 2, 4))
  expect_equal(unname(r$values[, "x"]), x, tolerance = 1e-6)
  expect_equal(unname(r$values[, "y"]), 3 * x, tolerance = 1e-6)
  expect_equal(unname(r$values[, "z"]), 4 * x, tolerance = 1e-6)
  expect_equal(unname(r$values[1, "w"]), 2, tolerance = 1e-12)
})

test_that("events are mapped with trigger flags, delay and priority", {
  ev <- paste0(
    '<listOfEvents><event id="bump" useValuesFromTriggerTime="true">',
    '<trigger initialValue="false" persistent="true"><math ',
    'xmlns="http://www.w3.org/1998/Math/MathML"><apply><geq/><csymbol ',
    'encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">',
    ' time </csymbol><ci>t_on</ci></apply></math></trigger>',
    '<priority><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>3</cn>',
    '</math></priority>',
    '<delay><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>0.5</cn>',
    '</math></delay><listOfEventAssignments><eventAssignment variable="x">',
    '<math xmlns="http://www.w3.org/1998/Math/MathML"><ci>x5</ci></math>',
    '</eventAssignment></listOfEventAssignments></event></listOfEvents>'
  )
  body <- sub("</listOfRules>", paste0("</listOfRules>", ev),
              rule_body(), fixed = TRUE)
  body <- sub('</listOfParameters>',
              paste0('<parameter id="t_on" value="2" units="second" ',
                     'constant="true"/></listOfParameters>'),
              body, fixed = TRUE)
  body <- sub('<parameter id="w" value="3"',
              paste0('<parameter id="x5" value="5" units="mmol_per_litre" ',
                     'constant="true"/><parameter id="w" value="3"'),
              body, fixed = TRUE)
  body <- gsub('<algebraicRule>.*?</algebraicRule>', "", body)
  body <- sub('<parameter id="z" value="0" units="mmol_per_litre" constant="false"/>',
              "", body, fixed = TRUE)
  m <- read_model(sbml_file(l3(body)), format = "sbml")
  e <- m$events$bump
  expect_identical(e$trigger, "(time >= t_on)")
  expect_identical(e$delay, 0.5)
  expect_identical(e$priority, 3)
  expect_identical(e$persistent, TRUE)
  expect_identical(e$trigger_initial_value, FALSE)
  expect_identical(e$assignments, list(x = "x5"))
  r <- simulate(m, times = c(0, 2.4, 2.5, 3), outputs = "x")
  expect_equal(unname(r$values[1:2, "x"]), exp(-0.2 * c(0, 2.4)),
               tolerance = 1e-6)
  expect_identical(unname(r$values[3, "x"]), 5)
})

test_that("unsupported SBML constructs are clear errors", {
  fast_xml <- sub('version="2"', 'version="1"',
                  sub("level3/version2", "level3/version1",
                      l3(sub('reversible="false"',
                             'reversible="false" fast="true"',
                             decay_body(), fixed = TRUE)),
                      fixed = TRUE),
                  fixed = TRUE)
  cnd <- tryCatch(read_model(sbml_file(fast_xml), format = "sbml"),
                  qspforge_io_error = function(e) e)
  expect_s3_class(cnd, "qspforge_io_error")
  expect_match(conditionMessage(cnd), "fast")
  dim2 <- sub('spatialDimensions="3"', 'spatialDimensions="2"', decay_body(),
              fixed = TRUE)
  expect_error(read_model(sbml_file(l3(dim2)), format = "sbml"),
               class = "qspforge_io_error")
  trig <- sub('<apply><times/><ci>k</ci><ci>S</ci><ci>c</ci></apply>',
              '<apply><times/><apply><sin/><ci>S</ci></apply><ci>c</ci></apply>',
              decay_body(), fixed = TRUE)
  trig <- sub('<ci>k</ci><ci>S</ci><ci>c</ci>', '<ci>S</ci><ci>c</ci>', trig,
              fixed = TRUE)
  expect_error(read_model(sbml_file(l3(trig)), format = "sbml"),
               class = "qspforge_error")
  reserved <- gsub('"k"', '"exp"', gsub('<ci>k</ci>', '<ci>exp</ci>',
                                        decay_body(), fixed = TRUE),
                   fixed = TRUE)
  expect_error(read_model(sbml_file(l3(reserved)), format = "sbml"),
               class = "qspforge_io_error")
  cf <- sub('constant="false"/></listOfSpecies>',
            'constant="false" conversionFactor="k"/></listOfSpecies>',
            decay_body(), fixed = TRUE)
  expect_error(read_model(sbml_file(l3(cf)), format = "sbml"),
               class = "qspforge_io_error")
})

test_that("malformed files and wrong paths are io errors", {
  expect_error(read_model(sbml_file("<sbml"), format = "sbml"),
               class = "qspforge_io_error")
  expect_error(read_model(sbml_file("not xml at all"), format = "sbml"),
               class = "qspforge_io_error")
  expect_error(read_model(file.path(tempdir(), "missing.xml"), format = "sbml"),
               class = "qspforge_io_error")
  expect_error(read_model("model.txt", format = "sbml"),
               class = "qspforge_io_error")
})

test_that("reversible reactions and constraints are reported", {
  body <- sub('reversible="false"', 'reversible="true"', decay_body(),
              fixed = TRUE)
  body <- paste0(body, '<listOfConstraints><constraint><math ',
                 'xmlns="http://www.w3.org/1998/Math/MathML"><apply><gt/>',
                 '<ci>S</ci><cn>0</cn></apply></math></constraint>',
                 '</listOfConstraints>')
  # constraints come after reactions in the schema order
  m <- read_model(sbml_file(l3(body)), format = "sbml")
  rep <- attr(m, "import_report")
  expect_true(any(rep$action == "note" & rep$id == "r"))
  expect_true(any(rep$element == "constraint" & rep$action == "skipped"))
})

# --- export ----------------------------------------------------------------------

example_model <- function(name) {
  read_model(system.file("examples", paste0(name, ".qsp.json"),
                         package = "qspforge"))
}

example_doses <- list(
  R01_iv_bolus = dose("Drug", 100, "mg", interval = 12, n = 3),
  R02_infusion = dose("Drug", 100, "mg", duration = 2),
  R03_two_compartment = dose("Drug_c", 100, "mg"),
  R04_first_order_absorption = dose("Depot", 100, "mg"),
  R05_michaelis_menten = dose("Drug", 100, "mg"),
  R07_tmdd = dose("L", 100, "nmol"),
  R15_ux_example = dose("Drug", 100, "mg", interval = 24, n = 3)
)

test_that("every reference model survives an SBML round trip", {
  files <- list.files(system.file("examples", package = "qspforge"),
                      pattern = "\\.qsp\\.json$")
  expect_length(files, 16)
  for (f in files) {
    nm <- sub("\\.qsp\\.json$", "", f)
    m <- example_model(nm)
    xml <- withr::local_tempfile(fileext = ".xml")
    write_model(m, xml, format = "sbml")
    m2 <- read_model(xml, format = "sbml")
    outs <- sort(c(names(m$species), names(m$states)), method = "radix")
    if (length(outs) == 0L) outs <- names(m$observables)
    times <- seq(0, 6, by = 0.5)
    d <- example_doses[[nm]]
    r1 <- simulate(m, times = times, dose = d, outputs = outs)
    r2 <- simulate(m2, times = times, dose = d, outputs = outs)
    scale <- pmax(abs(r1$values), 1e-3 * max(abs(r1$values), 1e-300))
    expect_lte(max(abs(r1$values - r2$values) / scale), 1e-10, label = nm)
  }
})

test_that("exported files are SBML Level 3 Version 2 with units", {
  m <- example_model("R03_two_compartment")
  xml <- withr::local_tempfile(fileext = ".xml")
  write_model(m, xml, format = "sbml")
  text <- paste(readLines(xml, warn = FALSE), collapse = "\n")
  expect_match(text, 'level="3"', fixed = TRUE)
  expect_match(text, 'version="2"', fixed = TRUE)
  expect_match(text, "<unitDefinition", fixed = TRUE)
  expect_match(text, 'timeUnits="', fixed = TRUE)
  expect_match(text, "Created by qspforge", fixed = TRUE)
})

test_that("amount-basis ODE species are exported with hasOnlySubstanceUnits", {
  m <- qsp_model("amt", "h") |>
    add_compartment("c", 2, "L") |>
    add_species("A", "c", 10, "mg", initial_type = "amount") |>
    add_species("B", "c", 5, "mg/L") |>
    add_parameter("k", 0.2, "1/h") |>
    add_ode("A", "-k * amount(A)", basis = "amount") |>
    add_ode("B", "-k * B", basis = "concentration") |>
    add_observable("Atot", "amount(A) + amount(B)", "mg")
  xml <- withr::local_tempfile(fileext = ".xml")
  write_model(m, xml, format = "sbml")
  text <- paste(readLines(xml, warn = FALSE), collapse = "\n")
  expect_match(text, 'id="A"[^>]*hasOnlySubstanceUnits="true"')
  expect_match(text, 'id="B"[^>]*hasOnlySubstanceUnits="false"')
  m2 <- read_model(xml, format = "sbml")
  r1 <- simulate(m, times = 0:5, outputs = c("amount(A)", "B", "Atot"))
  r2 <- simulate(m2, times = 0:5, outputs = c("amount(A)", "B", "Atot"))
  expect_equal(r1$values, r2$values, tolerance = 1e-10)
})

test_that("SBML export checks its inputs", {
  m <- example_model("R01_iv_bolus")
  xml <- withr::local_tempfile(fileext = ".xml")
  expect_error(write_model(m, withr::local_tempfile(fileext = ".json"),
                           format = "sbml"), class = "qspforge_io_error")
  write_model(m, xml, format = "sbml")
  expect_error(write_model(m, xml, format = "sbml"), class = "qspforge_io_error")
  expect_identical(write_model(m, xml, format = "sbml", overwrite = TRUE), xml)
  mixed <- qsp_model("mixed", "h") |>
    add_compartment("c", 1, "L") |>
    add_species("A", "c", 1, "mg/L") |>
    add_species("B", "c", 1, "nmol/L") |>
    add_parameter("k", 1, "1/h") |>
    add_reaction("r", "A -> B", rate = "k * A", rate_basis = "concentration")
  expect_error(write_model(mixed, withr::local_tempfile(fileext = ".xml"),
                           format = "sbml"), class = "qspforge_error")
  bad <- m |> add_observable("O", "nope", "1")
  expect_error(write_model(bad, withr::local_tempfile(fileext = ".xml"),
                           format = "sbml"),
               class = "qspforge_validation_error")
})

test_that("libSBML is vendored and uses expat", {
  expect_match(qspforge:::qsp_libsbml_version(), "^5\\.21\\.2/expat$")
})

# --- unit mapping ----------------------------------------------------------------

test_that("SBML unit definitions map to recognised unit strings", {
  cases <- list(
    list(kinds = list(c("mole", 1, -3, 1), c("litre", -1, 0, 1)), want = "mmol/L"),
    list(kinds = list(c("gram", 1, -3, 1), c("kilogram", -1, 0, 1)), want = "mg/kg"),
    list(kinds = list(c("second", 1, 0, 3600)), want = "h"),
    list(kinds = list(c("second", -1, 0, 60)), want = "1/min"),
    list(kinds = list(c("metre", 3, -3, 1)), want = "mm^3"),
    list(kinds = list(c("litre", 1, 0, 1), c("second", -1, 0, 86400),
                      c("mole", 1, -9, 1)), want = "L*nmol/day")
  )
  for (case in cases) {
    units <- vapply(case$kinds, function(k) {
      sprintf('<unit kind="%s" exponent="%s" scale="%s" multiplier="%s"/>',
              k[[1]], k[[2]], k[[3]], k[[4]])
    }, "")
    body <- paste0(
      '<listOfUnitDefinitions><unitDefinition id="u"><listOfUnits>',
      paste(units, collapse = ""), '</listOfUnits></unitDefinition>',
      '</listOfUnitDefinitions><listOfParameters><parameter id="p" value="1" ',
      'units="u" constant="true"/></listOfParameters>'
    )
    m <- read_model(sbml_file(l3(body, 'timeUnits="second"')), format = "sbml")
    expect_identical(m$parameters$p$unit, case$want, info = case$want)
  }
  bad <- paste0(
    '<listOfUnitDefinitions><unitDefinition id="u"><listOfUnits>',
    '<unit kind="second" exponent="1" scale="0" multiplier="7"/>',
    '</listOfUnits></unitDefinition></listOfUnitDefinitions>',
    '<listOfParameters><parameter id="p" value="1" units="u" ',
    'constant="true"/></listOfParameters>'
  )
  expect_error(read_model(sbml_file(l3(bad, 'timeUnits="second"')),
                          format = "sbml"), class = "qspforge_unit_error")
})
