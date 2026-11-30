pk_model <- function() {
  qsp_model("PK model", time_unit = "h") |>
    add_compartment("central", volume = 3, unit = "L") |>
    add_species("Drug", compartment = "central", initial = 0, unit = "mg/L") |>
    add_parameter("CL", value = 5, unit = "L/h") |>
    add_ode(target = "Drug", rhs = "-CL / central * Drug",
            basis = "concentration")
}

issues_of <- function(model) {
  cnd <- tryCatch(validate(model), qspforge_validation_error = function(e) e)
  if (!inherits(cnd, "qspforge_validation_error")) {
    return(NULL)
  }
  cnd$issues
}

expect_issue <- function(model, pattern, class = NULL, component = NULL) {
  iss <- issues_of(model)
  expect_false(is.null(iss), info = pattern)
  hit <- grepl(pattern, iss$message)
  expect_true(any(hit), info = paste(pattern, "|", paste(iss$message, collapse = " / ")))
  if (!is.null(class) && any(hit)) {
    expect_identical(iss$class[hit][1], class)
  }
  if (!is.null(component) && any(hit)) {
    expect_identical(iss$component[hit][1], component)
  }
}

test_that("the UX example model is valid", {
  m <- pk_model()
  expect_identical(validate(m), m)
  expect_invisible(validate(m))
})

test_that("validate requires a qsp_model", {
  expect_error(validate(list()), class = "qspforge_error")
})

test_that("validation errors list all issues with the documented fields", {
  m <- pk_model() |>
    add_species("X", "nowhere", 0, "mg/L") |>
    add_species("Y", "nowhere2", 0, "mg/L")
  cnd <- tryCatch(validate(m), qspforge_validation_error = function(e) e)
  expect_s3_class(cnd, "qspforge_validation_error")
  expect_identical(names(cnd$issues),
                   c("class", "component", "component_id", "message",
                     "suggestion"))
  expect_identical(nrow(cnd$issues), 2L)
  expect_identical(cnd$component, "species")
  expect_identical(cnd$component_id, "X")
  expect_match(conditionMessage(cnd), "invalid \\(2 issues\\)")
})

test_that("missing compartments are reported", {
  expect_issue(pk_model() |> add_species("X", "nowhere", 0, "mg/L"),
               "Missing compartment 'nowhere'", component = "species")
})

test_that("unknown symbols and undefined parameters are reported", {
  m <- pk_model() |> add_observable("O", "Drug * k_undefined", "mg/L")
  expect_issue(m, "unknown symbol 'k_undefined'",
               class = "qspforge_expression_error", component = "observable")
})

test_that("unit mismatches are reported (spec 13: mg + h)", {
  m <- pk_model() |>
    add_parameter("dose_mg", 1, "mg") |>
    add_observable("bad", "dose_mg + time", "mg")
  expect_issue(m, "cannot apply '\\+'", class = "qspforge_unit_error")
  m2 <- qsp_model("PK", "h") |>
    add_compartment("central", 3, "L") |>
    add_species("Drug", "central", 0, "mg/L") |>
    add_parameter("CL", 5, "L/h") |>
    add_ode("Drug", "-CL * Drug", basis = "concentration")
  expect_issue(m2, "must have unit", class = "qspforge_unit_error",
               component = "ode")
})

test_that("reaction structure is validated", {
  base <- pk_model() |>
    add_species("Target", "central", 1, "nmol/L") |>
    add_compartment("peripheral", 10, "L") |>
    add_species("Drug_p", "peripheral", 0, "mg/L") |>
    add_state("S", 0, "1") |>
    add_parameter("k", 1, "1/h")
  expect_issue(base |> add_reaction("r", "Drug -> Nope", rate = "k * Drug"),
               "Unknown species 'Nope'")
  expect_issue(base |> add_reaction("r", "Drug -> S", rate = "k * Drug"),
               "only species can take part")
  expect_issue(base |> add_reaction("r", "Drug -> Drug_p", rate = "k * Drug"),
               "different compartments")
  expect_issue(base |> add_reaction("r", "Drug -> Target", rate = "k * Drug"),
               "different kinds", class = "qspforge_unit_error")
  ok <- base |>
    add_reaction("transfer", "Drug -> Drug_p", rate = "k * amount(Drug)",
                 rate_basis = "amount")
  # Drug now has both an ODE and a reaction
  expect_issue(ok, "Multiple equations for 'Drug'")
})

test_that("reaction rate units depend on the basis", {
  m <- qsp_model("binding", "h") |>
    add_compartment("central", 2, "L") |>
    add_species("A", "central", 1, "nmol/L") |>
    add_species("B", "central", 0, "nmol/L") |>
    add_parameter("k", 0.1, "1/h") |>
    add_reaction("r", "A -> B", rate = "k * A")
  expect_identical(validate(m), m)
  expect_issue(m |> add_reaction("r2", "B -> A", rate = "k * amount(B)"),
               "must have unit", class = "qspforge_unit_error")
  m_amount <- m |> add_reaction("r2", "B -> A", rate = "k * amount(B)",
                                rate_basis = "amount")
  expect_identical(validate(m_amount), m_amount)
})

test_that("ODE targets and bases are validated", {
  base <- pk_model() |> add_state("T", 1, "mm3") |> add_parameter("g", 1, "1/h")
  expect_issue(base |> add_ode("Nope", "0"), "Unknown ODE target")
  expect_issue(base |> add_ode("T", "g * T", basis = "amount"),
               "only used for species")
  expect_issue(
    base |> add_species("D2", "central", 0, "mg/L") |> add_ode("D2", "0"),
    "needs basis"
  )
  expect_identical(validate(base |> add_ode("T", "g * T")),
                   base |> add_ode("T", "g * T"))
})

test_that("multiple equations for the same target are reported", {
  m <- pk_model() |> add_rule("assignment", "Drug", "CL / central")
  expect_issue(m, "Multiple equations for 'Drug'")
})

test_that("rules are validated", {
  base <- pk_model() |>
    add_parameter("a", 1, "1") |>
    add_parameter("b", 1, "1")
  expect_issue(base |> add_rule("assignment", "nope", "1"),
               "Unknown rule target")
  expect_issue(base |> add_rule("assignment", "amount(CL)", "1"),
               "amount\\(\\) needs a species")
  # circular assignment rules
  m <- base |> add_rule("assignment", "a", "b") |>
    add_rule("assignment", "b", "a")
  expect_issue(m, "Circular rule dependency: a -> b -> a")
  expect_issue(base |> add_rule("initial", "a", "a * 2"),
               "Circular rule dependency")
  # an expression made only of numbers takes the target unit
  ok <- base |> add_rule("assignment", "CL", "5")
  expect_identical(validate(ok), ok)
  ok <- base |> add_rule("assignment", "CL", "2 * 3")
  expect_identical(validate(ok), ok)
  expect_issue(base |> add_rule("assignment", "CL", "2 * a"),
               "must have unit", class = "qspforge_unit_error")
})

test_that("events are validated", {
  base <- pk_model() |>
    add_parameter("t_stop", 2, "h") |>
    add_parameter("rate", 1, "mg/h")
  ok <- base |> add_event("e", "time >= t_stop", c(rate = "0"))
  expect_identical(validate(ok), ok)
  expect_issue(base |> add_event("e", "time >= t_stop", c(nope = "0")),
               "Unknown event assignment target")
  expect_issue(base |> add_event("e", "rate", c(rate = "0")),
               "must be a condition", class = "qspforge_expression_error")
  ok <- base |> add_event("e", "time >= 2", c(rate = "0"))
  expect_identical(validate(ok), ok)
  expect_issue(base |> add_event("e", "time >= rate", c(rate = "0")),
               "cannot apply '>='", class = "qspforge_unit_error")
  expect_issue(base |> add_event("e", "time >= t_stop", c(rate = "t_stop")),
               "must have unit", class = "qspforge_unit_error")
  conflict <- base |>
    add_event("e1", "time >= t_stop", c(rate = "0")) |>
    add_event("e2", "Drug > 0", c(rate = "0"))
  expect_issue(conflict, "same priority and both assign 'rate'")
  no_conflict <- base |>
    add_event("e1", "time >= t_stop", c(rate = "0")) |>
    add_event("e2", "Drug > 0", c(rate = "0"), priority = 1)
  expect_identical(validate(no_conflict), no_conflict)
  with_rule <- base |>
    add_parameter("x", 1, "mg/h") |>
    add_rule("assignment", "x", "rate") |>
    add_event("e", "time >= t_stop", c(x = "0"))
  expect_issue(with_rule, "determined by an assignment rule")
})

test_that("observables may use observables but not cyclically", {
  ok <- pk_model() |>
    add_observable("C", "Drug", "mg/L") |>
    add_observable("C2", "2 * C", "mg/L")
  expect_identical(validate(ok), ok)
  bad <- pk_model() |>
    add_observable("A", "B", "mg/L") |>
    add_observable("B", "A", "mg/L")
  expect_issue(bad, "Circular observable dependency")
  expect_issue(pk_model() |> add_observable("C", "Drug", "mg/L") |>
                 add_rule("assignment", "CL", "C * central / central * 0 + CL"),
               "only be used in observable expressions")
})

test_that("observable units are converted or rejected", {
  ok <- pk_model() |> add_observable("C_ug", "Drug", "ug/mL")
  expect_identical(validate(ok), ok)
  ok2 <- pk_model() |> add_observable("C_ngml", "Drug", "ng/mL")
  expect_identical(validate(ok2), ok2)
  expect_issue(pk_model() |> add_observable("C", "Drug", "mg"),
               "must have unit", class = "qspforge_unit_error")
})

test_that("algebraic systems are checked structurally", {
  base <- qsp_model("dae", "h") |>
    add_parameter("x", 1, "1") |>
    add_parameter("y", 1, "1") |>
    add_parameter("c", 2, "1")
  ok <- base |> add_rule("algebraic", "x", "x + y - c") |>
    add_rule("algebraic", "y", "x - y")
  expect_identical(validate(ok), ok)
  bad <- base |> add_rule("algebraic", "x", "y - c")
  expect_issue(bad, "does not depend on 'x'")
  singular <- base |> add_rule("algebraic", "x", "x - c") |>
    add_rule("algebraic", "y", "x - c + 0 * y")
  expect_identical(validate(singular), singular)  # y appears structurally
})

test_that("dynamic volume loops are reported", {
  m <- qsp_model("dyn", "h") |>
    add_compartment("V", 1, "L") |>
    add_species("S", "V", 1, "mg/L") |>
    add_parameter("k", 1, "L/mg") |>
    add_rule("assignment", "V", "k * amount(S)") |>
    add_parameter("r", 0.1, "mg/L/h") |>
    add_ode("S", "-r", basis = "concentration")
  expect_issue(m, "form a loop")
  ok <- qsp_model("dyn", "h") |>
    add_compartment("V", 1, "L") |>
    add_species("S", "V", 1, "mg/L") |>
    add_parameter("g", 0.1, "L/h") |>
    add_ode("V", "g") |>
    add_parameter("r", 0.1, "mg/L/h") |>
    add_ode("S", "-r", basis = "concentration")
  expect_identical(validate(ok), ok)
})

test_that("validation notes record unused declared values", {
  m <- pk_model() |> add_parameter("WT", 70, "kg") |>
    add_parameter("CLkg", 0.1, "L/h/kg") |>
    add_rule("assignment", "CL", "CLkg * WT")
  res <- qspforge:::qsp_validate_model(m)
  expect_identical(nrow(res$issues), 0L)
  expect_match(res$notes, "declared value of 'CL' is not used")
})
