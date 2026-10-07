base_model <- function() {
  qsp_model("PK", time_unit = "h") |>
    add_compartment("central", volume = 3, unit = "L")
}

test_that("qsp_model creates an empty model with the documented fields", {
  m <- qsp_model("PK model", time_unit = "h", description = "test")
  expect_s3_class(m, "qsp_model")
  expect_identical(class(m), c("qsp_model", "list"))
  expect_identical(
    names(m),
    c("schema_version", "name", "description", "time_unit", "compartments",
      "species", "states", "parameters", "reactions", "odes", "rules",
      "events", "observables", "metadata")
  )
  expect_identical(m$schema_version, "1.0")
  expect_identical(m$time_unit, "h")
  for (nm in c("compartments", "species", "rules", "metadata")) {
    expect_identical(m[[nm]], list())
  }
})

test_that("qsp_model validates its arguments", {
  expect_error(qsp_model("", "h"), class = "qspforge_error")
  expect_error(qsp_model(1, "h"), class = "qspforge_error")
  expect_error(qsp_model("m", "mg"), class = "qspforge_unit_error")
  expect_error(qsp_model("m", "hour"), class = "qspforge_unit_error")
  expect_error(qsp_model("m", "h", description = 1), class = "qspforge_error")
})

test_that("add_* functions return a modified copy", {
  m1 <- qsp_model("m", "h")
  m2 <- add_compartment(m1, "central", 1, "L")
  expect_length(m1$compartments, 0)
  expect_length(m2$compartments, 1)
})

test_that("non-model inputs are rejected", {
  expect_error(add_compartment(list(), "c", 1, "L"), class = "qspforge_error")
})

# --- identifiers -------------------------------------------------------------

test_that("invalid IDs are validation errors", {
  for (id in c("Drug central", "Drug-central", "Drug/c", "a:b", "Drug.c",
               "1Drug", "", "é")) {
    expect_error(
      add_parameter(base_model(), id, 1, "1"),
      class = "qspforge_validation_error",
      info = id
    )
  }
  expect_error(add_parameter(base_model(), NA_character_, 1, "1"),
               class = "qspforge_validation_error")
  expect_error(add_parameter(base_model(), c("a", "b"), 1, "1"),
               class = "qspforge_validation_error")
})

test_that("valid IDs are accepted", {
  m <- base_model()
  for (id in c("_x", "Drug_central", "k12", "A")) {
    m <- add_parameter(m, id, 1, "1")
  }
  expect_named(m$parameters, c("_x", "Drug_central", "k12", "A"))
})

test_that("reserved words cannot be IDs", {
  for (id in c("time", "pi", "exp", "amount", "piecewise", "TRUE")) {
    expect_error(add_parameter(base_model(), id, 1, "1"),
                 class = "qspforge_validation_error", info = id)
  }
})

test_that("IDs are unique across all component types", {
  m <- base_model() |> add_parameter("k", 1, "1/h")
  cnd <- tryCatch(add_species(m, "k", "central", 0, "mg/L"),
                  qspforge_validation_error = function(e) e)
  expect_match(conditionMessage(cnd), "Duplicate ID 'k': already used by parameter")
  expect_identical(cnd$component, "species")
  expect_identical(cnd$component_id, "k")
  expect_error(add_compartment(m, "central", 1, "L"),
               class = "qspforge_validation_error")
  expect_error(add_observable(m, "k", "k", "1/h"),
               class = "qspforge_validation_error")
})

test_that("labels may repeat", {
  m <- base_model() |>
    add_parameter("a", 1, "1", label = "same") |>
    add_parameter("b", 2, "1", label = "same")
  expect_identical(m$parameters$b$label, "same")
})

# --- compartments, species, states, parameters --------------------------------

test_that("compartments require a positive volume with a volume unit", {
  m <- base_model()
  expect_identical(m$compartments$central,
                   list(volume = 3, unit = "L", label = NULL))
  expect_error(add_compartment(m, "p", 0, "L"), class = "qspforge_error")
  expect_error(add_compartment(m, "p", -1, "L"), class = "qspforge_error")
  expect_error(add_compartment(m, "p", Inf, "L"), class = "qspforge_error")
  expect_error(add_compartment(m, "p", NA_real_, "L"), class = "qspforge_error")
  expect_error(add_compartment(m, "p", 1, "mg"), class = "qspforge_unit_error")
  expect_error(add_compartment(m, "p", 1, "m"), class = "qspforge_unit_error")
  expect_identical(add_compartment(m, "p", 2, "mm3")$compartments$p$unit, "mm3")
})

test_that("species units must match initial_type", {
  m <- base_model()
  s <- add_species(m, "Drug", "central", 0, "mg/L")$species$Drug
  expect_identical(s$initial_type, "concentration")
  expect_true(s$nonnegative)
  expect_false(s$boundary)
  a <- add_species(m, "Drug", "central", 100, "mg",
                   initial_type = "amount")$species$Drug
  expect_identical(a$unit, "mg")
  expect_error(add_species(m, "Drug", "central", 0, "mg"),
               class = "qspforge_unit_error")
  expect_error(add_species(m, "Drug", "central", 0, "mg/L",
                           initial_type = "amount"),
               class = "qspforge_unit_error")
  expect_error(add_species(m, "Drug", "central", 0, "mg/L",
                           initial_type = "conc"),
               class = "qspforge_error")
  expect_error(add_species(m, "Drug", "central", -1, "mg/L"),
               class = "qspforge_validation_error")
  expect_identical(
    add_species(m, "X", "central", -1, "mg/L", nonnegative = FALSE)$species$X$initial,
    -1
  )
  expect_error(add_species(m, "Drug", "central", 0, "mg/L", boundary = NA),
               class = "qspforge_error")
})

test_that("states and parameters require explicit units", {
  m <- base_model()
  st <- add_state(m, "Tumor", 100, "mm3", nonnegative = TRUE)$states$Tumor
  expect_identical(st, list(initial = 100, unit = "mm3", nonnegative = TRUE,
                            label = NULL))
  expect_error(add_state(m, "Tumor", -1, "mm3", nonnegative = TRUE),
               class = "qspforge_validation_error")
  expect_error(add_parameter(m, "k", 1), class = "qspforge_unit_error")
  expect_error(add_parameter(m, "k", 1, ""), class = "qspforge_error")
  expect_error(add_parameter(m, "k", 1, "per hour"), class = "qspforge_unit_error")
  expect_error(add_parameter(m, "k", "1", "1/h"), class = "qspforge_error")
  expect_identical(add_parameter(m, "k", 1, "1")$parameters$k$unit, "1")
})

# --- reactions ---------------------------------------------------------------

parse_reaction <- function(x) qspforge:::qsp_parse_reaction(x)

test_that("reaction equations parse", {
  r <- parse_reaction("Drug + Target -> Complex")
  expect_identical(r$reactants, c(Drug = 1, Target = 1))
  expect_identical(r$products, c(Complex = 1))
  expect_false(r$reversible)
  r <- parse_reaction("2 Drug + Target -> Complex")
  expect_identical(r$reactants, c(Drug = 2, Target = 1))
  r <- parse_reaction("A <-> 0.5 B")
  expect_true(r$reversible)
  expect_identical(r$products, c(B = 0.5))
  expect_length(parse_reaction("-> Target")$reactants, 0)
  expect_identical(parse_reaction("-> Target")$products, c(Target = 1))
  expect_identical(parse_reaction("Target ->")$reactants, c(Target = 1))
  expect_length(parse_reaction("Target ->")$products, 0)
  expect_identical(parse_reaction("  E+S->ES ")$reactants, c(E = 1, S = 1))
  expect_identical(parse_reaction("A + E -> B + E")$products, c(B = 1, E = 1))
})

test_that("malformed reaction equations are validation errors", {
  bad <- c("A", "A -> B -> C", "A <-> B -> C", "->", "<->", "A + -> B",
           "A -> + B", "2A -> B", "2*A -> B", "0 A -> B", "-1 A -> B",
           "A + A -> B", "A.b -> B", "A => B", "A <- B", "A -> B C")
  for (b in bad) {
    expect_error(parse_reaction(b), class = "qspforge_validation_error",
                 info = b)
  }
})

test_that("add_reaction enforces rate arguments", {
  m <- base_model()
  m1 <- add_reaction(m, "elim", "Drug ->", rate = "k * Drug")
  expect_identical(m1$reactions$elim$rate_basis, "concentration")
  expect_null(m1$reactions$elim$forward_rate)
  expect_error(add_reaction(m, "r", "A <-> B", rate = "k * A"),
               class = "qspforge_validation_error")
  expect_error(add_reaction(m, "r", "A <-> B", forward_rate = "k * A"),
               class = "qspforge_validation_error")
  expect_error(add_reaction(m, "r", "A -> B"),
               class = "qspforge_validation_error")
  expect_error(add_reaction(m, "r", "A -> B", rate = "k*A",
                            forward_rate = "k*A"),
               class = "qspforge_validation_error")
  expect_error(add_reaction(m, "r", "A -> B", rate = "k * "),
               class = "qspforge_expression_error")
  expect_error(add_reaction(m, "r", "A -> B", rate = "k*A",
                            rate_basis = "conc"),
               class = "qspforge_error")
  m2 <- add_reaction(m, "r", "A <-> B", forward_rate = "kf * A",
                     reverse_rate = "kr * B", rate_basis = "amount")
  expect_identical(m2$reactions$r$rate_basis, "amount")
  expect_null(m2$reactions$r$rate)
})

test_that("expression syntax errors carry component context", {
  cnd <- tryCatch(
    add_reaction(base_model(), "bind", "A -> B", rate = "k * (A"),
    qspforge_expression_error = function(e) e
  )
  expect_identical(cnd$component, "reaction")
  expect_identical(cnd$component_id, "bind")
  expect_match(conditionMessage(cnd), "missing '\\)'")
})

# --- ODEs, rules, events, observables -----------------------------------------

test_that("add_ode stores rhs and basis and rejects duplicates", {
  m <- base_model() |> add_ode("Tumor", "k * Tumor")
  expect_identical(m$odes$Tumor, list(rhs = "k * Tumor", basis = NULL))
  expect_error(add_ode(m, "Tumor", "0"), class = "qspforge_validation_error")
  expect_error(add_ode(m, "amount(Drug)", "0"),
               class = "qspforge_validation_error")
  expect_error(add_ode(m, "X", "0", basis = "conc"), class = "qspforge_error")
  expect_error(add_ode(m, "X", "1 +"), class = "qspforge_expression_error")
  expect_identical(add_ode(m, "Drug", "0", basis = "amount")$odes$Drug$basis,
                   "amount")
})

test_that("add_rule requires a target for every type", {
  m <- base_model()
  r <- add_rule(m, "assignment", "CL", "CLkg * WT")$rules$CL
  expect_identical(r, list(type = "assignment", target = "CL",
                           expression = "CLkg * WT"))
  r <- add_rule(m, "initial", "amount(Drug)", "Dose")$rules$Drug
  expect_identical(r$target, "amount(Drug)")
  expect_error(add_rule(m, "assignment", expression = "1"),
               class = "qspforge_validation_error")
  expect_error(add_rule(m, "algebraic", NULL, "x - 1"),
               class = "qspforge_validation_error")
  expect_error(add_rule(m, "rate", "x", "1"), class = "qspforge_error")
  expect_error(add_rule(m, "algebraic", "amount(Drug)", "x"),
               class = "qspforge_validation_error")
  m2 <- add_rule(m, "assignment", "CL", "1")
  expect_error(add_rule(m2, "initial", "CL", "2"),
               class = "qspforge_validation_error")
  expect_error(add_rule(m, "assignment", "C L", "1"),
               class = "qspforge_validation_error")
})

test_that("add_event validates trigger, assignments, delay and priority", {
  m <- base_model()
  e <- add_event(m, "stop", "time >= t_stop", c(rate = "0"))$events$stop
  expect_identical(e$assignments, list(rate = "0"))
  expect_identical(e$delay, 0)
  expect_identical(e$priority, 0)
  expect_false(e$trigger_initial_value)
  expect_true(e$persistent)
  expect_true(e$use_values_from_trigger_time)
  expect_error(add_event(m, "e", "Drug == x", c(a = "0")),
               class = "qspforge_validation_error")
  expect_error(add_event(m, "e", "Drug != x", c(a = "0")),
               class = "qspforge_validation_error")
  expect_error(add_event(m, "e", "time > t", c("0")),
               class = "qspforge_validation_error")
  expect_error(add_event(m, "e", "time > t", character()),
               class = "qspforge_validation_error")
  expect_error(add_event(m, "e", "time > t", list(a = "0")),
               class = "qspforge_validation_error")
  expect_error(add_event(m, "e", "time > t", c(a = "0", "amount(a)" = "1")),
               class = "qspforge_validation_error")
  expect_error(add_event(m, "e", "time > t", c(a = "0"), delay = -1),
               class = "qspforge_error")
  expect_error(add_event(m, "e", "time >", c(a = "0")),
               class = "qspforge_expression_error")
  expect_error(add_event(m, "e", "time > t", c(a = "1 +")),
               class = "qspforge_expression_error")
  ok <- add_event(m, "e", "time > t", c("amount(Drug)" = "Dose"), delay = 2,
                  priority = 1)$events$e
  expect_identical(names(ok$assignments), "amount(Drug)")
})

test_that("add_observable stores expression and unit", {
  m <- base_model() |> add_observable("RO", "C / (T + C)", "1")
  expect_identical(m$observables$RO,
                   list(expression = "C / (T + C)", unit = "1", label = NULL))
  expect_error(add_observable(m, "X", "C +", "1"),
               class = "qspforge_expression_error")
  expect_error(add_observable(m, "X", "C", "kilo"),
               class = "qspforge_unit_error")
})

# --- methods -----------------------------------------------------------------

full_model <- function() {
  qsp_model("PK model", time_unit = "h") |>
    add_compartment("central", volume = 3, unit = "L") |>
    add_species("Drug", compartment = "central", initial = 0, unit = "mg/L") |>
    add_parameter("CL", value = 5, unit = "L/h") |>
    add_ode(target = "Drug", rhs = "-CL / central * Drug",
            basis = "concentration") |>
    add_observable("Cobs", "Drug", "mg/L")
}

test_that("print, summary and as.data.frame describe the model", {
  m <- full_model()
  out <- capture.output(print(m))
  expect_match(out[1], "<qsp_model> PK model")
  expect_true(any(grepl("compartments\\s+1: central", out)))
  s <- summary(m)
  expect_s3_class(s, "summary.qsp_model")
  expect_identical(s$counts[["species"]], 1L)
  expect_output(print(s), "Model: PK model")
  df <- as.data.frame(m)
  expect_identical(df$component,
                   c("compartment", "species", "parameter", "ode",
                     "observable"))
  expect_identical(df$value[1:3], c(3, 0, 5))
  expect_identical(nrow(as.data.frame(qsp_model("e", "h"))), 0L)
  expect_error(print(m, extra = 1), class = "qspforge_error")
  expect_output(print(qsp_model("e", "h")), "no components")
})

test_that("the reaction network layout is deterministic", {
  m <- full_model() |>
    add_species("Target", "central", 1, "nmol/L") |>
    add_species("Complex", "central", 0, "nmol/L") |>
    add_reaction("bind", "Drug + Target <-> Complex",
                 forward_rate = "kon * Drug * Target",
                 reverse_rate = "koff * Complex") |>
    add_reaction("syn", "-> Target", rate = "ksyn")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  l1 <- plot(m)
  l2 <- plot(m)
  expect_identical(l1, l2)
  expect_identical(l1$nodes$id, c("Complex", "Drug", "Target", ".none"))
  expect_equal(l1$nodes$x[1:3], cos(pi / 2 - 2 * pi * (0:2) / 3))
  expect_identical(l1$edges$reaction, c("bind", "bind", "syn"))
  expect_identical(l1$edges$reversible, c(TRUE, TRUE, FALSE))
  expect_identical(l1$edges$from, c("Drug", "Target", ".none"))
  expect_error(plot(m, col = "red"), class = "qspforge_error")
  expect_identical(nrow(plot(qsp_model("e", "h"))$nodes), 0L)
})
