parse <- function(x) qspforge:::qsp_expr_parse(x)

symbols <- qspforge:::qsp_symbol_table(
  names = c(
    "central",
    "Drug",
    "Target",
    "CL",
    "k",
    "Cthr",
    "Tumor",
    "RO",
    "kon",
    "ratio"
  ),
  kinds = c(
    "compartment",
    "species",
    "species",
    "parameter",
    "parameter",
    "parameter",
    "state",
    "observable",
    "parameter",
    "parameter"
  ),
  units = c(
    "L",
    "mg/L",
    "nmol/L",
    "L/h",
    "1/h",
    "ug/L",
    "mm3",
    "1",
    "L/nmol/h",
    "mg/kg"
  ),
  amount_units = c(NA, "mg", "nmol", NA, NA, NA, NA, NA, NA, NA)
)

check <- function(text, expected = NULL, obs = FALSE) {
  qspforge:::qsp_expr_check(text, symbols, "h", obs, expected)
}

# --- parsing -----------------------------------------------------------------

test_that("operator precedence and associativity follow the grammar", {
  expect_identical(parse("-x^2"), "(-(x ^ 2))")
  expect_identical(parse("2^-1"), "(2 ^ (-1))")
  expect_identical(parse("a^b^c"), "(a ^ (b ^ c))")
  expect_identical(parse("a - b - c"), "((a - b) - c)")
  expect_identical(parse("a / b / c"), "((a / b) / c)")
  expect_identical(parse("a + b * c"), "(a + (b * c))")
  expect_identical(parse("-a * b"), "((-a) * b)")
  expect_identical(
    parse("a < b && c >= d || !e"),
    "(((a < b) && (c >= d)) || (!e))"
  )
  expect_identical(parse("a || b && c"), "(a || (b && c))")
  expect_identical(parse("(a + b) * c"), "((a + b) * c)")
  expect_identical(parse("  kon *Drug*\tTarget "), "((kon * Drug) * Target)")
})

test_that("numbers follow the literal grammar", {
  expect_identical(parse("1e-3"), "0.001")
  expect_identical(parse("1."), "1")
  expect_identical(parse("2.5E+2"), "250")
  expect_identical(parse("007"), "7")
})

test_that("functions and amount() parse", {
  expect_identical(parse("min(a, b, c)"), "min(a, b, c)")
  expect_identical(parse("piecewise(1, t > 0, 2)"), "piecewise(1, (t > 0), 2)")
  expect_identical(parse("amount(Drug) / central"), "(amount(Drug) / central)")
  expect_identical(parse("pow(a, 2)"), "pow(a, 2)")
})

test_that("syntax errors are expression errors with a position", {
  bad <- c(
    "",
    "   ",
    "a +",
    "a < b < c",
    "a = b",
    "a & b",
    "a | b",
    "f(x)",
    "exp",
    "exp(1, 2)",
    "min(1)",
    "piecewise(1, a > 0)",
    "amount(1)",
    "amount(a + b)",
    "TRUE",
    "1x",
    ".5",
    "(a",
    "a)",
    "a,b",
    "1e",
    "1e+",
    "#",
    "a $ b",
    "a..b",
    "1.2.3",
    "*a",
    "a ^",
    "log()",
    "eval(x)",
    "Drug[1]",
    "a; b",
    "'a'"
  )
  for (b in bad) {
    expect_error(parse(b), class = "qspforge_expression_error", info = b)
  }
  cnd <- tryCatch(parse("a < b < c"), qspforge_error = function(e) e)
  expect_match(conditionMessage(cnd), "cannot be chained")
  expect_match(conditionMessage(cnd), "position 7")
  cnd <- tryCatch(parse("kon * Drug +"), qspforge_error = function(e) e)
  expect_match(conditionMessage(cnd), "unexpected end of expression")
})

test_that("non-string input is an expression error", {
  expect_error(parse(1), class = "qspforge_expression_error")
  expect_error(parse(c("a", "b")), class = "qspforge_expression_error")
  expect_error(parse(NA_character_), class = "qspforge_expression_error")
})

# --- symbols and types -------------------------------------------------------

test_that("symbols resolve and are reported", {
  res <- check("-CL / central * Drug + kon * Drug * amount(Target) / central")
  expect_setequal(
    unique(res$symbols),
    c("CL", "central", "Drug", "kon", "amount(Target)")
  )
  expect_false(res$boolean)
})

test_that("unknown symbols are expression errors", {
  cnd <- tryCatch(check("CL * Drg"), qspforge_error = function(e) e)
  expect_s3_class(cnd, "qspforge_expression_error")
  expect_match(conditionMessage(cnd), "unknown symbol 'Drg' at position 6")
})

test_that("observables are only allowed in observable expressions", {
  expect_error(check("RO * Drug"), class = "qspforge_expression_error")
  expect_identical(check("RO * Drug", obs = TRUE)$unit, "mg/L")
})

test_that("amount() requires a species", {
  expect_identical(check("amount(Drug)")$unit, "mg")
  expect_error(check("amount(CL)"), class = "qspforge_expression_error")
  expect_error(check("amount(nothing)"), class = "qspforge_expression_error")
})

test_that("type errors are expression errors", {
  for (e in c(
    "!Drug",
    "Drug && Drug > 0",
    "(Drug > 0) + 1",
    "-(Drug > 0)",
    "piecewise(Drug, Drug, 0)",
    "piecewise(Drug > 0, time > 0, 0)",
    "exp(Drug > 0)",
    "min(Drug > 0, 1)"
  )) {
    expect_error(check(e), class = "qspforge_expression_error", info = e)
  }
  expect_true(check("Drug > 0 && !(time < 0)")$boolean)
})

# --- units -------------------------------------------------------------------

test_that("arithmetic units are derived", {
  res <- check("-CL / central * Drug")
  expect_identical(
    qspforge:::qsp_unit_factor(res$unit, "mg/L/h"),
    1
  )
  expect_identical(check("time")$unit, "h")
  expect_identical(check("pi")$unit, "1")
  expect_identical(check("abs(Drug)")$unit, "mg/L")
  expect_identical(check("Drug^2")$unit, "mg^2/L^2")
  expect_identical(check("pow(Drug, 2)")$unit, "mg^2/L^2")
  expect_identical(check("Drug^-1")$unit, "L/mg")
  expect_identical(check("sqrt(Drug * Drug)")$unit, "mg/L")
  expect_identical(check("k * Tumor")$unit, "mm^3/h")
})

test_that("dimension mismatches are unit errors (spec: mg + h)", {
  bad <- c(
    "Drug + k",
    "Drug - CL",
    "Drug + Target",
    "Drug < time",
    "min(Drug, k)",
    "max(Drug, Drug, Tumor)",
    "piecewise(Drug, time > 1, k)",
    "exp(Drug)",
    "log(time)",
    "log10(CL)",
    "floor(Drug)",
    "ceiling(time)",
    "Drug^k",
    "Drug^0.5",
    "Drug^(1/3)",
    "sqrt(Drug)",
    "2^Drug",
    "Drug + amount(Target) * 0",
    "Drug + 2 * k"
  )
  for (b in bad) {
    expect_error(check(b), class = "qspforge_unit_error", info = b)
  }
})

test_that("numbers take the unit of the quantity next to them (spec D-022)", {
  # comparisons and sums with a quantity
  expect_true(check("Drug > 10")$boolean)
  expect_true(check("10 < Drug")$boolean)
  expect_true(check("time >= 2")$boolean)
  expect_identical(check("Drug + 1")$unit, "mg/L")
  expect_identical(check("1 - Drug")$unit, "mg/L")
  expect_identical(check("1 + 0.1 * Drug")$unit, "mg/L")
  expect_identical(check("Drug + 2 * 3")$unit, "mg/L")
  expect_identical(check("Drug + -1")$unit, "mg/L")
  # the number is read in that unit, so no conversion is inserted
  expect_identical(check("Cthr > 10")$checked, "(Cthr > 10)")
  expect_identical(
    check("max(1, Drug, Cthr)")$checked,
    "max(1, Drug, (0.001 * Cthr))"
  )
  expect_identical(check("piecewise(5, time > 1, Drug)")$unit, "mg/L")
  # multiplication keeps numbers dimensionless
  expect_identical(check("2 * Drug")$unit, "mg/L")
  expect_identical(check("1 + Drug / Drug")$unit, "1")
  expect_identical(check("2 + 3")$unit, "1")
})

test_that("the literal 0 adopts any dimension", {
  expect_true(check("Drug > 0")$boolean)
  expect_true(check("0 < Drug")$boolean)
  expect_identical(check("Drug + 0")$unit, "mg/L")
  expect_identical(check("0 - Drug")$unit, "mg/L")
  expect_identical(check("max(0, Drug)")$unit, "mg/L")
  expect_identical(check("piecewise(0, time > 0, Drug)")$unit, "mg/L")
})

test_that("compatible units with different scales are converted", {
  res <- check("Drug > Cthr")
  expect_identical(res$checked, "(Drug > (0.001 * Cthr))")
  expect_identical(res$conversions$factor, 0.001)
  expect_identical(res$conversions$from, "ug/L")
  expect_identical(res$conversions$to, "mg/L")
  res <- check("min(Drug, Cthr)")
  expect_identical(res$checked, "min(Drug, (0.001 * Cthr))")
  expect_identical(check("Cthr + Drug")$checked, "(Cthr + (1000 * Drug))")
})

test_that("dimensionless quantities with a scale become plain numbers", {
  expect_identical(
    check("exp(ratio)")$checked,
    "exp((9.9999999999999995e-07 * ratio))"
  )
  expect_identical(check("(Drug / Cthr)^(k * time)")$unit, "1")
  expect_identical(check("(Drug / Cthr)^(k * time) * Drug")$unit, "mg/L")
  # x * 0 is not the literal 0 and keeps its dimension
  expect_error(
    check("Drug + amount(Target) * 0"),
    class = "qspforge_unit_error"
  )
  expect_identical(
    check("log(Drug / Cthr)")$checked,
    "log((1000 * (Drug / Cthr)))"
  )
})

test_that("expressions are coerced to an expected unit", {
  expect_identical(check("k * Drug", expected = "mg/L/h")$checked, "(k * Drug)")
  res <- check("k * Drug", expected = "ug/L/h")
  expect_identical(res$checked, "(1000 * (k * Drug))")
  expect_identical(res$unit, "ug/L/h")
  expect_error(
    check("k * Drug", expected = "mg/h"),
    class = "qspforge_unit_error"
  )
  expect_error(
    check("Drug > 0", expected = "mg/L"),
    class = "qspforge_expression_error"
  )
})

test_that("an expression made only of numbers takes the target unit", {
  expect_identical(check("5", expected = "mg/L")$unit, "mg/L")
  expect_identical(check("-5", expected = "mg/L")$unit, "mg/L")
  expect_identical(check("0", expected = "mg/L")$unit, "mg/L")
  expect_identical(check("2 * 3", expected = "mg/L")$unit, "mg/L")
  expect_identical(check("5", expected = "ug/L")$checked, "5")
  expect_identical(check("5", expected = "1")$unit, "1")
  # a quantity still has to match the target
  expect_error(check("2 * k", expected = "mg/L"), class = "qspforge_unit_error")
})

# --- evaluation --------------------------------------------------------------

values <- c(
  central = 3,
  Drug = 2.5,
  Target = 0.7,
  CL = 5,
  k = 0.1,
  Cthr = 800,
  Tumor = 120,
  kon = 0.02,
  ratio = 4,
  "amount(Drug)" = 7.5,
  "amount(Target)" = 2.1,
  time = 1.5
)

# Evaluation and differentiation are tested on dimensionless symbols so that
# arbitrary arithmetic is unit-consistent.
plain_symbols <- qspforge:::qsp_symbol_table(
  names = symbols$names,
  kinds = symbols$kinds,
  units = rep("1", length(symbols$names)),
  amount_units = ifelse(symbols$kinds == "species", "1", NA)
)

evaluate <- function(text, optimize = TRUE, wrt = NULL, vals = values) {
  qspforge:::qsp_expr_eval(text, plain_symbols, "1", vals, optimize, wrt)
}

eval_cases <- c(
  "-CL / central * Drug",
  "kon * Drug * Target - k * amount(Target) / central",
  "piecewise(1, time > 2, 2, time > 1, 3)",
  "piecewise(1, time > 1, 2, time > 0, 3)",
  "min(Drug, Cthr, 3) + max(0, Target)",
  "exp(-k * time) * Drug + log(Drug / Drug) + log10(ratio)",
  "sqrt(Drug * Drug) + abs(-Drug) + floor(time) + ceiling(time)",
  "Drug^2 / (Drug + Cthr)^2 + pow(Drug, 3) / Drug^3",
  "2 * 3 + k * 4 / 2 - 1 / 8",
  "piecewise(Drug, Drug > Cthr && time >= 1.5 || !(k < 1), 0)",
  "k * Drug + k * Drug + (k * Drug) * (k * Drug)",
  "Tumor * (1 - Tumor / Tumor)",
  "log(-1 * ratio)",
  "Drug / 0 * 0"
)

test_that("tape and AST evaluation agree bit for bit", {
  for (e in eval_cases) {
    res <- evaluate(e)
    expect_identical(res$tape, res$ast, info = e)
  }
})

test_that("optimisation does not change results (spec 06 §6.4)", {
  for (e in eval_cases) {
    expect_identical(
      evaluate(e, optimize = TRUE)$tape,
      evaluate(e, optimize = FALSE)$tape,
      info = e
    )
  }
})

test_that("expected values are computed", {
  expect_equal(evaluate("-CL / central * Drug")$tape, -5 / 3 * 2.5)
  expect_identical(evaluate("piecewise(1, time > 2, 2, time > 1, 3)")$tape, 2)
  expect_identical(evaluate("piecewise(1, time > 1, 2, time > 0, 3)")$tape, 1)
  # 2.5 mg/L > 800 ug/L = 0.8 mg/L (with units; conversion inserted)
  res <- qspforge:::qsp_expr_eval("Drug > Cthr", symbols, "h", values)
  expect_identical(res$tape, 1)
  res <- qspforge:::qsp_expr_eval("Cthr + Drug", symbols, "h", values)
  expect_identical(res$tape, 800 + 1000 * 2.5)
  expect_equal(evaluate("pi")$tape, base::pi)
  expect_true(is.nan(evaluate("log(-1 * ratio)")$tape))
  expect_true(is.na(evaluate("min(Drug, log(-1 * ratio))")$tape))
})

test_that("constant folding and common subexpressions shrink the graph", {
  instructions <- function(res) res$n_static + res$n_dynamic
  folded <- evaluate("2 * 3 + k")
  plain <- evaluate("2 * 3 + k", optimize = FALSE)
  expect_identical(instructions(folded), 3L) # 6, k, +
  expect_identical(instructions(plain), 5L)
  cse <- evaluate("k * Drug + k * Drug")
  no_cse <- evaluate("k * Drug + k * Drug", optimize = FALSE)
  expect_lt(cse$n_nodes, no_cse$n_nodes)
})

test_that("parameter-only subexpressions are evaluated once per run", {
  res <- evaluate("CL / central * Drug")
  expect_gt(res$n_static, 0)
  expect_identical(
    evaluate("CL / central * Drug", optimize = FALSE)$n_static,
    0L
  )
})

# --- symbolic differentiation -------------------------------------------------

central_difference <- function(text, wrt, vals = values) {
  h <- 1e-6 * max(1, abs(vals[[wrt]]))
  up <- vals
  down <- vals
  up[[wrt]] <- vals[[wrt]] + h
  down[[wrt]] <- vals[[wrt]] - h
  (evaluate(text, vals = up)$tape - evaluate(text, vals = down)$tape) / (2 * h)
}

deriv_cases <- list(
  c("-CL / central * Drug", "Drug"),
  c("-CL / central * Drug", "central"),
  c("kon * Drug * Target - k * amount(Target) / central", "Target"),
  c("kon * Drug * Target - k * amount(Target) / central", "amount(Target)"),
  c("exp(-k * time) * Drug", "k"),
  c("exp(-k * time) * Drug", "time"),
  c("log(Drug / Cthr) + log10(ratio)", "Drug"),
  c("log(Drug / Cthr) + log10(ratio)", "ratio"),
  c("sqrt(Drug * Target)", "Target"),
  c("Drug^3 / (Drug + Cthr)^2", "Drug"),
  c("(Drug / Cthr)^k", "k"),
  c("(Drug / Cthr)^k", "Cthr"),
  c("pow(ratio, k)", "ratio"),
  c("abs(Drug - 3)", "Drug"),
  c("min(Drug, 3) + max(Target, 0.1)", "Drug"),
  c("min(Drug, 3) + max(Target, 0.1)", "Target"),
  c("piecewise(Drug^2, time > 1, Drug)", "Drug"),
  c("Tumor * k * (1 - Tumor / Tumor) + k * Tumor", "Tumor"),
  c("floor(time) * Drug", "Drug")
)

test_that("symbolic derivatives match central finite differences", {
  for (case in deriv_cases) {
    res <- evaluate(case[[1]], wrt = case[[2]])
    fd <- central_difference(case[[1]], case[[2]])
    expect_equal(
      res$derivative,
      fd,
      tolerance = 1e-6,
      info = paste(case, collapse = " d/d ")
    )
  }
})

test_that("derivatives are identical with and without optimisation", {
  for (case in deriv_cases) {
    expect_identical(
      evaluate(case[[1]], wrt = case[[2]])$derivative,
      evaluate(case[[1]], wrt = case[[2]], optimize = FALSE)$derivative,
      info = paste(case, collapse = " d/d ")
    )
  }
})

test_that("derivative conventions at kinks take the documented side", {
  at <- values
  at[["Drug"]] <- 3
  # abs'(0) = +1 (right-hand value)
  expect_identical(
    evaluate("abs(Drug - 3)", wrt = "Drug", vals = at)$derivative,
    1
  )
  # min(a, b) with a == b takes d(b); here b = 3 is constant
  expect_identical(
    evaluate("min(Drug, 3)", wrt = "Drug", vals = at)$derivative,
    0
  )
  expect_identical(evaluate("Drug > 2", wrt = "Drug")$derivative, 0)
})
