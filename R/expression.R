# Internal wrappers around the native expression engine (spec 02 §2.11).

# Symbol table passed to native code: data.frame-like list with
# names, kinds, units, amount_units (NA except for species).
qsp_symbol_table <- function(names, kinds, units, amount_units = NULL) {
  if (is.null(amount_units)) {
    amount_units <- rep(NA_character_, length(names))
  }
  list(
    names = as.character(names),
    kinds = as.character(kinds),
    units = as.character(units),
    amount_units = as.character(amount_units)
  )
}

qsp_expr_parse <- function(text) {
  qsp_check_expression_string(text)
  qsp_native(qspforge_expr_parse_, text)
}

qsp_expr_check <- function(
  text,
  table,
  time_unit,
  allow_observables = FALSE,
  expected = NULL,
  bare_literal = FALSE
) {
  qsp_check_expression_string(text)
  qsp_native(
    qspforge_expr_check_,
    text,
    table,
    time_unit,
    allow_observables,
    expected,
    bare_literal
  )
}

qsp_expr_eval <- function(
  text,
  table,
  time_unit,
  values,
  optimize = TRUE,
  wrt = NULL,
  allow_observables = FALSE
) {
  qsp_check_expression_string(text)
  qsp_native(
    qspforge_expr_eval_,
    text,
    table,
    time_unit,
    allow_observables,
    values,
    optimize,
    wrt
  )
}

qsp_check_expression_string <- function(text) {
  if (!is.character(text) || length(text) != 1L || is.na(text)) {
    qsp_abort(
      "An expression must be a single string.",
      class = "qspforge_expression_error"
    )
  }
  invisible(text)
}
