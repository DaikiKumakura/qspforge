# Unit system wrappers (spec 02 §2.10). The parser and dimensional algebra
# live in native code (src/units/).

# Parse a unit string. Returns list(display, dimensions, dimension, category,
# scale) or signals qspforge_unit_error.
qsp_unit_info <- function(unit) {
  if (!is.character(unit) || length(unit) != 1L || is.na(unit)) {
    qsp_abort("`unit` must be a single string.", class = "qspforge_unit_error")
  }
  qsp_native(qspforge_unit_info_, unit)
}

# Factor f with value_in_to = f * value_in_from.
qsp_unit_factor <- function(from, to) {
  qsp_native(qspforge_unit_factor_, from, to)
}

# Unit information of `a op b`, op in c("*", "/").
qsp_unit_combine <- function(a, op, b) {
  qsp_native(qspforge_unit_combine_, a, op, b)
}

# Check that `unit` parses and belongs to one of the allowed categories.
qsp_check_unit <- function(unit, allowed, component, component_id, what) {
  info <- tryCatch(
    qsp_unit_info(unit),
    qspforge_unit_error = function(e) {
      qsp_abort(
        conditionMessage_first_line(e),
        class = "qspforge_unit_error",
        component = component,
        component_id = component_id,
        suggestion = e$suggestion
      )
    }
  )
  if (!info$category %in% allowed) {
    qsp_abort(
      sprintf(
        "%s must have %s units, but '%s' has dimension %s.",
        what,
        paste(allowed, collapse = " or "),
        unit,
        info$dimension
      ),
      class = "qspforge_unit_error",
      component = component,
      component_id = component_id
    )
  }
  info
}

conditionMessage_first_line <- function(e) {
  strsplit(conditionMessage(e), "\n", fixed = TRUE)[[1]][[1]]
}
