# Rules (spec 02 §2.9).

#' Add a rule
#'
#' @inheritParams add_compartment
#' @param type `"initial"` (evaluated once at time 0, after variants),
#'   `"assignment"` (holds at all times) or `"algebraic"` (`expression = 0`
#'   is solved for `target`; requires the DAE solver). Rate rules are
#'   written with [add_ode()].
#' @param target The variable the rule determines: an ID, or
#'   `amount(<species>)` to set a species amount (a species ID alone means
#'   its concentration). Required for every type; for algebraic rules it
#'   names the algebraic variable.
#' @param expression The rule expression.
#'
#' @return The modified `qsp_model`.
#' @export
#' @examples
#' qsp_model("m", time_unit = "h") |>
#'   add_parameter("WT", value = 70, unit = "kg") |>
#'   add_parameter("CL_per_kg", value = 0.1, unit = "L/h/kg") |>
#'   add_parameter("CL", value = 1, unit = "L/h") |>
#'   add_rule("assignment", target = "CL", expression = "CL_per_kg * WT")
add_rule <- function(model, type, target, expression) {
  qsp_check_model(model)
  qsp_check_choice(
    type,
    "type",
    c("initial", "assignment", "algebraic"),
    "rule",
    if (is.character(target)) target[1] else NULL
  )
  if (missing(target) || is.null(target)) {
    qsp_abort(
      "`target` is required for every rule type.",
      class = "qspforge_validation_error",
      component = "rule"
    )
  }
  parsed <- qsp_parse_target(target, "rule", target)
  if (type == "algebraic" && parsed$amount) {
    qsp_abort(
      sprintf("Invalid algebraic rule target '%s'.", target),
      class = "qspforge_validation_error",
      component = "rule",
      component_id = target,
      suggestion = "Name the algebraic variable by its ID."
    )
  }
  key <- parsed$id
  if (key %in% names(model$rules)) {
    qsp_abort(
      sprintf("'%s' already has a rule.", key),
      class = "qspforge_validation_error",
      component = "rule",
      component_id = target
    )
  }
  qsp_check_expression_syntax(expression, "expression", "rule", target)
  qsp_add_component(
    model,
    "rules",
    key,
    list(type = type, target = target, expression = expression)
  )
}
