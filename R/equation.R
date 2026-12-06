# Direct ODEs (spec 02 §2.8).

#' Add an ordinary differential equation
#'
#' Defines `d(target)/dt = rhs`. The target can be a state, a parameter, a
#' compartment (dynamic volume) or a species.
#'
#' @inheritParams add_compartment
#' @param target ID of the variable.
#' @param rhs Right-hand side expression. Its unit must be the target's unit
#'   divided by the model time unit.
#' @param basis For species only (required): `"concentration"` means the
#'   equation is for the concentration (converted internally to an amount
#'   equation using `dA/dt = V dC/dt + C dV/dt`); `"amount"` means it is for
#'   the amount. Must be `NULL` for other targets.
#'
#' @return The modified `qsp_model`.
#' @export
#' @examples
#' qsp_model("tumor", time_unit = "day") |>
#'   add_state("Tumor", initial = 100, unit = "mm3") |>
#'   add_parameter("kgrow", value = 0.1, unit = "1/day") |>
#'   add_ode(target = "Tumor", rhs = "kgrow * Tumor")
add_ode <- function(model, target, rhs, basis = NULL) {
  qsp_check_model(model)
  parsed <- qsp_parse_target(target, "ode", target)
  if (parsed$amount) {
    qsp_abort(
      sprintf("Invalid ODE target '%s'.", target),
      class = "qspforge_validation_error",
      component = "ode",
      component_id = target,
      suggestion = "Use the species ID as target with basis = \"amount\"."
    )
  }
  if (target %in% names(model$odes)) {
    qsp_abort(
      sprintf("'%s' already has an ODE.", target),
      class = "qspforge_validation_error",
      component = "ode",
      component_id = target
    )
  }
  qsp_check_expression_syntax(rhs, "rhs", "ode", target)
  if (!is.null(basis)) {
    qsp_check_choice(
      basis,
      "basis",
      c("concentration", "amount"),
      "ode",
      target
    )
  }
  qsp_add_component(model, "odes", target, list(rhs = rhs, basis = basis))
}
