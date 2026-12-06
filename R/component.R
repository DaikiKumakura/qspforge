# Compartments, species, states, parameters and observables
# (spec 02 §2.3-2.6, §2.15).

#' Add a compartment
#'
#' In expressions, the compartment ID stands for its volume.
#'
#' @param model A `qsp_model`.
#' @param id Compartment ID (letters, digits, `_`; unique in the model).
#' @param volume Initial volume, a finite number `> 0`.
#' @param unit Volume unit, e.g. `"L"` or `"mL"`.
#' @param label Optional display name.
#'
#' @return The modified `qsp_model`.
#' @export
#' @examples
#' qsp_model("m", time_unit = "h") |>
#'   add_compartment("central", volume = 3, unit = "L")
add_compartment <- function(model, id, volume, unit, label = NULL) {
  qsp_check_model(model)
  qsp_check_new_id(model, id, "compartment")
  qsp_check_number(
    volume,
    "volume",
    "compartment",
    id,
    lower = 0,
    lower_inclusive = FALSE
  )
  qsp_check_string(unit, "unit", "compartment", id)
  qsp_check_unit(unit, "volume", "compartment", id, "Compartment volume")
  qsp_check_optional_string(label, "label", "compartment", id)
  qsp_add_component(
    model,
    "compartments",
    id,
    list(volume = as.double(volume), unit = unit, label = label)
  )
}

#' Add a species
#'
#' Species are always stored as amounts. In expressions, the species ID
#' means its **concentration** and `amount(ID)` means its amount.
#'
#' @inheritParams add_compartment
#' @param compartment ID of the compartment containing the species.
#' @param initial Initial value, interpreted according to `initial_type`.
#' @param unit Unit of `initial`: an amount unit (e.g. `"mg"`, `"nmol"`,
#'   `"item"`) when `initial_type = "amount"`, or a concentration unit (e.g.
#'   `"mg/L"`) when `initial_type = "concentration"`.
#' @param initial_type `"concentration"` (default) or `"amount"`.
#' @param nonnegative If `TRUE` (default), small negative values produced by
#'   the solver are corrected to 0 and recorded; larger ones are an error.
#' @param boundary If `TRUE`, the species takes part in reactions without
#'   being changed by them.
#'
#' @return The modified `qsp_model`.
#' @export
#' @examples
#' qsp_model("m", time_unit = "h") |>
#'   add_compartment("central", volume = 3, unit = "L") |>
#'   add_species("Drug", compartment = "central", initial = 0, unit = "mg/L")
add_species <- function(
  model,
  id,
  compartment,
  initial,
  unit,
  initial_type = "concentration",
  label = NULL,
  nonnegative = TRUE,
  boundary = FALSE
) {
  qsp_check_model(model)
  qsp_check_new_id(model, id, "species")
  qsp_check_string(compartment, "compartment", "species", id)
  qsp_check_number(initial, "initial", "species", id)
  qsp_check_string(unit, "unit", "species", id)
  qsp_check_choice(
    initial_type,
    "initial_type",
    c("concentration", "amount"),
    "species",
    id
  )
  qsp_check_optional_string(label, "label", "species", id)
  qsp_check_flag(nonnegative, "nonnegative", "species", id)
  qsp_check_flag(boundary, "boundary", "species", id)
  qsp_check_unit(
    unit,
    initial_type,
    "species",
    id,
    sprintf("The unit of a species with initial_type = \"%s\"", initial_type)
  )
  if (nonnegative && initial < 0) {
    qsp_abort(
      sprintf(
        "Initial value %s is negative but nonnegative = TRUE.",
        format(initial)
      ),
      class = "qspforge_validation_error",
      component = "species",
      component_id = id
    )
  }
  qsp_add_component(
    model,
    "species",
    id,
    list(
      compartment = compartment,
      initial = as.double(initial),
      unit = unit,
      initial_type = initial_type,
      nonnegative = nonnegative,
      boundary = boundary,
      label = label
    )
  )
}

#' Add a generic state
#'
#' A state is an ODE variable that is not a species (e.g. tumor volume). In
#' expressions, the state ID means its value.
#'
#' @inheritParams add_compartment
#' @param initial Initial value.
#' @param unit Unit of the state (use `"1"` for dimensionless).
#' @param nonnegative If `TRUE`, small negative solver values are corrected
#'   to 0 and recorded; larger ones are an error. Default `FALSE`.
#'
#' @return The modified `qsp_model`.
#' @export
#' @examples
#' qsp_model("m", time_unit = "day") |>
#'   add_state("Tumor", initial = 100, unit = "mm3", nonnegative = TRUE)
add_state <- function(
  model,
  id,
  initial,
  unit,
  nonnegative = FALSE,
  label = NULL
) {
  qsp_check_model(model)
  qsp_check_new_id(model, id, "state")
  qsp_check_number(initial, "initial", "state", id)
  qsp_check_string(unit, "unit", "state", id)
  qsp_check_unit(
    unit,
    c("dimensionless", "amount", "volume", "time", "concentration", "other"),
    "state",
    id,
    "State unit"
  )
  qsp_check_flag(nonnegative, "nonnegative", "state", id)
  qsp_check_optional_string(label, "label", "state", id)
  if (nonnegative && initial < 0) {
    qsp_abort(
      sprintf(
        "Initial value %s is negative but nonnegative = TRUE.",
        format(initial)
      ),
      class = "qspforge_validation_error",
      component = "state",
      component_id = id
    )
  }
  qsp_add_component(
    model,
    "states",
    id,
    list(
      initial = as.double(initial),
      unit = unit,
      nonnegative = nonnegative,
      label = label
    )
  )
}

#' Add a parameter
#'
#' @inheritParams add_compartment
#' @param value Parameter value, a finite number.
#' @param unit Unit of the parameter. Required; use `"1"` for dimensionless
#'   parameters (a missing unit is never assumed to be dimensionless).
#'
#' @return The modified `qsp_model`.
#' @export
#' @examples
#' qsp_model("m", time_unit = "h") |>
#'   add_parameter("CL", value = 5, unit = "L/h")
add_parameter <- function(model, id, value, unit, label = NULL) {
  qsp_check_model(model)
  qsp_check_new_id(model, id, "parameter")
  qsp_check_number(value, "value", "parameter", id)
  if (missing(unit)) {
    qsp_abort(
      "`unit` is required.",
      class = "qspforge_unit_error",
      component = "parameter",
      component_id = id,
      suggestion = "Use unit = \"1\" for a dimensionless parameter."
    )
  }
  qsp_check_string(unit, "unit", "parameter", id)
  qsp_check_unit(
    unit,
    c("dimensionless", "amount", "volume", "time", "concentration", "other"),
    "parameter",
    id,
    "Parameter unit"
  )
  qsp_check_optional_string(label, "label", "parameter", id)
  qsp_add_component(
    model,
    "parameters",
    id,
    list(value = as.double(value), unit = unit, label = label)
  )
}

#' Add an observable
#'
#' Observables are derived outputs. They are not states and never affect the
#' simulated dynamics. Observable expressions may refer to other observables.
#'
#' @inheritParams add_compartment
#' @param expression Expression defining the observable.
#' @param unit Unit of the observable; the expression's unit must be
#'   convertible to it.
#'
#' @return The modified `qsp_model`.
#' @export
#' @examples
#' qsp_model("m", time_unit = "h") |>
#'   add_compartment("central", volume = 1, unit = "L") |>
#'   add_species("Target", "central", initial = 10, unit = "nmol/L") |>
#'   add_species("Complex", "central", initial = 0, unit = "nmol/L") |>
#'   add_observable("RO", "Complex / (Target + Complex)", unit = "1")
add_observable <- function(model, id, expression, unit, label = NULL) {
  qsp_check_model(model)
  qsp_check_new_id(model, id, "observable")
  qsp_check_expression_syntax(expression, "expression", "observable", id)
  qsp_check_string(unit, "unit", "observable", id)
  qsp_check_unit(
    unit,
    c("dimensionless", "amount", "volume", "time", "concentration", "other"),
    "observable",
    id,
    "Observable unit"
  )
  qsp_check_optional_string(label, "label", "observable", id)
  qsp_add_component(
    model,
    "observables",
    id,
    list(expression = expression, unit = unit, label = label)
  )
}
