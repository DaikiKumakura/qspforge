# Events (spec 02 §2.12).

#' Add an event
#'
#' The event fires when `trigger` changes from false to true. All
#' assignments are applied simultaneously.
#'
#' @inheritParams add_compartment
#' @param id Event ID.
#' @param trigger Condition expression. `==` and `!=` are not allowed in
#'   triggers (use `>=` or `<=`).
#' @param assignments Named character vector: names are targets (an ID, or
#'   `amount(<species>)`), values are expressions. A value that is a single
#'   number is interpreted in the target's unit.
#' @param delay Delay between triggering and execution (model time unit),
#'   a number `>= 0`. Assignment values are computed at trigger time.
#' @param priority Events firing at the same time run in decreasing
#'   priority. Two events with the same priority must not assign the same
#'   target.
#'
#' @return The modified `qsp_model`.
#' @export
#' @examples
#' qsp_model("m", time_unit = "h") |>
#'   add_parameter("infusion_rate", value = 5, unit = "mg/h") |>
#'   add_event(
#'     "stop_infusion",
#'     trigger = "time >= t_stop",
#'     assignments = c(infusion_rate = "0")
#'   ) |>
#'   add_parameter("t_stop", value = 2, unit = "h")
add_event <- function(
  model,
  id,
  trigger,
  assignments,
  delay = 0,
  priority = 0
) {
  qsp_check_model(model)
  qsp_check_new_id(model, id, "event")
  qsp_check_expression_syntax(trigger, "trigger", "event", id)
  if (grepl("==|!=", trigger)) {
    qsp_abort(
      sprintf(
        "Trigger '%s' uses '==' or '!=', which are not allowed in triggers.",
        trigger
      ),
      class = "qspforge_validation_error",
      component = "event",
      component_id = id,
      suggestion = "Use '>=' or '<=' (equality cannot be detected reliably during integration)."
    )
  }
  if (
    !is.character(assignments) ||
      length(assignments) == 0L ||
      anyNA(assignments) ||
      is.null(names(assignments)) ||
      any(names(assignments) == "")
  ) {
    qsp_abort(
      "`assignments` must be a non-empty named character vector, e.g. c(k = \"0\").",
      class = "qspforge_validation_error",
      component = "event",
      component_id = id
    )
  }
  targets <- vapply(
    names(assignments),
    function(t) qsp_parse_target(t, "event", id)$id,
    character(1)
  )
  if (anyDuplicated(targets)) {
    qsp_abort(
      sprintf(
        "Event assigns '%s' more than once.",
        targets[anyDuplicated(targets)]
      ),
      class = "qspforge_validation_error",
      component = "event",
      component_id = id
    )
  }
  for (target in names(assignments)) {
    qsp_check_expression_syntax(
      assignments[[target]],
      sprintf("assignments[\"%s\"]", target),
      "event",
      id
    )
  }
  qsp_check_number(delay, "delay", "event", id, lower = 0)
  qsp_check_number(priority, "priority", "event", id)

  qsp_add_component(
    model,
    "events",
    id,
    list(
      trigger = trigger,
      assignments = as.list(assignments),
      delay = as.double(delay),
      priority = as.double(priority),
      trigger_initial_value = FALSE,
      persistent = TRUE,
      use_values_from_trigger_time = TRUE
    )
  )
}
