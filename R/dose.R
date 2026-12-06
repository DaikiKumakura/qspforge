# Dosing regimens (spec 02 §2.13, D-050). Doses are separate from the model.

#' Define a dosing regimen
#'
#' All times (`time`, `interval`, `lag`, `duration`) are numbers in the
#' model's time unit. A dose without `rate` and `duration` is a bolus; give
#' exactly one of `rate` or `duration` for an infusion. First-order
#' absorption is modelled with a depot species and a reaction, not as a dose
#' type.
#'
#' @param target ID of the dosed species.
#' @param amount Amount per dose, a number `> 0`.
#' @param unit Amount unit, e.g. `"mg"`; must be compatible with the target
#'   species' amount unit.
#' @param time Time of the first dose (`>= 0`).
#' @param interval Time between doses; required when `n > 1` and not allowed
#'   when `n = 1`.
#' @param n Total number of doses (not the number of additional doses).
#' @param rate Infusion rate in `unit` per model time unit.
#' @param duration Infusion duration.
#' @param lag Lag time added to every dose time (`>= 0`).
#' @param bioavailability Fraction of each dose that reaches the target,
#'   `0 < bioavailability <= 1`. For infusions the delivered rate is
#'   `bioavailability * amount / duration`.
#'
#' @return An object of class `qsp_dose`.
#' @export
#' @examples
#' regimen <- dose(target = "Drug", amount = 100, unit = "mg",
#'                 time = 0, interval = 24, n = 7)
#' as.data.frame(regimen)
dose <- function(
  target,
  amount,
  unit,
  time = 0,
  interval = NULL,
  n = 1,
  rate = NULL,
  duration = NULL,
  lag = 0,
  bioavailability = 1
) {
  qsp_check_string(target, "target", component = "dose")
  qsp_check_number(
    amount,
    "amount",
    "dose",
    target,
    lower = 0,
    lower_inclusive = FALSE
  )
  qsp_check_string(unit, "unit", "dose", target)
  qsp_check_unit(unit, "amount", "dose", target, "Dose amount")
  qsp_check_number(time, "time", "dose", target, lower = 0)
  qsp_check_number(n, "n", "dose", target, lower = 1)
  if (n != floor(n)) {
    qsp_abort(
      "`n` must be a whole number (the total number of doses).",
      component = "dose",
      component_id = target
    )
  }
  if (n > 1) {
    if (is.null(interval)) {
      qsp_abort(
        "`interval` is required when `n` > 1.",
        component = "dose",
        component_id = target
      )
    }
    qsp_check_number(
      interval,
      "interval",
      "dose",
      target,
      lower = 0,
      lower_inclusive = FALSE
    )
  } else if (!is.null(interval)) {
    qsp_abort(
      "`interval` is only used when `n` > 1.",
      component = "dose",
      component_id = target,
      suggestion = "Remove `interval`, or set `n` to the total number of doses."
    )
  }
  if (!is.null(rate) && !is.null(duration)) {
    qsp_abort(
      "Give either `rate` or `duration` for an infusion, not both.",
      component = "dose",
      component_id = target
    )
  }
  if (!is.null(rate)) {
    qsp_check_number(
      rate,
      "rate",
      "dose",
      target,
      lower = 0,
      lower_inclusive = FALSE
    )
    duration_value <- amount / rate
  } else if (!is.null(duration)) {
    qsp_check_number(
      duration,
      "duration",
      "dose",
      target,
      lower = 0,
      lower_inclusive = FALSE
    )
    duration_value <- duration
  } else {
    duration_value <- NULL
  }
  qsp_check_number(lag, "lag", "dose", target, lower = 0)
  qsp_check_number(
    bioavailability,
    "bioavailability",
    "dose",
    target,
    lower = 0,
    lower_inclusive = FALSE,
    upper = 1
  )

  structure(
    list(
      target = target,
      amount = as.double(amount),
      unit = unit,
      time = as.double(time),
      interval = if (is.null(interval)) NULL else as.double(interval),
      n = as.double(n),
      rate = if (is.null(rate)) NULL else as.double(rate),
      duration = if (is.null(duration)) NULL else as.double(duration),
      lag = as.double(lag),
      bioavailability = as.double(bioavailability),
      type = if (is.null(duration_value)) "bolus" else "infusion",
      infusion_duration = duration_value
    ),
    class = "qsp_dose"
  )
}

is_qsp_dose <- function(x) inherits(x, "qsp_dose")

# Expanded schedule of one dose object.
qsp_dose_schedule <- function(x) {
  k <- seq_len(x$n) - 1
  start <- x$time + x$lag + k * (x$interval %||% 0)
  applied <- x$bioavailability * x$amount
  infusion <- identical(x$type, "infusion")
  data.frame(
    target = x$target,
    dose = seq_len(x$n),
    time = start,
    type = x$type,
    amount = x$amount,
    amount_applied = applied,
    unit = x$unit,
    rate = if (infusion) applied / x$infusion_duration else NA_real_,
    end_time = if (infusion) start + x$infusion_duration else start
  )
}

# Normalises the `dose` argument of simulate()/fit(): NULL, a qsp_dose, or a
# list of qsp_dose objects. Returns a list of qsp_dose.
qsp_as_dose_list <- function(dose, arg = "dose") {
  if (is.null(dose)) {
    return(list())
  }
  if (is_qsp_dose(dose)) {
    return(list(dose))
  }
  if (
    is.list(dose) &&
      length(dose) > 0L &&
      all(vapply(dose, is_qsp_dose, logical(1)))
  ) {
    return(unname(dose))
  }
  qsp_abort(
    sprintf(
      "`%s` must be NULL, a dose() object, or a list of dose() objects.",
      arg
    )
  )
}

#' @export
print.qsp_dose <- function(x, ...) {
  qsp_check_dots_empty(...)
  what <- if (identical(x$type, "bolus")) {
    "bolus"
  } else {
    sprintf("infusion over %s time units", format(x$infusion_duration))
  }
  cat(
    "<qsp_dose> ",
    format(x$amount),
    " ",
    x$unit,
    " ",
    what,
    " into ",
    x$target,
    "\n",
    sep = ""
  )
  if (x$n > 1) {
    cat(
      "  ",
      format(x$n),
      " doses every ",
      format(x$interval),
      " starting at ",
      format(x$time),
      "\n",
      sep = ""
    )
  } else {
    cat("  at time ", format(x$time), "\n", sep = "")
  }
  if (x$lag > 0) {
    cat("  lag: ", format(x$lag), "\n", sep = "")
  }
  if (x$bioavailability < 1) {
    cat("  bioavailability: ", format(x$bioavailability), "\n", sep = "")
  }
  invisible(x)
}

#' @export
as.data.frame.qsp_dose <- function(x, row.names = NULL, optional = FALSE, ...) {
  qsp_check_dots_empty(...)
  out <- qsp_dose_schedule(x)
  if (!is.null(row.names)) {
    rownames(out) <- row.names
  }
  out
}
