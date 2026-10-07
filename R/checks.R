# Argument checks shared by the public API. All failures are
# qspforge_error conditions naming the argument.

qsp_check_string <- function(x, arg, component = NULL, component_id = NULL) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) {
    qsp_abort(
      sprintf("`%s` must be a single non-empty string.", arg),
      component = component,
      component_id = component_id
    )
  }
  invisible(x)
}

qsp_check_optional_string <- function(
  x,
  arg,
  component = NULL,
  component_id = NULL
) {
  if (!is.null(x)) {
    if (!is.character(x) || length(x) != 1L || is.na(x)) {
      qsp_abort(
        sprintf("`%s` must be NULL or a single string.", arg),
        component = component,
        component_id = component_id
      )
    }
  }
  invisible(x)
}

qsp_check_number <- function(
  x,
  arg,
  component = NULL,
  component_id = NULL,
  lower = -Inf,
  lower_inclusive = TRUE,
  upper = Inf,
  upper_inclusive = TRUE
) {
  if (
    !is.numeric(x) ||
      length(x) != 1L ||
      is.na(x) ||
      !is.finite(x)
  ) {
    qsp_abort(
      sprintf("`%s` must be a single finite number.", arg),
      component = component,
      component_id = component_id
    )
  }
  too_low <- if (lower_inclusive) x < lower else x <= lower
  too_high <- if (upper_inclusive) x > upper else x >= upper
  if (too_low || too_high) {
    lo <- if (is.finite(lower)) {
      paste0(if (lower_inclusive) ">= " else "> ", format(lower))
    }
    hi <- if (is.finite(upper)) {
      paste0(if (upper_inclusive) "<= " else "< ", format(upper))
    }
    qsp_abort(
      sprintf(
        "`%s` must be %s, but is %s.",
        arg,
        paste(c(lo, hi), collapse = " and "),
        format(x)
      ),
      component = component,
      component_id = component_id
    )
  }
  invisible(as.double(x))
}

qsp_check_flag <- function(x, arg, component = NULL, component_id = NULL) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    qsp_abort(
      sprintf("`%s` must be TRUE or FALSE.", arg),
      component = component,
      component_id = component_id
    )
  }
  invisible(x)
}

qsp_check_choice <- function(
  x,
  arg,
  choices,
  component = NULL,
  component_id = NULL
) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !x %in% choices) {
    qsp_abort(
      sprintf(
        "`%s` must be one of %s.",
        arg,
        paste0("\"", choices, "\"", collapse = ", ")
      ),
      component = component,
      component_id = component_id
    )
  }
  invisible(x)
}
