# Variants (spec 02 §2.14). Variants never modify the model.

#' Define a variant
#'
#' A variant overrides parameter values, initial values or compartment
#' volumes for a simulation without changing the model. When several
#' variants are given to [simulate()], they are applied from left to right
#' and the last value given for a component is used.
#'
#' @param parameters Named numeric vector of parameter values.
#' @param initials Named numeric vector of initial values for species
#'   (interpreted with the species' `initial_type` and `unit`) and states.
#' @param compartments Named numeric vector of compartment volumes (`> 0`),
#'   in the compartments' units.
#'
#' @return An object of class `qsp_variant`.
#' @export
#' @examples
#' v <- variant(parameters = c(CL = 4.2, V = 35), initials = c(Target = 12))
#' v
variant <- function(parameters = NULL, initials = NULL, compartments = NULL) {
  parameters <- qsp_check_variant_values(parameters, "parameters")
  initials <- qsp_check_variant_values(initials, "initials")
  compartments <- qsp_check_variant_values(compartments, "compartments")
  if (length(parameters) + length(initials) + length(compartments) == 0L) {
    qsp_abort("A variant needs at least one value.", component = "variant")
  }
  if (any(compartments <= 0)) {
    bad <- names(compartments)[compartments <= 0][1]
    qsp_abort(
      sprintf("Compartment volume for '%s' must be > 0.", bad),
      component = "variant",
      component_id = bad
    )
  }
  structure(
    list(
      parameters = parameters,
      initials = initials,
      compartments = compartments
    ),
    class = "qsp_variant"
  )
}

qsp_check_variant_values <- function(x, arg) {
  if (is.null(x)) {
    return(stats::setNames(numeric(), character()))
  }
  nms <- names(x)
  if (
    !is.numeric(x) ||
      is.null(nms) ||
      anyNA(nms) ||
      any(nms == "") ||
      any(!is.finite(x))
  ) {
    qsp_abort(
      sprintf("`%s` must be a named numeric vector of finite values.", arg),
      component = "variant"
    )
  }
  if (anyDuplicated(nms)) {
    qsp_abort(
      sprintf("`%s` gives '%s' more than once.", arg, nms[anyDuplicated(nms)]),
      component = "variant",
      component_id = nms[anyDuplicated(nms)]
    )
  }
  bad <- !grepl("^[A-Za-z_][A-Za-z0-9_]*$", nms)
  if (any(bad)) {
    qsp_abort(
      sprintf("`%s` contains the invalid ID '%s'.", arg, nms[bad][1]),
      class = "qspforge_validation_error",
      component = "variant",
      component_id = nms[bad][1]
    )
  }
  stats::setNames(as.double(x), nms)
}

is_qsp_variant <- function(x) inherits(x, "qsp_variant")

# Normalises the `variant` argument: NULL, a qsp_variant or a list of them.
qsp_as_variant_list <- function(variant, arg = "variant") {
  if (is.null(variant)) {
    return(list())
  }
  if (is_qsp_variant(variant)) {
    return(list(variant))
  }
  if (
    is.list(variant) &&
      length(variant) > 0L &&
      all(vapply(variant, is_qsp_variant, logical(1)))
  ) {
    return(unname(variant))
  }
  qsp_abort(
    sprintf(
      "`%s` must be NULL, a variant() object, or a list of variant() objects.",
      arg
    )
  )
}

#' @export
print.qsp_variant <- function(x, ...) {
  qsp_check_dots_empty(...)
  cat("<qsp_variant>\n")
  for (field in c("parameters", "initials", "compartments")) {
    v <- x[[field]]
    if (length(v) > 0L) {
      cat(
        "  ",
        field,
        ": ",
        paste(names(v), format(v), sep = " = ", collapse = ", "),
        "\n",
        sep = ""
      )
    }
  }
  invisible(x)
}

#' @export
as.data.frame.qsp_variant <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  ...
) {
  qsp_check_dots_empty(...)
  out <- data.frame(
    kind = rep(
      c("parameter", "initial", "compartment"),
      c(length(x$parameters), length(x$initials), length(x$compartments))
    ),
    id = c(names(x$parameters), names(x$initials), names(x$compartments)),
    value = unname(c(x$parameters, x$initials, x$compartments))
  )
  if (!is.null(row.names)) {
    rownames(out) <- row.names
  }
  out
}
