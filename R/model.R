# The qsp_model object (spec 02 §2.1).

qsp_component_collections <- c(
  "compartments",
  "species",
  "states",
  "parameters",
  "reactions",
  "odes",
  "rules",
  "events",
  "observables"
)

# Collections whose names share the model-wide identifier namespace
# (spec 02 §2.2). ODEs and rules are keyed by target.
qsp_id_collections <- c(
  compartments = "compartment",
  species = "species",
  states = "state",
  parameters = "parameter",
  reactions = "reaction",
  events = "event",
  observables = "observable"
)

qsp_reserved_words <- c(
  "time",
  "pi",
  "TRUE",
  "FALSE",
  "exp",
  "log",
  "log10",
  "sqrt",
  "abs",
  "floor",
  "ceiling",
  "pow",
  "min",
  "max",
  "piecewise",
  "amount"
)

#' Create a QSP model
#'
#' Creates an empty model. Components are added with [add_compartment()],
#' [add_species()], [add_state()], [add_parameter()], [add_reaction()],
#' [add_ode()], [add_rule()], [add_event()] and [add_observable()]. All
#' `add_*()` functions return a modified copy; the input model is never
#' changed.
#'
#' @param name Model name (a non-empty string).
#' @param time_unit Unit of time used for every time value in the model,
#'   doses and simulations, e.g. `"h"`. Must be a time unit.
#' @param description Optional description.
#'
#' @return An object of class `qsp_model`.
#' @export
#' @examples
#' model <- qsp_model("PK model", time_unit = "h")
#' model
qsp_model <- function(name, time_unit, description = NULL) {
  qsp_check_string(name, "name", component = "model")
  qsp_check_string(time_unit, "time_unit", component = "model")
  qsp_check_optional_string(description, "description", component = "model")
  qsp_check_unit(time_unit, "time", "model", NULL, "`time_unit`")

  structure(
    list(
      schema_version = qsp_schema_version,
      name = name,
      description = description,
      time_unit = time_unit,
      compartments = list(),
      species = list(),
      states = list(),
      parameters = list(),
      reactions = list(),
      odes = list(),
      rules = list(),
      events = list(),
      observables = list(),
      metadata = list()
    ),
    class = c("qsp_model", "list")
  )
}

is_qsp_model <- function(x) inherits(x, "qsp_model")

qsp_check_model <- function(model, arg = "model") {
  if (!is_qsp_model(model)) {
    qsp_abort(
      sprintf("`%s` must be a qsp_model created by qsp_model().", arg)
    )
  }
  invisible(model)
}

# Validates identifier syntax and model-wide uniqueness (spec 02 §2.2).
qsp_check_new_id <- function(model, id, component) {
  if (!is.character(id) || length(id) != 1L || is.na(id)) {
    qsp_abort(
      "`id` must be a single string.",
      class = "qspforge_validation_error",
      component = component
    )
  }
  if (!grepl("^[A-Za-z_][A-Za-z0-9_]*$", id)) {
    qsp_abort(
      sprintf(
        "Invalid ID '%s': IDs must start with a letter or '_' and contain only letters, digits and '_'.",
        id
      ),
      class = "qspforge_validation_error",
      component = component,
      component_id = id,
      suggestion = "Use names such as 'Drug_central' instead of 'Drug.central' or 'Drug central'."
    )
  }
  if (id %in% qsp_reserved_words) {
    qsp_abort(
      sprintf("Invalid ID '%s': this name is reserved.", id),
      class = "qspforge_validation_error",
      component = component,
      component_id = id
    )
  }
  owner <- qsp_find_id(model, id)
  if (!is.null(owner)) {
    qsp_abort(
      sprintf("Duplicate ID '%s': already used by %s '%s'.", id, owner, id),
      class = "qspforge_validation_error",
      component = component,
      component_id = id,
      suggestion = "IDs must be unique across the whole model, e.g. 'Drug_central' and 'Drug_peripheral'."
    )
  }
  invisible(id)
}

# Component type that owns `id`, or NULL.
qsp_find_id <- function(model, id) {
  for (collection in names(qsp_id_collections)) {
    if (id %in% names(model[[collection]])) {
      return(qsp_id_collections[[collection]])
    }
  }
  NULL
}

qsp_add_component <- function(model, collection, key, value) {
  model[[collection]][[key]] <- value
  model
}

# Parses an expression at add time (syntax only) and re-raises errors with
# component context.
qsp_check_expression_syntax <- function(text, arg, component, component_id) {
  if (!is.character(text) || length(text) != 1L || is.na(text)) {
    qsp_abort(
      sprintf("`%s` must be a single string containing an expression.", arg),
      class = "qspforge_expression_error",
      component = component,
      component_id = component_id
    )
  }
  tryCatch(
    qsp_expr_parse(text),
    qspforge_expression_error = function(e) {
      qsp_abort(
        conditionMessage_first_line(e),
        class = "qspforge_expression_error",
        component = component,
        component_id = component_id
      )
    }
  )
  invisible(text)
}

# Assignment targets: an ID or amount(ID) (spec D-013).
qsp_parse_target <- function(target, component, component_id) {
  if (!is.character(target) || length(target) != 1L || is.na(target)) {
    qsp_abort(
      "`target` must be a single string.",
      class = "qspforge_validation_error",
      component = component,
      component_id = component_id
    )
  }
  id_pattern <- "[A-Za-z_][A-Za-z0-9_]*"
  if (grepl(paste0("^", id_pattern, "$"), target)) {
    return(list(id = target, amount = FALSE))
  }
  amount_pattern <- paste0("^amount\\((", id_pattern, ")\\)$")
  if (grepl(amount_pattern, target)) {
    return(list(id = sub(amount_pattern, "\\1", target), amount = TRUE))
  }
  qsp_abort(
    sprintf("Invalid target '%s': use an ID or amount(<species ID>).", target),
    class = "qspforge_validation_error",
    component = component,
    component_id = component_id
  )
}

#' @export
print.qsp_model <- function(x, ...) {
  qsp_check_dots_empty(...)
  cat("<qsp_model> ", x$name, "\n", sep = "")
  if (!is.null(x$description)) {
    cat("  ", x$description, "\n", sep = "")
  }
  cat("  time unit: ", x$time_unit, "\n", sep = "")
  counts <- qsp_component_counts(x)
  shown <- counts[counts > 0]
  if (length(shown) == 0L) {
    cat("  (no components)\n")
  } else {
    width <- max(nchar(names(shown)))
    for (nm in names(shown)) {
      ids <- if (nm %in% c("odes", "rules")) {
        names(x[[nm]])
      } else {
        sort(as.character(names(x[[nm]])), method = "radix")
      }
      cat(
        "  ",
        formatC(nm, width = -width),
        "  ",
        shown[[nm]],
        ": ",
        qsp_truncate_list(ids),
        "\n",
        sep = ""
      )
    }
  }
  invisible(x)
}

qsp_component_counts <- function(model) {
  vapply(
    qsp_component_collections,
    function(nm) length(model[[nm]]),
    integer(1)
  )
}

qsp_truncate_list <- function(x, max = 6L) {
  if (length(x) <= max) {
    return(paste(x, collapse = ", "))
  }
  paste0(paste(x[seq_len(max)], collapse = ", "), ", ... (", length(x), ")")
}

#' @export
summary.qsp_model <- function(object, ...) {
  qsp_check_dots_empty(...)
  structure(
    list(
      name = object$name,
      time_unit = object$time_unit,
      schema_version = object$schema_version,
      counts = qsp_component_counts(object)
    ),
    class = "summary.qsp_model"
  )
}

#' @export
print.summary.qsp_model <- function(x, ...) {
  qsp_check_dots_empty(...)
  cat(
    "Model: ",
    x$name,
    " (schema ",
    x$schema_version,
    ", time unit ",
    x$time_unit,
    ")\n",
    sep = ""
  )
  df <- data.frame(component = names(x$counts), n = unname(x$counts))
  print(df, row.names = FALSE)
  invisible(x)
}

#' @export
as.data.frame.qsp_model <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  ...
) {
  qsp_check_dots_empty(...)
  rows <- list()
  add_row <- function(
    component,
    id,
    label = NA_character_,
    value = NA_real_,
    unit = NA_character_,
    definition = NA_character_
  ) {
    rows[[length(rows) + 1L]] <<- data.frame(
      component = component,
      id = id,
      label = label %||% NA_character_,
      value = value,
      unit = unit,
      definition = definition
    )
  }
  for (id in names(x$compartments)) {
    c <- x$compartments[[id]]
    add_row("compartment", id, c$label, c$volume, c$unit)
  }
  for (id in names(x$species)) {
    s <- x$species[[id]]
    add_row(
      "species",
      id,
      s$label,
      s$initial,
      s$unit,
      paste0("in ", s$compartment, " (", s$initial_type, ")")
    )
  }
  for (id in names(x$states)) {
    s <- x$states[[id]]
    add_row("state", id, s$label, s$initial, s$unit)
  }
  for (id in names(x$parameters)) {
    p <- x$parameters[[id]]
    add_row("parameter", id, p$label, p$value, p$unit)
  }
  for (id in names(x$reactions)) {
    r <- x$reactions[[id]]
    rate <- if (is.null(r$rate)) {
      paste0("forward: ", r$forward_rate, "; reverse: ", r$reverse_rate)
    } else {
      r$rate
    }
    add_row(
      "reaction",
      id,
      r$label,
      definition = paste0(r$reaction, " ; ", rate)
    )
  }
  for (target in names(x$odes)) {
    add_row("ode", target, definition = x$odes[[target]]$rhs)
  }
  for (target in names(x$rules)) {
    r <- x$rules[[target]]
    add_row(paste0(r$type, " rule"), target, definition = r$expression)
  }
  for (id in names(x$events)) {
    e <- x$events[[id]]
    assigns <- paste(
      names(e$assignments),
      unlist(e$assignments),
      sep = " = ",
      collapse = "; "
    )
    add_row("event", id, definition = paste0("when ", e$trigger, ": ", assigns))
  }
  for (id in names(x$observables)) {
    o <- x$observables[[id]]
    add_row("observable", id, o$label, unit = o$unit, definition = o$expression)
  }
  if (length(rows) == 0L) {
    out <- data.frame(
      component = character(),
      id = character(),
      label = character(),
      value = numeric(),
      unit = character(),
      definition = character()
    )
  } else {
    out <- do.call(rbind, rows)
  }
  if (!is.null(row.names)) {
    rownames(out) <- row.names
  }
  out
}

qsp_check_dots_empty <- function(...) {
  if (...length() > 0L) {
    nms <- names(list(...))
    qsp_abort(
      sprintf(
        "Unused argument(s): %s.",
        paste(
          ifelse(is.null(nms) | nms == "", "<unnamed>", nms),
          collapse = ", "
        )
      )
    )
  }
  invisible(NULL)
}
