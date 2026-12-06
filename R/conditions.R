# Condition constructors (spec 02 §2.17).
#
# Every error raised by qspforge has class
#   c(<specific>, "qspforge_error", "error", "condition")
# and carries the fields `message`, `component`, `component_id` and
# `suggestion` (validation errors additionally carry `issues`).
# Package code must raise errors only through qsp_abort().

qsp_error_classes <- c(
  "qspforge_error",
  "qspforge_validation_error",
  "qspforge_unit_error",
  "qspforge_expression_error",
  "qspforge_solver_error",
  "qspforge_event_error",
  "qspforge_backend_error",
  "qspforge_io_error"
)

qsp_condition_class <- function(class) {
  if (
    !is.character(class) ||
      length(class) != 1L ||
      !class %in% qsp_error_classes
  ) {
    stop("internal error: unknown qspforge condition class", call. = FALSE)
  }
  if (identical(class, "qspforge_error")) {
    c("qspforge_error", "error", "condition")
  } else {
    c(class, "qspforge_error", "error", "condition")
  }
}

qsp_optional_string <- function(x) {
  if (is.null(x)) {
    return(NULL)
  }
  if (!is.character(x) || length(x) != 1L || is.na(x)) {
    stop(
      "internal error: condition fields must be single strings",
      call. = FALSE
    )
  }
  if (identical(x, "")) NULL else x
}

qsp_format_message <- function(message, component, component_id, suggestion) {
  lines <- message
  if (!is.null(component)) {
    target <- if (is.null(component_id)) {
      component
    } else {
      paste0(component, " '", component_id, "'")
    }
    lines <- c(lines, paste0("Component: ", target))
  }
  if (!is.null(suggestion)) {
    lines <- c(lines, paste0("Suggestion: ", suggestion))
  }
  paste(lines, collapse = "\n")
}

# Build (but do not signal) a qspforge error condition.
qsp_error <- function(
  class = "qspforge_error",
  message,
  component = NULL,
  component_id = NULL,
  suggestion = NULL,
  issues = NULL,
  call = NULL
) {
  if (!is.character(message) || length(message) != 1L || is.na(message)) {
    stop("internal error: message must be a single string", call. = FALSE)
  }
  component <- qsp_optional_string(component)
  component_id <- qsp_optional_string(component_id)
  suggestion <- qsp_optional_string(suggestion)
  if (!is.null(issues) && !identical(class, "qspforge_validation_error")) {
    stop(
      "internal error: issues are only allowed on validation errors",
      call. = FALSE
    )
  }
  structure(
    list(
      message = qsp_format_message(
        message,
        component,
        component_id,
        suggestion
      ),
      call = call,
      component = component,
      component_id = component_id,
      suggestion = suggestion,
      issues = issues
    ),
    class = qsp_condition_class(class)
  )
}

# Signal a qspforge error.
qsp_abort <- function(
  message,
  class = "qspforge_error",
  component = NULL,
  component_id = NULL,
  suggestion = NULL,
  issues = NULL,
  call = NULL
) {
  stop(qsp_error(
    class = class,
    message = message,
    component = component,
    component_id = component_id,
    suggestion = suggestion,
    issues = issues,
    call = call
  ))
}

# Signal a qspforge warning (class c("qspforge_warning", "warning",
# "condition")).
qsp_warn <- function(message, call = NULL) {
  if (!is.character(message) || length(message) != 1L || is.na(message)) {
    stop("internal error: message must be a single string", call. = FALSE)
  }
  warning(structure(
    list(message = message, call = call),
    class = c("qspforge_warning", "warning", "condition")
  ))
}
