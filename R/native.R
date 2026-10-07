# Bridge to native routines. Native code reports qspforge errors by returning
# a list of class "qspforge_native_error" (src/native.h); this wrapper turns
# it into the corresponding R condition.

qsp_native <- function(routine, ...) {
  result <- .Call(routine, ...)
  if (inherits(result, "qspforge_native_error")) {
    qsp_abort(
      message = result$message,
      class = result$class,
      component = result$component,
      component_id = result$component_id,
      suggestion = result$suggestion
    )
  }
  result
}

# Version of the vendored SUNDIALS library, as reported by the library itself.
qsp_sundials_version <- function() {
  qsp_native(qspforge_sundials_version_)
}
