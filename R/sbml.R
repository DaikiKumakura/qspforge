# SBML import (spec 05 §5.3). libSBML does the XML parsing and conversion;
# the model is rebuilt with the public constructors so that imported models
# obey exactly the same rules as models built in code.

qsp_libsbml_version <- function() {
  qsp_native(qspforge_libsbml_version_)
}

# `defaults` (internal, used by the SBML Test Suite harness only):
# list(substance, volume, time, other) of unit strings for elements without
# units. The public read_model() never passes it, so missing units are
# errors (spec Q-03).
qsp_read_sbml <- function(path, defaults = NULL) {
  d <- qsp_native(qspforge_sbml_read_, path, defaults)
  label <- function(x) if (is.na(x) || !nzchar(x)) NULL else x
  model <- qsp_model(d$name, d$time_unit)

  rebuild <- function(what, expr) {
    tryCatch(expr, qspforge_error = function(e) {
      if (inherits(e, "qspforge_io_error")) stop(e)
      qsp_abort(
        sprintf("Cannot import SBML %s: %s", what, conditionMessage_first_line(e)),
        class = if (inherits(e, "qspforge_unit_error")) "qspforge_unit_error" else
          "qspforge_io_error",
        component = e$component,
        component_id = e$component_id,
        suggestion = e$suggestion
      )
    })
  }

  c <- d$compartments
  for (i in seq_along(c$id)) {
    model <- rebuild(paste0("compartment '", c$id[[i]], "'"),
      add_compartment(model, c$id[[i]], c$volume[[i]], c$unit[[i]],
                      label = label(c$label[[i]])))
  }
  s <- d$species
  for (i in seq_along(s$id)) {
    model <- rebuild(paste0("species '", s$id[[i]], "'"),
      add_species(model, s$id[[i]], s$compartment[[i]], s$initial[[i]],
                  s$unit[[i]], initial_type = s$initial_type[[i]],
                  label = label(s$label[[i]]), nonnegative = FALSE,
                  boundary = s$boundary[[i]]))
  }
  p <- d$parameters
  for (i in seq_along(p$id)) {
    model <- rebuild(paste0("parameter '", p$id[[i]], "'"),
      add_parameter(model, p$id[[i]], p$value[[i]], p$unit[[i]],
                    label = label(p$label[[i]])))
  }
  r <- d$reactions
  for (i in seq_along(r$id)) {
    model <- rebuild(paste0("reaction '", r$id[[i]], "'"),
      add_reaction(model, r$id[[i]], r$reaction[[i]], rate = r$rate[[i]],
                   rate_basis = "amount", label = label(r$label[[i]])))
  }
  o <- d$odes
  for (i in seq_along(o$target)) {
    model <- rebuild(paste0("rate rule '", o$target[[i]], "'"),
      add_ode(model, o$target[[i]], o$rhs[[i]],
              basis = if (nzchar(o$basis[[i]])) o$basis[[i]] else NULL))
  }
  u <- d$rules
  for (i in seq_along(u$type)) {
    model <- rebuild(paste0(u$type[[i]], " rule '", u$target[[i]], "'"),
      add_rule(model, u$type[[i]], u$target[[i]], u$expression[[i]]))
  }
  e <- d$events
  for (i in seq_along(e$id)) {
    model <- rebuild(paste0("event '", e$id[[i]], "'"),
      add_event(model, e$id[[i]], e$trigger[[i]], unlist(e$assignments[[i]]),
                delay = e$delay[[i]], priority = e$priority[[i]]))
    model$events[[e$id[[i]]]]$trigger_initial_value <- e$initial_value[[i]]
    model$events[[e$id[[i]]]]$persistent <- e$persistent[[i]]
    model$events[[e$id[[i]]]]$use_values_from_trigger_time <-
      e$use_values_from_trigger_time[[i]]
  }
  report <- as.data.frame(d$report, stringsAsFactors = FALSE)
  attr(model, "import_report") <- report
  model
}
