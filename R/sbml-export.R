# SBML export (spec 05 §5.3.3): builds a flat description of a validated
# model for the native writer (src/exchange/sbml_write.cpp).

qsp_sbml_column <- function(rows, name, type) {
  if (length(rows) == 0L) {
    return(type)
  }
  unlist(lapply(rows, `[[`, name), use.names = FALSE) %||% type
}

qsp_sbml_export_spec <- function(model) {
  col <- qsp_sbml_column
  ids <- qsp_sorted_ids

  # Targets that make a component non-constant.
  assignment_targets <- names(model$rules)[vapply(
    model$rules,
    function(r) r$type %in% c("assignment", "algebraic"),
    NA
  )]
  event_targets <- unlist(
    lapply(model$events, function(e) {
      vapply(names(e$assignments),
             function(t) qsp_parse_target(t, "event", "")$id, "")
    }),
    use.names = FALSE
  )
  target_ids <- c(names(model$odes), assignment_targets, event_targets)

  # Species with an amount-basis ODE are written with
  # hasOnlySubstanceUnits = true (their symbol is the amount in SBML).
  hosu <- vapply(
    names(model$species),
    function(id) identical(model$odes[[id]]$basis, "amount"),
    NA
  )

  # Reacting species must share one amount unit: SBML has one extent unit
  # per model and qspforge does not write conversion factors.
  reacting <- character()
  for (rid in names(model$reactions)) {
    parsed <- qsp_parse_reaction(model$reactions[[rid]]$reaction, rid)
    reacting <- c(reacting, names(parsed$reactants), names(parsed$products))
  }
  reacting <- unique(reacting)
  extent <- ""
  if (length(reacting) > 0L) {
    extent <- qsp_species_amount_unit(model, reacting[[1]])
    for (sid in reacting[-1]) {
      u <- qsp_species_amount_unit(model, sid)
      if (!identical(qsp_unit_factor(u, extent), 1)) {
        qsp_abort(
          sprintf(
            "Species '%s' and '%s' take part in reactions but have different amount units ('%s' and '%s').",
            reacting[[1]], sid, extent, u
          ),
          class = "qspforge_io_error",
          suggestion = "SBML export needs one amount unit for all reacting species."
        )
      }
    }
  }

  compartments <- lapply(ids(model$compartments), function(id) {
    c <- model$compartments[[id]]
    list(id = id, volume = c$volume, unit = c$unit, label = c$label %||% "",
         constant = !id %in% target_ids)
  })
  species <- lapply(ids(model$species), function(id) {
    s <- model$species[[id]]
    list(id = id, compartment = s$compartment, initial = s$initial,
         amount_unit = qsp_species_amount_unit(model, id),
         initial_type = s$initial_type, boundary = s$boundary,
         label = s$label %||% "", hosu = unname(hosu[[id]]))
  })
  parameters <- c(
    lapply(ids(model$parameters), function(id) {
      p <- model$parameters[[id]]
      list(id = id, value = p$value, unit = p$unit, label = p$label %||% "",
           constant = !id %in% target_ids)
    }),
    lapply(ids(model$states), function(id) {
      s <- model$states[[id]]
      list(id = id, value = s$initial, unit = s$unit, label = s$label %||% "",
           constant = FALSE)
    }),
    lapply(ids(model$observables), function(id) {
      o <- model$observables[[id]]
      list(id = id, value = 0, unit = o$unit, label = o$label %||% "",
           constant = FALSE)
    })
  )

  reactions <- lapply(ids(model$reactions), function(rid) {
    r <- model$reactions[[rid]]
    parsed <- qsp_parse_reaction(r$reaction, rid)
    ref <- c(names(parsed$reactants), names(parsed$products))[[1]]
    rate <- if (parsed$reversible) {
      paste0("(", r$forward_rate, ") - (", r$reverse_rate, ")")
    } else {
      r$rate
    }
    if (identical(r$rate_basis, "concentration")) {
      rate <- paste0("(", rate, ") * ", model$species[[ref]]$compartment)
    }
    list(
      id = rid, rate = rate, reversible = parsed$reversible,
      label = r$label %||% "",
      reactants = list(species = names(parsed$reactants),
                       coefficient = unname(parsed$reactants)),
      products = list(species = names(parsed$products),
                      coefficient = unname(parsed$products))
    )
  })

  odes <- lapply(ids(model$odes), function(t) {
    list(target = t, rhs = model$odes[[t]]$rhs)
  })
  rules <- c(
    lapply(ids(model$rules), function(key) {
      rule <- model$rules[[key]]
      parsed <- qsp_parse_target(rule$target, "rule", rule$target)
      list(type = rule$type, target = parsed$id,
           target_amount = parsed$amount, expression = rule$expression)
    }),
    lapply(ids(model$observables), function(id) {
      list(type = "assignment", target = id, target_amount = FALSE,
           expression = model$observables[[id]]$expression)
    })
  )
  events <- lapply(ids(model$events), function(eid) {
    e <- model$events[[eid]]
    parsed <- lapply(names(e$assignments),
                     function(t) qsp_parse_target(t, "event", eid))
    list(
      id = eid, trigger = e$trigger, delay = e$delay, priority = e$priority,
      initial_value = e$trigger_initial_value, persistent = e$persistent,
      use_values_from_trigger_time = e$use_values_from_trigger_time,
      assignments = list(
        target = vapply(parsed, `[[`, "", "id"),
        target_amount = vapply(parsed, `[[`, TRUE, "amount"),
        expression = unname(unlist(e$assignments))
      )
    )
  })

  list(
    name = model$name,
    time_unit = model$time_unit,
    extent_unit = extent,
    compartments = list(
      id = col(compartments, "id", character()),
      volume = col(compartments, "volume", numeric()),
      unit = col(compartments, "unit", character()),
      label = col(compartments, "label", character()),
      constant = col(compartments, "constant", logical())
    ),
    species = list(
      id = col(species, "id", character()),
      compartment = col(species, "compartment", character()),
      initial = col(species, "initial", numeric()),
      amount_unit = col(species, "amount_unit", character()),
      initial_type = col(species, "initial_type", character()),
      boundary = col(species, "boundary", logical()),
      label = col(species, "label", character()),
      hosu = col(species, "hosu", logical())
    ),
    parameters = list(
      id = col(parameters, "id", character()),
      value = col(parameters, "value", numeric()),
      unit = col(parameters, "unit", character()),
      label = col(parameters, "label", character()),
      constant = col(parameters, "constant", logical())
    ),
    reactions = list(
      id = col(reactions, "id", character()),
      rate = col(reactions, "rate", character()),
      reversible = col(reactions, "reversible", logical()),
      label = col(reactions, "label", character()),
      reactants = lapply(reactions, `[[`, "reactants"),
      products = lapply(reactions, `[[`, "products")
    ),
    odes = list(
      target = col(odes, "target", character()),
      rhs = col(odes, "rhs", character())
    ),
    rules = list(
      type = col(rules, "type", character()),
      target = col(rules, "target", character()),
      target_amount = col(rules, "target_amount", logical()),
      expression = col(rules, "expression", character())
    ),
    events = list(
      id = col(events, "id", character()),
      trigger = col(events, "trigger", character()),
      delay = col(events, "delay", numeric()),
      priority = col(events, "priority", numeric()),
      initial_value = col(events, "initial_value", logical()),
      persistent = col(events, "persistent", logical()),
      use_values_from_trigger_time = col(
        events, "use_values_from_trigger_time", logical()
      ),
      assignments = lapply(events, `[[`, "assignments")
    )
  )
}

qsp_write_sbml <- function(model, path) {
  qsp_native(qspforge_sbml_write_, qsp_sbml_export_spec(model), path)
  invisible(path)
}
