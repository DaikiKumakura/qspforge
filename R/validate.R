# Model validation (spec 02 §2.16).
#
# Stage 1 checks the model structure (references between components,
# targets, multiple equations, event conflicts). If it passes, stage 2
# checks every expression natively (syntax, symbols, types, units) and
# stage 3 checks dependencies (rule and observable cycles, dynamic volumes,
# algebraic system structure). All issues of a stage are reported together.

#' Validate a model
#'
#' Checks identifiers, references, units, expressions, rules, events and the
#' algebraic system. [simulate()] always validates the model first (as will
#' `fit()` and `sensitivity()`, planned for a later milestone).
#'
#' @param model A `qsp_model`.
#'
#' @return The model, invisibly, if it is valid. Otherwise a
#'   `qspforge_validation_error` is raised whose `issues` field is a data
#'   frame with columns `class`, `component`, `component_id`, `message` and
#'   `suggestion` listing every problem found.
#' @export
#' @examples
#' model <- qsp_model("PK", time_unit = "h") |>
#'   add_compartment("central", volume = 3, unit = "L") |>
#'   add_species("Drug", "central", initial = 0, unit = "mg/L") |>
#'   add_parameter("CL", value = 5, unit = "L/h") |>
#'   add_ode("Drug", "-CL / central * Drug", basis = "concentration")
#' validate(model)
validate <- function(model) {
  UseMethod("validate")
}

#' @export
validate.default <- function(model) {
  qsp_check_model(model)
}

#' @export
validate.qsp_model <- function(model) {
  result <- qsp_validate_model(model)
  qsp_raise_issues(model, result$issues)
  invisible(model)
}

qsp_raise_issues <- function(model, issues) {
  if (nrow(issues) == 0L) {
    return(invisible(NULL))
  }
  lines <- sprintf(
    "- %s '%s': %s",
    issues$component,
    issues$component_id,
    vapply(strsplit(issues$message, "\n", fixed = TRUE), `[[`, "", 1)
  )
  first <- issues[1, ]
  qsp_abort(
    paste0(
      sprintf(
        "Model '%s' is invalid (%d issue%s):\n",
        model$name,
        nrow(issues),
        if (nrow(issues) == 1L) "" else "s"
      ),
      paste(lines, collapse = "\n")
    ),
    class = "qspforge_validation_error",
    component = first$component,
    component_id = first$component_id,
    suggestion = if (is.na(first$suggestion)) NULL else first$suggestion,
    issues = issues
  )
}

# Issue accumulator.
qsp_issue_list <- function() {
  env <- new.env(parent = emptyenv())
  env$rows <- list()
  env$add <- function(
    component,
    component_id,
    message,
    class = "qspforge_validation_error",
    suggestion = NA_character_
  ) {
    env$rows[[length(env$rows) + 1L]] <- data.frame(
      class = class,
      component = component,
      component_id = component_id,
      message = message,
      suggestion = if (is.null(suggestion)) NA_character_ else suggestion
    )
  }
  env$table <- function() {
    if (length(env$rows) == 0L) {
      return(data.frame(
        class = character(),
        component = character(),
        component_id = character(),
        message = character(),
        suggestion = character()
      ))
    }
    do.call(rbind, env$rows)
  }
  env$count <- function() length(env$rows)
  env
}

# Full validation. Returns list(issues, notes, table, checks).
qsp_validate_model <- function(model) {
  qsp_check_model(model)
  issues <- qsp_issue_list()
  notes <- character()

  qsp_validate_structure(model, issues)
  if (issues$count() > 0L) {
    return(list(
      issues = issues$table(),
      notes = notes,
      table = NULL,
      checks = NULL
    ))
  }

  table <- qsp_model_symbol_table(model)
  checks <- qsp_check_model_expressions(model, table, issues)
  if (issues$count() > 0L) {
    return(list(
      issues = issues$table(),
      notes = notes,
      table = table,
      checks = checks
    ))
  }

  qsp_validate_dependencies(model, checks, issues)
  notes <- c(
    qsp_validation_notes(model),
    unique(unlist(lapply(checks, `[[`, "unit_notes")))
  )
  list(issues = issues$table(), notes = notes, table = table, checks = checks)
}

# --- stage 1: structure ---------------------------------------------------------

qsp_validate_structure <- function(model, issues) {
  comp_ids <- names(model$compartments)
  species_ids <- names(model$species)

  for (id in species_ids) {
    comp <- model$species[[id]]$compartment
    if (!comp %in% comp_ids) {
      issues$add(
        "species",
        id,
        sprintf("Missing compartment '%s'.", comp),
        suggestion = "Add the compartment with add_compartment()."
      )
    }
  }

  for (rid in names(model$reactions)) {
    qsp_validate_reaction_structure(model, rid, issues)
  }

  for (target in names(model$odes)) {
    ode <- model$odes[[target]]
    owner <- qsp_find_id(model, target)
    if (is.null(owner)) {
      issues$add("ode", target, sprintf("Unknown ODE target '%s'.", target))
    } else if (!owner %in% c("species", "state", "parameter", "compartment")) {
      issues$add(
        "ode",
        target,
        sprintf("An ODE cannot target %s '%s'.", owner, target)
      )
    } else if (owner == "species" && is.null(ode$basis)) {
      issues$add(
        "ode",
        target,
        "An ODE for a species needs basis = \"concentration\" or \"amount\"."
      )
    } else if (owner != "species" && !is.null(ode$basis)) {
      issues$add(
        "ode",
        target,
        sprintf(
          "`basis` is only used for species; '%s' is a %s.",
          target,
          owner
        ),
        suggestion = "Remove `basis`."
      )
    }
  }

  for (key in names(model$rules)) {
    rule <- model$rules[[key]]
    parsed <- qsp_parse_target(rule$target, "rule", rule$target)
    owner <- qsp_find_id(model, parsed$id)
    if (is.null(owner)) {
      issues$add(
        "rule",
        rule$target,
        sprintf("Unknown rule target '%s'.", parsed$id)
      )
    } else if (!owner %in% c("species", "state", "parameter", "compartment")) {
      issues$add(
        "rule",
        rule$target,
        sprintf("A rule cannot target %s '%s'.", owner, parsed$id)
      )
    } else if (parsed$amount && owner != "species") {
      issues$add(
        "rule",
        rule$target,
        sprintf("amount() needs a species, but '%s' is a %s.", parsed$id, owner)
      )
    }
  }

  for (eid in names(model$events)) {
    for (target in names(model$events[[eid]]$assignments)) {
      parsed <- qsp_parse_target(target, "event", eid)
      owner <- qsp_find_id(model, parsed$id)
      if (is.null(owner)) {
        issues$add(
          "event",
          eid,
          sprintf("Unknown event assignment target '%s'.", parsed$id)
        )
      } else if (
        !owner %in% c("species", "state", "parameter", "compartment")
      ) {
        issues$add(
          "event",
          eid,
          sprintf("An event cannot assign %s '%s'.", owner, parsed$id)
        )
      } else if (parsed$amount && owner != "species") {
        issues$add(
          "event",
          eid,
          sprintf(
            "amount() needs a species, but '%s' is a %s.",
            parsed$id,
            owner
          )
        )
      } else {
        type <- qsp_rule_type(model, parsed$id)
        if (type %in% c("assignment", "algebraic")) {
          issues$add(
            "event",
            eid,
            sprintf(
              "Event assigns '%s', which is determined by an %s rule.",
              parsed$id,
              type
            )
          )
        }
      }
    }
  }

  qsp_validate_equation_counts(model, issues)
  qsp_validate_event_conflicts(model, issues)
  invisible(NULL)
}

qsp_validate_reaction_structure <- function(model, rid, issues) {
  r <- model$reactions[[rid]]
  parsed <- qsp_parse_reaction(r$reaction, rid)
  participants <- unique(c(names(parsed$reactants), names(parsed$products)))
  all_species <- TRUE
  for (p in participants) {
    if (!p %in% names(model$species)) {
      all_species <- FALSE
      owner <- qsp_find_id(model, p)
      issues$add(
        "reaction",
        rid,
        if (is.null(owner)) {
          sprintf("Unknown species '%s' in reaction.", p)
        } else {
          sprintf(
            "'%s' is a %s; only species can take part in reactions.",
            p,
            owner
          )
        }
      )
    } else if (
      !model$species[[p]]$compartment %in%
        names(model$compartments)
    ) {
      all_species <- FALSE
    }
  }
  if (!all_species) {
    return(invisible(NULL))
  }
  compartments <- unique(vapply(
    participants,
    function(p) model$species[[p]]$compartment,
    character(1)
  ))
  if (identical(r$rate_basis, "concentration") && length(compartments) > 1L) {
    issues$add(
      "reaction",
      rid,
      sprintf(
        "Participants are in different compartments (%s); a concentration-based rate is not defined.",
        paste(compartments, collapse = ", ")
      ),
      suggestion = "Use rate_basis = \"amount\" with a rate in amount/time."
    )
  }
  dims <- vapply(
    participants,
    function(p) {
      paste(
        qsp_unit_info(qsp_species_amount_unit(model, p))$dimensions,
        collapse = ","
      )
    },
    character(1)
  )
  if (length(unique(dims)) > 1L) {
    issues$add(
      "reaction",
      rid,
      "Participants have amounts of different kinds (mass, substance or item); no molecular-weight conversion is made.",
      class = "qspforge_unit_error"
    )
  }
  invisible(NULL)
}

# Variables changed by reactions: non-boundary species with net
# stoichiometry != 0 in at least one reaction.
qsp_reaction_changed_species <- function(model) {
  out <- character()
  for (rid in names(model$reactions)) {
    parsed <- qsp_parse_reaction(model$reactions[[rid]]$reaction, rid)
    sp <- unique(c(names(parsed$reactants), names(parsed$products)))
    for (s in sp) {
      net <- (parsed$products[s] %|na|% 0) - (parsed$reactants[s] %|na|% 0)
      boundary <- isTRUE(model$species[[s]]$boundary)
      if (net != 0 && !boundary) out <- c(out, s)
    }
  }
  unique(out)
}

`%|na|%` <- function(x, y) {
  x <- unname(x)
  if (length(x) == 0L || is.na(x)) y else x
}

qsp_validate_equation_counts <- function(model, issues) {
  sources <- list()
  add_source <- function(id, what) {
    sources[[id]] <<- c(sources[[id]], what)
  }
  for (target in names(model$odes)) {
    add_source(target, "ODE")
  }
  for (s in qsp_reaction_changed_species(model)) {
    add_source(s, "reactions")
  }
  for (key in names(model$rules)) {
    type <- model$rules[[key]]$type
    if (type %in% c("assignment", "algebraic")) {
      add_source(key, paste(type, "rule"))
    }
  }
  for (id in names(sources)) {
    if (length(sources[[id]]) > 1L) {
      issues$add(
        qsp_find_id(model, id) %||% "model",
        id,
        sprintf(
          "Multiple equations for '%s': %s.",
          id,
          paste(sources[[id]], collapse = " and ")
        ),
        suggestion = "Each variable may be determined by only one of: an ODE, reactions, an assignment rule or an algebraic rule."
      )
    }
  }
}

qsp_validate_event_conflicts <- function(model, issues) {
  ids <- names(model$events)
  if (length(ids) < 2L) {
    return(invisible(NULL))
  }
  targets <- lapply(ids, function(e) {
    vapply(
      names(model$events[[e]]$assignments),
      function(t) qsp_parse_target(t, "event", e)$id,
      character(1)
    )
  })
  for (i in seq_len(length(ids) - 1L)) {
    for (j in seq(i + 1L, length(ids))) {
      same_priority <- model$events[[ids[i]]]$priority ==
        model$events[[ids[j]]]$priority
      shared <- intersect(targets[[i]], targets[[j]])
      if (same_priority && length(shared) > 0L) {
        issues$add(
          "event",
          ids[j],
          sprintf(
            "Events '%s' and '%s' have the same priority and both assign '%s'; their order would be undefined.",
            ids[i],
            ids[j],
            shared[1]
          ),
          suggestion = "Give the events different priorities."
        )
      }
    }
  }
}

# --- stage 2: expressions ---------------------------------------------------------

qsp_model_symbol_table <- function(model) {
  names <- character()
  kinds <- character()
  units <- character()
  amount_units <- character()
  add <- function(id, kind, unit, amount_unit = NA_character_) {
    names <<- c(names, id)
    kinds <<- c(kinds, kind)
    units <<- c(units, unit)
    amount_units <<- c(amount_units, amount_unit)
  }
  for (id in names(model$compartments)) {
    add(id, "compartment", model$compartments[[id]]$unit)
  }
  for (id in names(model$species)) {
    add(
      id,
      "species",
      qsp_species_concentration_unit(model, id),
      qsp_species_amount_unit(model, id)
    )
  }
  for (id in names(model$states)) {
    add(id, "state", model$states[[id]]$unit)
  }
  for (id in names(model$parameters)) {
    add(id, "parameter", model$parameters[[id]]$unit)
  }
  for (id in names(model$observables)) {
    add(id, "observable", model$observables[[id]]$unit)
  }
  table <- qsp_symbol_table(names, kinds, units, amount_units)
  table$lenient <- identical(model$metadata$unit_check, "report")
  table
}

# Unit a variable (ID or amount(ID)) has as an assignment target.
qsp_target_unit <- function(model, target) {
  parsed <- qsp_parse_target(target, "rule", target)
  id <- parsed$id
  if (id %in% names(model$species)) {
    if (parsed$amount) {
      qsp_species_amount_unit(model, id)
    } else {
      qsp_species_concentration_unit(model, id)
    }
  } else if (id %in% names(model$states)) {
    model$states[[id]]$unit
  } else if (id %in% names(model$parameters)) {
    model$parameters[[id]]$unit
  } else {
    model$compartments[[id]]$unit
  }
}

qsp_per_time <- function(unit, time_unit) {
  qsp_unit_combine(unit, "/", time_unit)$display
}

# Expected unit of a reaction rate.
qsp_reaction_rate_unit <- function(model, rid) {
  r <- model$reactions[[rid]]
  parsed <- qsp_parse_reaction(r$reaction, rid)
  ref <- c(names(parsed$reactants), names(parsed$products))[[1]]
  amount <- qsp_species_amount_unit(model, ref)
  if (identical(r$rate_basis, "amount")) {
    return(qsp_per_time(amount, model$time_unit))
  }
  volume <- model$compartments[[model$species[[ref]]$compartment]]$unit
  qsp_per_time(qsp_unit_combine(amount, "/", volume)$display, model$time_unit)
}

# Builds one check item per model expression and runs them natively.
qsp_check_model_expressions <- function(model, table, issues) {
  items <- list()
  add_item <- function(
    component,
    component_id,
    field,
    text,
    expected = NA,
    allow_obs = FALSE,
    boolean = FALSE,
    what
  ) {
    items[[length(items) + 1L]] <<- list(
      component = component,
      component_id = component_id,
      field = field,
      text = text,
      expected = expected,
      allow_obs = allow_obs,
      boolean = boolean,
      what = what
    )
  }
  for (rid in names(model$reactions)) {
    r <- model$reactions[[rid]]
    unit <- qsp_reaction_rate_unit(model, rid)
    for (field in c("rate", "forward_rate", "reverse_rate")) {
      if (!is.null(r[[field]])) {
        add_item(
          "reaction",
          rid,
          field,
          r[[field]],
          expected = unit,
          what = sprintf("the %s of reaction '%s'", sub("_", " ", field), rid)
        )
      }
    }
  }
  for (target in names(model$odes)) {
    ode <- model$odes[[target]]
    base <- if (identical(ode$basis, "amount")) {
      qsp_species_amount_unit(model, target)
    } else {
      qsp_target_unit(model, target)
    }
    add_item(
      "ode",
      target,
      "rhs",
      ode$rhs,
      expected = qsp_per_time(base, model$time_unit),
      what = sprintf("the right-hand side of d(%s)/dt", target)
    )
  }
  for (key in names(model$rules)) {
    rule <- model$rules[[key]]
    if (rule$type == "algebraic") {
      add_item(
        "rule",
        rule$target,
        "expression",
        rule$expression,
        what = sprintf("the algebraic rule for '%s'", rule$target)
      )
    } else {
      add_item(
        "rule",
        rule$target,
        "expression",
        rule$expression,
        expected = qsp_target_unit(model, rule$target),
        what = sprintf("the %s rule for '%s'", rule$type, rule$target)
      )
    }
  }
  for (eid in names(model$events)) {
    e <- model$events[[eid]]
    add_item(
      "event",
      eid,
      "trigger",
      e$trigger,
      boolean = TRUE,
      what = sprintf("the trigger of event '%s'", eid)
    )
    for (target in names(e$assignments)) {
      add_item(
        "event",
        eid,
        paste0("assignment:", target),
        e$assignments[[target]],
        expected = qsp_target_unit(model, target),
        what = sprintf("the assignment to '%s' in event '%s'", target, eid)
      )
    }
  }
  for (oid in names(model$observables)) {
    o <- model$observables[[oid]]
    add_item(
      "observable",
      oid,
      "expression",
      o$expression,
      expected = o$unit,
      allow_obs = TRUE,
      what = sprintf("observable '%s'", oid)
    )
  }
  if (length(items) == 0L) {
    return(list())
  }

  res <- qsp_native(
    qspforge_check_expressions_,
    table,
    model$time_unit,
    list(
      text = vapply(items, `[[`, "", "text"),
      expected = vapply(items, function(i) as.character(i$expected), ""),
      allow_observables = vapply(items, `[[`, TRUE, "allow_obs"),
      boolean = vapply(items, `[[`, TRUE, "boolean"),
      what = vapply(items, `[[`, "", "what")
    )
  )
  for (i in seq_along(items)) {
    items[[i]]$ok <- res$ok[[i]]
    items[[i]]$symbols <- res$symbols[[i]]
    items[[i]]$conversions <- res$conversions[[i]]
    items[[i]]$unit <- res$unit[[i]]
    items[[i]]$unit_notes <- res$notes[[i]]
    if (!res$ok[[i]]) {
      issues$add(
        items[[i]]$component,
        items[[i]]$component_id,
        res$message[[i]],
        class = res$class[[i]],
        suggestion = res$suggestion[[i]]
      )
    }
  }
  items
}

# --- stage 3: dependencies ---------------------------------------------------------

# Variables an expression depends on: amount(X) -> X; a species
# concentration X -> X and its compartment (concentration = amount/volume).
qsp_expression_dependencies <- function(model, symbols) {
  out <- character()
  for (s in symbols) {
    if (startsWith(s, "amount(")) {
      out <- c(out, sub("^amount\\((.*)\\)$", "\\1", s))
    } else {
      out <- c(out, s)
      if (s %in% names(model$species)) {
        out <- c(out, model$species[[s]]$compartment)
      }
    }
  }
  unique(out)
}

# Returns the first cycle (character vector of nodes) in a dependency graph
# given as a named list node -> dependencies, or NULL.
qsp_find_cycle <- function(graph) {
  if (length(graph) == 0L) {
    return(NULL)
  }
  state <- stats::setNames(integer(length(graph)), names(graph))
  path <- character()
  found <- NULL
  visit <- function(node) {
    if (!is.null(found)) {
      return(invisible(NULL))
    }
    state[[node]] <<- 1L
    path <<- c(path, node)
    for (dep in graph[[node]]) {
      if (!dep %in% names(graph)) {
        next
      }
      if (state[[dep]] == 1L) {
        found <<- c(path[seq(match(dep, path), length(path))], dep)
        return(invisible(NULL))
      }
      if (state[[dep]] == 0L) {
        visit(dep)
      }
      if (!is.null(found)) return(invisible(NULL))
    }
    path <<- path[-length(path)]
    state[[node]] <<- 2L
  }
  for (node in sort(names(graph), method = "radix")) {
    if (state[[node]] == 0L) {
      visit(node)
    }
    if (!is.null(found)) break
  }
  found
}

qsp_validate_dependencies <- function(model, checks, issues) {
  deps_of <- function(component, id) {
    for (item in checks) {
      if (
        item$component == component &&
          item$component_id == id &&
          item$field == "expression"
      ) {
        return(qsp_expression_dependencies(model, item$symbols))
      }
    }
    character()
  }

  # Assignment and initial rules are evaluated together at time 0
  # (topological order), so cycles through either kind are errors.
  rule_graph <- list()
  for (key in names(model$rules)) {
    rule <- model$rules[[key]]
    if (rule$type %in% c("assignment", "initial")) {
      rule_graph[[key]] <- deps_of("rule", rule$target)
    }
  }
  cycle <- qsp_find_cycle(rule_graph)
  if (!is.null(cycle)) {
    issues$add(
      "rule",
      model$rules[[cycle[1]]]$target,
      sprintf("Circular rule dependency: %s.", paste(cycle, collapse = " -> ")),
      suggestion = "Rules must not depend on themselves directly or indirectly."
    )
  }

  obs_graph <- list()
  for (oid in names(model$observables)) {
    obs_graph[[oid]] <- deps_of("observable", oid)
  }
  cycle <- qsp_find_cycle(obs_graph)
  if (!is.null(cycle)) {
    issues$add(
      "observable",
      cycle[1],
      sprintf(
        "Circular observable dependency: %s.",
        paste(cycle, collapse = " -> ")
      )
    )
  }

  qsp_validate_dynamic_volumes(model, rule_graph, issues)
  qsp_validate_algebraic_system(model, checks, rule_graph, issues)
  invisible(NULL)
}

# Transitive dependencies of `start` through assignment-rule targets.
qsp_transitive_deps <- function(start, rule_graph, model) {
  seen <- character()
  todo <- start
  while (length(todo) > 0L) {
    node <- todo[[1]]
    todo <- todo[-1]
    if (node %in% seen) {
      next
    }
    seen <- c(seen, node)
    rule <- model$rules[[node]]
    if (!is.null(rule) && rule$type == "assignment") {
      todo <- c(todo, rule_graph[[node]])
    }
  }
  seen
}

# A compartment whose volume is an assignment rule must not depend on a
# species in it that has a concentration-basis ODE (dV/dt would depend on
# dC/dt, which depends on dV/dt).
qsp_validate_dynamic_volumes <- function(model, rule_graph, issues) {
  for (cid in names(model$compartments)) {
    rule <- model$rules[[cid]]
    if (is.null(rule) || rule$type != "assignment") {
      next
    }
    deps <- qsp_transitive_deps(rule_graph[[cid]], rule_graph, model)
    for (sid in names(model$odes)) {
      ode <- model$odes[[sid]]
      if (
        identical(ode$basis, "concentration") &&
          identical(model$species[[sid]]$compartment, cid) &&
          sid %in% deps
      ) {
        issues$add(
          "compartment",
          cid,
          sprintf(
            "The volume of '%s' depends on species '%s', whose concentration-basis ODE needs d(%s)/dt: the equations form a loop.",
            cid,
            sid,
            cid
          ),
          suggestion = "Use basis = \"amount\" for the species ODE, or define the volume with an ODE."
        )
      }
    }
  }
}

# Structural check of the algebraic system: there must be a perfect matching
# between algebraic rules and algebraic variables, where a rule can
# determine a variable it depends on (directly or through assignment rules).
qsp_validate_algebraic_system <- function(model, checks, rule_graph, issues) {
  alg <- Filter(
    function(k) model$rules[[k]]$type == "algebraic",
    names(model$rules)
  )
  if (length(alg) == 0L) {
    return(invisible(NULL))
  }
  deps <- lapply(alg, function(k) {
    item <- Filter(
      function(i) {
        i$component == "rule" &&
          i$component_id == model$rules[[k]]$target
      },
      checks
    )[[1]]
    direct <- qsp_expression_dependencies(model, item$symbols)
    qsp_transitive_deps(direct, rule_graph, model)
  })
  names(deps) <- alg
  for (k in alg) {
    if (!k %in% deps[[k]]) {
      issues$add(
        "rule",
        k,
        sprintf("The algebraic rule for '%s' does not depend on '%s'.", k, k),
        suggestion = "An algebraic rule must involve the variable it determines."
      )
    }
  }
  # Maximum bipartite matching (augmenting paths).
  match_var <- stats::setNames(rep(NA_character_, length(alg)), alg)
  try_assign <- function(rule, visited) {
    for (v in intersect(deps[[rule]], alg)) {
      if (v %in% visited) {
        next
      }
      visited <- c(visited, v)
      if (is.na(match_var[[v]])) {
        match_var[[v]] <<- rule
        return(list(ok = TRUE, visited = visited))
      }
      res <- try_assign(match_var[[v]], visited)
      visited <- res$visited
      if (res$ok) {
        match_var[[v]] <<- rule
        return(list(ok = TRUE, visited = visited))
      }
    }
    list(ok = FALSE, visited = visited)
  }
  matched <- 0L
  for (rule in alg) {
    if (try_assign(rule, character())$ok) matched <- matched + 1L
  }
  if (matched < length(alg)) {
    issues$add(
      "model",
      model$name,
      sprintf(
        "The algebraic system is structurally singular: %d algebraic rule(s) cannot determine %d algebraic variable(s).",
        length(alg),
        length(alg)
      ),
      suggestion = "Each algebraic rule must depend on a different algebraic variable."
    )
  }
  invisible(NULL)
}

qsp_validation_notes <- function(model) {
  notes <- character()
  for (key in names(model$rules)) {
    rule <- model$rules[[key]]
    if (rule$type == "assignment") {
      notes <- c(
        notes,
        sprintf(
          "The declared value of '%s' is not used: it is determined by an assignment rule.",
          key
        )
      )
    } else if (rule$type == "algebraic") {
      notes <- c(
        notes,
        sprintf(
          "The declared value of '%s' is used as the initial guess for the algebraic rule.",
          key
        )
      )
    }
  }
  notes
}
