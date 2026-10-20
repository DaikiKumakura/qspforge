# Deterministic and stochastic simulation (spec 03).

#' @importFrom stats simulate
#' @export
stats::simulate

#' Simulate a model
#'
#' Runs a simulation of a [qsp_model()]. The model is validated first. All
#' times are in the model's time unit; integration always starts at time 0.
#'
#' @param object A `qsp_model`.
#' @param nsim `NULL`, or `1` with a stochastic solver. Several stochastic
#'   realisations are obtained with different `seed` values (population
#'   simulation is planned for a later milestone).
#' @param seed Random seed (integer between 0 and 2^31 - 1), recorded in the
#'   provenance. Stochastic solvers use the counter-based random stream
#'   `(seed, subject 1)`; deterministic solvers use no random numbers.
#' @param times Output times: increasing, non-negative, no duplicates.
#' @param end,step Alternative to `times`: `times = seq(0, end, by = step)`.
#' @param dose `NULL`, a [dose()] object or a list of them.
#' @param variant `NULL`, a [variant()] object or a list of them (applied
#'   left to right).
#' @param outputs Output names: species IDs (concentration),
#'   `amount(<species>)`, state, parameter, compartment or observable IDs.
#'   `NULL` gives all species, states and observables.
#' @param solver `"auto"` (CVODE BDF, or IDA if the model has algebraic
#'   rules), `"cvode_bdf"`, `"cvode_adams"`, `"ida"`, or a stochastic solver:
#'   `"ssa"` (Gillespie direct method), `"tau_explicit"` or `"tau_implicit"`
#'   (tau-leaping). Stochastic solvers need a model without ODEs and
#'   algebraic rules whose reacting species are counted in `item`.
#' @param rtol,atol Relative and absolute tolerances (deterministic solvers
#'   only).
#' @param cores Number of cores for multi-run simulations; recorded but
#'   without effect for a single run.
#' @param backend Simulation engine; only `"qspforge"` is available in this
#'   version.
#' @param ... Not used; any other argument is an error.
#'
#' @return A `qsp_result`.
#' @export
#' @examples
#' model <- qsp_model("PK model", time_unit = "h") |>
#'   add_compartment("central", volume = 3, unit = "L") |>
#'   add_species("Drug", compartment = "central", initial = 0, unit = "mg/L") |>
#'   add_parameter("CL", value = 5, unit = "L/h") |>
#'   add_ode(target = "Drug", rhs = "-CL / central * Drug",
#'           basis = "concentration")
#' regimen <- dose(target = "Drug", amount = 100, unit = "mg",
#'                 time = 0, interval = 24, n = 7)
#' result <- simulate(model, dose = regimen, end = 168, step = 0.1)
#' head(as.data.frame(result))
simulate.qsp_model <- function(
  object,
  nsim = NULL,
  seed = 1,
  times = NULL,
  end = NULL,
  step = NULL,
  dose = NULL,
  variant = NULL,
  outputs = NULL,
  solver = "auto",
  rtol = 1e-8,
  atol = 1e-10,
  cores = 1,
  backend = "qspforge",
  ...
) {
  call <- match.call()
  qsp_check_dots_empty(...)
  model <- object
  qsp_check_choice(
    solver,
    "solver",
    c("auto", "cvode_bdf", "cvode_adams", "ida", "ssa", "tau_explicit",
      "tau_implicit")
  )
  stochastic <- solver %in% qsp_stochastic_solvers
  if (!is.null(nsim)) {
    if (!stochastic) {
      qsp_abort("`nsim` is only used with stochastic solvers.")
    }
    if (!identical(as.double(nsim), 1)) {
      qsp_abort(
        "`nsim` must be NULL or 1.",
        suggestion = "Run simulate() with different seeds for several realisations."
      )
    }
  }
  qsp_check_choice(backend, "backend", c("qspforge", "rxode2", "mrgsolve"))
  if (backend != "qspforge") {
    qsp_abort(
      sprintf("Backend \"%s\" is not available in this version of qspforge.",
              backend),
      class = "qspforge_backend_error"
    )
  }
  times <- qsp_resolve_times(times, end, step)
  qsp_check_number(rtol, "rtol", lower = 0, lower_inclusive = FALSE,
                   upper = 1, upper_inclusive = FALSE)
  qsp_check_number(atol, "atol", lower = 0, lower_inclusive = FALSE)
  qsp_check_seed(seed)
  qsp_check_number(cores, "cores", lower = 1)
  if (cores != floor(cores)) qsp_abort("`cores` must be a whole number.")

  run <- qsp_prepare_run(model, dose, variant, outputs)
  if (stochastic) {
    qsp_check_stochastic_model(model, run$doses)
    solver_used <- solver
    native <- qsp_native(
      qspforge_simulate_stochastic_,
      run$spec,
      list(
        method = solver,
        seed = as.double(seed),
        subject = 1,
        times = as.double(times),
        optimize = TRUE
      )
    )
  } else {
    solver_used <- qsp_select_solver(model, solver)
    native <- qsp_native(
      qspforge_simulate_,
      run$spec,
      list(
        solver = solver_used,
        rtol = as.double(rtol),
        atol = as.double(atol),
        times = as.double(times),
        optimize = TRUE
      )
    )
  }
  qsp_new_result(
    model = model,
    run = run,
    native = native,
    times = times,
    settings = list(
      solver = solver_used,
      rtol = if (stochastic) NA_real_ else as.double(rtol),
      atol = if (stochastic) NA_real_ else as.double(atol),
      seed = as.double(seed),
      cores = as.double(cores),
      backend = backend
    ),
    call = call
  )
}

qsp_stochastic_solvers <- c("ssa", "tau_explicit", "tau_implicit")

# Model requirements of the stochastic solvers (spec 03 §3.12.1). Initial
# and dose amounts are checked for whole numbers natively, after rules and
# unit conversion.
qsp_check_stochastic_model <- function(model, doses) {
  fail <- function(component, id, message, suggestion = NULL) {
    qsp_abort(message, class = "qspforge_validation_error",
              component = component, component_id = id,
              suggestion = suggestion)
  }
  if (length(model$odes) > 0L) {
    fail("ode", names(model$odes)[1],
         "Stochastic solvers cannot be used with models that have ODEs.",
         "Write the dynamics as reactions, or use a deterministic solver.")
  }
  for (key in names(model$rules)) {
    if (model$rules[[key]]$type == "algebraic") {
      fail("rule", key,
           "Stochastic solvers cannot be used with algebraic rules.")
    }
  }
  reacting <- character()
  for (rid in names(model$reactions)) {
    parsed <- qsp_parse_reaction(model$reactions[[rid]]$reaction, rid)
    coefs <- c(parsed$reactants, parsed$products)
    if (any(coefs != floor(coefs))) {
      fail("reaction", rid,
           "Stochastic solvers need whole-number stoichiometric coefficients.")
    }
    reacting <- c(reacting, names(coefs))
  }
  for (id in unique(reacting)) {
    unit <- qsp_species_amount_unit(model, id)
    info <- qsp_unit_info(unit)
    counted <- identical(unname(info$dimensions),
                         c(0L, 0L, 1L, 0L, 0L)) && info$scale == 1
    if (!counted) {
      fail("species", id,
           sprintf("Species '%s' takes part in reactions but its amount unit '%s' is not 'item'.",
                   id, unit),
           "Stochastic solvers count molecules: give reacting species in item or item/<volume>.")
    }
  }
  for (d in doses) {
    if (identical(d$type, "infusion")) {
      fail("dose", d$target,
           "Stochastic solvers support bolus doses only.")
    }
  }
  invisible(TRUE)
}

qsp_resolve_times <- function(times, end, step) {
  if (!is.null(times) && (!is.null(end) || !is.null(step))) {
    qsp_abort("Give either `times` or `end` and `step`, not both.")
  }
  if (is.null(times)) {
    if (is.null(end) && is.null(step)) {
      qsp_abort("Give output times with `times`, or with `end` and `step`.")
    }
    if (is.null(end) || is.null(step)) {
      qsp_abort("`end` and `step` must be given together.")
    }
    qsp_check_number(end, "end", lower = 0, lower_inclusive = FALSE)
    qsp_check_number(step, "step", lower = 0, lower_inclusive = FALSE)
    return(seq(0, end, by = step))
  }
  if (!is.numeric(times) || length(times) == 0L || anyNA(times) ||
        any(!is.finite(times))) {
    qsp_abort("`times` must be a non-empty vector of finite numbers.")
  }
  if (any(times < 0)) {
    qsp_abort("`times` must be >= 0; integration always starts at time 0.")
  }
  if (anyDuplicated(times)) {
    qsp_abort("`times` must not contain duplicates.")
  }
  if (is.unsorted(times, strictly = TRUE)) {
    qsp_abort("`times` must be increasing.",
              suggestion = "Sort the times; they are not reordered automatically.")
  }
  as.double(times)
}

qsp_check_seed <- function(seed) {
  qsp_check_number(seed, "seed", lower = 0, upper = 2^31 - 1)
  if (seed != floor(seed)) qsp_abort("`seed` must be a whole number.")
  invisible(seed)
}

qsp_select_solver <- function(model, solver) {
  has_algebraic <- any(vapply(model$rules, function(r) r$type == "algebraic",
                              logical(1)))
  if (solver == "auto") {
    return(if (has_algebraic) "ida" else "cvode_bdf")
  }
  if (has_algebraic && solver != "ida") {
    qsp_abort(
      sprintf("The model has algebraic rules; solver \"%s\" cannot be used.",
              solver),
      class = "qspforge_solver_error",
      suggestion = "Use solver = \"ida\" or \"auto\"."
    )
  }
  solver
}

# Validates the model, doses, variants and outputs and builds the native
# model description.
qsp_prepare_run <- function(model, dose, variant, outputs) {
  qsp_check_model(model)
  validation <- qsp_validate_model(model)
  qsp_raise_issues(model, validation$issues)
  doses <- qsp_as_dose_list(dose)
  variants <- qsp_as_variant_list(variant)
  qsp_check_doses(model, doses)
  qsp_check_variants(model, variants)
  merged <- qsp_merge_variants(variants)
  outputs <- qsp_resolve_outputs(model, outputs)
  list(
    spec = qsp_compile_spec(model, validation$table, merged, doses,
                            outputs$names),
    outputs = outputs,
    doses = doses,
    variants = variants,
    validation = validation
  )
}

qsp_sorted_ids <- function(x) sort(as.character(names(x)), method = "radix")

qsp_resolve_outputs <- function(model, outputs) {
  if (is.null(outputs)) {
    outputs <- c(qsp_sorted_ids(model$species), qsp_sorted_ids(model$states),
                 qsp_sorted_ids(model$observables))
    if (length(outputs) == 0L) {
      qsp_abort("The model has no species, states or observables to output.",
                suggestion = "Give `outputs` explicitly.")
    }
  }
  if (!is.character(outputs) || length(outputs) == 0L || anyNA(outputs)) {
    qsp_abort("`outputs` must be a non-empty character vector.")
  }
  if (anyDuplicated(outputs)) {
    qsp_abort(sprintf("`outputs` contains '%s' more than once.",
                      outputs[anyDuplicated(outputs)]))
  }
  units <- vapply(outputs, function(o) {
    amount_pattern <- "^amount\\(([A-Za-z_][A-Za-z0-9_]*)\\)$"
    if (grepl(amount_pattern, o)) {
      id <- sub(amount_pattern, "\\1", o)
      if (!id %in% names(model$species)) {
        qsp_abort(sprintf("Unknown output '%s': '%s' is not a species.", o, id))
      }
      return(qsp_species_amount_unit(model, id))
    }
    owner <- qsp_find_id(model, o)
    if (is.null(owner) || owner %in% c("reaction", "event")) {
      qsp_abort(sprintf("Unknown output '%s'.", o),
                suggestion = "Outputs are species, amount(<species>), states, parameters, compartments or observables.")
    }
    switch(
      owner,
      species = qsp_species_concentration_unit(model, o),
      state = model$states[[o]]$unit,
      parameter = model$parameters[[o]]$unit,
      compartment = model$compartments[[o]]$unit,
      observable = model$observables[[o]]$unit
    )
  }, character(1), USE.NAMES = FALSE)
  list(names = outputs, units = stats::setNames(units, outputs))
}

# Columnar table helper: list of equal-length vectors.
qsp_columns <- function(rows, columns) {
  out <- lapply(columns, function(col) {
    proto <- col$type
    if (length(rows) == 0L) {
      return(proto)
    }
    vals <- lapply(rows, `[[`, col$name)
    unlist(vals, use.names = FALSE) %||% proto
  })
  names(out) <- vapply(columns, `[[`, "", "name")
  out
}

qsp_col <- function(name, type) list(name = name, type = type)

qsp_compile_spec <- function(model, table, merged, doses, outputs) {
  value_or <- function(vals, id, default) {
    if (id %in% names(vals)) vals[[id]] else default
  }

  compartments <- lapply(qsp_sorted_ids(model$compartments), function(id) {
    list(id = id,
         volume = value_or(merged$compartments, id,
                           model$compartments[[id]]$volume))
  })
  species <- lapply(qsp_sorted_ids(model$species), function(id) {
    s <- model$species[[id]]
    list(id = id, compartment = s$compartment,
         initial = value_or(merged$initials, id, s$initial),
         initial_is_amount = identical(s$initial_type, "amount"),
         nonnegative = s$nonnegative, boundary = s$boundary)
  })
  states <- lapply(qsp_sorted_ids(model$states), function(id) {
    s <- model$states[[id]]
    list(id = id, initial = value_or(merged$initials, id, s$initial),
         nonnegative = s$nonnegative)
  })
  parameters <- lapply(qsp_sorted_ids(model$parameters), function(id) {
    list(id = id,
         value = value_or(merged$parameters, id, model$parameters[[id]]$value))
  })
  odes <- lapply(qsp_sorted_ids(model$odes), function(target) {
    ode <- model$odes[[target]]
    base <- if (identical(ode$basis, "amount")) {
      qsp_species_amount_unit(model, target)
    } else {
      qsp_target_unit(model, target)
    }
    list(target = target, kind = qsp_find_id(model, target),
         basis = ode$basis %||% "", rhs = ode$rhs,
         expected = qsp_per_time(base, model$time_unit))
  })
  rules <- lapply(qsp_sorted_ids(model$rules), function(key) {
    rule <- model$rules[[key]]
    parsed <- qsp_parse_target(rule$target, "rule", rule$target)
    list(target = key, target_amount = parsed$amount, type = rule$type,
         expression = rule$expression,
         expected = if (rule$type == "algebraic") "" else
           qsp_target_unit(model, rule$target))
  })
  reactions <- lapply(qsp_sorted_ids(model$reactions), function(rid) {
    r <- model$reactions[[rid]]
    parsed <- qsp_parse_reaction(r$reaction, rid)
    participants <- unique(c(names(parsed$reactants), names(parsed$products)))
    ref <- c(names(parsed$reactants), names(parsed$products))[[1]]
    ref_amount <- qsp_species_amount_unit(model, ref)
    coef <- vapply(participants, function(s) {
      (parsed$products[s] %|na|% 0) - (parsed$reactants[s] %|na|% 0)
    }, numeric(1))
    factor <- vapply(participants, function(s) {
      qsp_unit_factor(ref_amount, qsp_species_amount_unit(model, s))
    }, numeric(1))
    list(
      id = rid,
      basis = r$rate_basis,
      compartment = model$species[[ref]]$compartment,
      expected = qsp_reaction_rate_unit(model, rid),
      forward = r$rate %||% r$forward_rate,
      reverse = r$reverse_rate %||% "",
      stoichiometry = list(
        species = participants,
        coefficient = unname(coef),
        factor = unname(factor),
        reactant = unname(vapply(participants, function(s) {
          parsed$reactants[s] %|na|% 0
        }, numeric(1))),
        product = unname(vapply(participants, function(s) {
          parsed$products[s] %|na|% 0
        }, numeric(1)))
      )
    )
  })
  events <- lapply(qsp_sorted_ids(model$events), function(eid) {
    e <- model$events[[eid]]
    targets <- names(e$assignments)
    parsed <- lapply(targets, function(t) qsp_parse_target(t, "event", eid))
    list(
      id = eid, trigger = e$trigger, delay = e$delay, priority = e$priority,
      trigger_initial_value = e$trigger_initial_value,
      persistent = e$persistent,
      use_values_from_trigger_time = e$use_values_from_trigger_time,
      assignments = list(
        target = vapply(parsed, `[[`, "", "id"),
        target_amount = vapply(parsed, `[[`, TRUE, "amount"),
        expression = unname(unlist(e$assignments)),
        expected = vapply(targets, function(t) qsp_target_unit(model, t), "",
                          USE.NAMES = FALSE)
      )
    )
  })
  observables <- lapply(qsp_sorted_ids(model$observables), function(oid) {
    o <- model$observables[[oid]]
    list(id = oid, expression = o$expression, unit = o$unit)
  })

  dose_rows <- list()
  for (d in doses) {
    factor <- qsp_unit_factor(d$unit, qsp_species_amount_unit(model, d$target))
    sched <- qsp_dose_schedule(d)
    for (i in seq_len(nrow(sched))) {
      infusion <- sched$type[[i]] == "infusion"
      dose_rows[[length(dose_rows) + 1L]] <- list(
        target = d$target,
        time = sched$time[[i]],
        amount = sched$amount_applied[[i]] * factor,
        infusion = infusion,
        rate = if (infusion) sched$rate[[i]] * factor else 0,
        end_time = sched$end_time[[i]]
      )
    }
  }

  list(
    time_unit = model$time_unit,
    table = table,
    compartments = qsp_columns(compartments, list(
      qsp_col("id", character()), qsp_col("volume", numeric()))),
    species = qsp_columns(species, list(
      qsp_col("id", character()), qsp_col("compartment", character()),
      qsp_col("initial", numeric()), qsp_col("initial_is_amount", logical()),
      qsp_col("nonnegative", logical()), qsp_col("boundary", logical()))),
    states = qsp_columns(states, list(
      qsp_col("id", character()), qsp_col("initial", numeric()),
      qsp_col("nonnegative", logical()))),
    parameters = qsp_columns(parameters, list(
      qsp_col("id", character()), qsp_col("value", numeric()))),
    odes = qsp_columns(odes, list(
      qsp_col("target", character()), qsp_col("kind", character()),
      qsp_col("basis", character()), qsp_col("rhs", character()),
      qsp_col("expected", character()))),
    rules = qsp_columns(rules, list(
      qsp_col("target", character()), qsp_col("target_amount", logical()),
      qsp_col("type", character()), qsp_col("expression", character()),
      qsp_col("expected", character()))),
    reactions = c(
      qsp_columns(reactions, list(
        qsp_col("id", character()), qsp_col("basis", character()),
        qsp_col("compartment", character()), qsp_col("expected", character()),
        qsp_col("forward", character()), qsp_col("reverse", character()))),
      list(stoichiometry = lapply(reactions, `[[`, "stoichiometry"))
    ),
    events = c(
      qsp_columns(events, list(
        qsp_col("id", character()), qsp_col("trigger", character()),
        qsp_col("delay", numeric()), qsp_col("priority", numeric()),
        qsp_col("trigger_initial_value", logical()),
        qsp_col("persistent", logical()),
        qsp_col("use_values_from_trigger_time", logical()))),
      list(assignments = lapply(events, `[[`, "assignments"))
    ),
    observables = qsp_columns(observables, list(
      qsp_col("id", character()), qsp_col("expression", character()),
      qsp_col("unit", character()))),
    outputs = outputs,
    doses = qsp_columns(dose_rows, list(
      qsp_col("target", character()), qsp_col("time", numeric()),
      qsp_col("amount", numeric()), qsp_col("infusion", logical()),
      qsp_col("rate", numeric()), qsp_col("end_time", numeric())))
  )
}
