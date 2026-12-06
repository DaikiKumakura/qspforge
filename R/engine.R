# Compile once, run many (spec 06 §6.2).
#
# Validating a model, building its native description and compiling it costs
# far more than one simulation (about 20 ms against 1 ms for a small model).
# The compiled model is therefore cached, keyed by the content of the model
# and by the two things that change its structure: the requested outputs and
# the species that receive infusions. Values that change from run to run
# (parameter values, initial values, doses, times) are passed per run.

qsp_cache <- new.env(parent = emptyenv())
qsp_cache_limit <- 32L

qsp_cache_key <- function(model, outputs, infusion_targets) {
  qsp_sha256(serialize(
    list(model, outputs, infusion_targets),
    NULL,
    version = 3
  ))
}

qsp_infusion_targets <- function(doses) {
  targets <- vapply(
    Filter(function(d) identical(d$type, "infusion"), doses),
    function(d) d$target,
    ""
  )
  sort(unique(targets), method = "radix")
}

# Placeholder dose rows that make the compiled model reserve an infusion
# input for each target species.
qsp_infusion_stub <- function(targets) {
  n <- length(targets)
  list(
    target = as.character(targets),
    time = rep(0, n),
    amount = rep(0, n),
    infusion = rep(TRUE, n),
    rate = rep(0, n),
    end_time = rep(1, n)
  )
}

# Validated and compiled model for the given outputs and infusion targets.
qsp_compiled <- function(model, outputs, infusion_targets) {
  qsp_check_model(model)
  key <- qsp_cache_key(model, outputs, infusion_targets)
  hit <- qsp_cache[[key]]
  if (!is.null(hit)) {
    return(hit)
  }
  validation <- qsp_validate_model(model)
  qsp_raise_issues(model, validation$issues)
  if (length(infusion_targets) > 0L) {
    unknown <- setdiff(infusion_targets, names(model$species))
    if (length(unknown) > 0L) {
      qsp_abort(
        sprintf("Invalid dose target '%s': no such species.", unknown[[1]]),
        class = "qspforge_validation_error",
        component = "dose",
        component_id = unknown[[1]],
        suggestion = "Doses can only target species."
      )
    }
  }
  resolved <- qsp_resolve_outputs(model, outputs)
  empty <- list(
    parameters = stats::setNames(numeric(), character()),
    initials = stats::setNames(numeric(), character()),
    compartments = stats::setNames(numeric(), character())
  )
  spec <- qsp_compile_spec(
    model,
    validation$table,
    empty,
    list(),
    resolved$names
  )
  spec$doses <- qsp_infusion_stub(infusion_targets)
  entry <- list(
    handle = qsp_native(qspforge_compile_, spec, TRUE),
    outputs = resolved,
    notes = validation$notes
  )
  if (length(ls(qsp_cache)) >= qsp_cache_limit) {
    rm(list = ls(qsp_cache)[[1]], envir = qsp_cache)
  }
  assign(key, entry, envir = qsp_cache)
  entry
}

# Declared values replaced by variants, as a named numeric vector.
qsp_overrides <- function(merged) {
  out <- c(merged$parameters, merged$initials, merged$compartments)
  if (length(out) == 0L) NULL else out
}

# Dose table for the native code: one row per dose event, amounts in the
# amount unit of the target species.
qsp_dose_table <- function(model, doses) {
  rows <- list()
  for (d in doses) {
    factor <- qsp_unit_factor(d$unit, qsp_species_amount_unit(model, d$target))
    sched <- qsp_dose_schedule(d)
    infusion <- sched$type == "infusion"
    rows[[length(rows) + 1L]] <- list(
      target = rep(d$target, nrow(sched)),
      time = sched$time,
      amount = sched$amount_applied * factor,
      infusion = infusion,
      rate = ifelse(infusion, sched$rate * factor, 0),
      end_time = sched$end_time
    )
  }
  if (length(rows) == 0L) {
    return(list(
      target = character(),
      time = numeric(),
      amount = numeric(),
      infusion = logical(),
      rate = numeric(),
      end_time = numeric()
    ))
  }
  list(
    target = unlist(lapply(rows, `[[`, "target")),
    time = unlist(lapply(rows, `[[`, "time")),
    amount = unlist(lapply(rows, `[[`, "amount")),
    infusion = unlist(lapply(rows, `[[`, "infusion")),
    rate = unlist(lapply(rows, `[[`, "rate")),
    end_time = unlist(lapply(rows, `[[`, "end_time"))
  )
}

# Validated model, doses and variants as one native description (used by the
# tests of the compiler; simulate() uses the cached compiled model instead).
qsp_prepare_run <- function(model, dose, variant, outputs) {
  qsp_check_model(model)
  validation <- qsp_validate_model(model)
  qsp_raise_issues(model, validation$issues)
  doses <- qsp_as_dose_list(dose)
  variants <- qsp_as_variant_list(variant)
  qsp_check_doses(model, doses)
  qsp_check_variants(model, variants)
  resolved <- qsp_resolve_outputs(model, outputs)
  list(
    spec = qsp_compile_spec(
      model,
      validation$table,
      qsp_merge_variants(variants),
      doses,
      resolved$names
    ),
    outputs = resolved
  )
}

# Many runs that differ in declared values only (parameters, initial values,
# volumes), run natively and in parallel. `overrides` is a numeric matrix with
# one row per run and one column per overridden value (column names are IDs).
# Returns an array [time, output, run]. Used by population simulation, fitting
# and sensitivity analysis.
qsp_simulate_many <- function(
  model,
  overrides,
  dose = NULL,
  times,
  outputs = NULL,
  solver = "auto",
  rtol = 1e-8,
  atol = 1e-10,
  cores = 1L
) {
  doses <- qsp_as_dose_list(dose)
  entry <- qsp_compiled(model, outputs, qsp_infusion_targets(doses))
  qsp_check_doses(model, doses)
  if (
    !is.matrix(overrides) ||
      !is.numeric(overrides) ||
      (ncol(overrides) > 0L && is.null(colnames(overrides)))
  ) {
    qsp_abort("`overrides` must be a numeric matrix with column names.")
  }
  storage.mode(overrides) <- "double"
  times <- qsp_resolve_times(times, NULL, NULL)
  solver_used <- qsp_select_solver(model, solver)
  native <- qsp_native(
    qspforge_run_many_,
    entry$handle,
    list(overrides = NULL, doses = qsp_dose_table(model, doses)),
    overrides,
    list(
      stochastic = FALSE,
      solver = solver_used,
      rtol = as.double(rtol),
      atol = as.double(atol),
      times = as.double(times)
    ),
    as.integer(cores)
  )
  if (length(native$failed) > 0L) {
    qsp_abort(
      sprintf(
        "%d of %d runs failed; first (run %d): %s",
        length(native$failed),
        nrow(overrides),
        native$failed[[1]],
        native$messages[[1]]
      ),
      class = "qspforge_solver_error"
    )
  }
  dimnames(native$values) <- list(NULL, entry$outputs$names, NULL)
  native$values
}
