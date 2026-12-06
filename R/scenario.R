# Checks of doses and variants against a (validated) model, and variant
# merging (spec 02 §2.13-2.14, D-031).

# Unit of a species amount (spec D-011).
qsp_species_amount_unit <- function(model, id) {
  s <- model$species[[id]]
  if (identical(s$initial_type, "amount")) {
    return(s$unit)
  }
  qsp_unit_combine(
    s$unit,
    "*",
    model$compartments[[s$compartment]]$unit
  )$display
}

qsp_species_concentration_unit <- function(model, id) {
  s <- model$species[[id]]
  if (identical(s$initial_type, "concentration")) {
    return(s$unit)
  }
  qsp_unit_combine(
    s$unit,
    "/",
    model$compartments[[s$compartment]]$unit
  )$display
}

qsp_rule_type <- function(model, id) {
  r <- model$rules[[id]]
  if (is.null(r)) NA_character_ else r$type
}

qsp_check_doses <- function(model, doses) {
  for (d in doses) {
    target <- d$target
    if (!target %in% names(model$species)) {
      owner <- qsp_find_id(model, target)
      qsp_abort(
        if (is.null(owner)) {
          sprintf("Invalid dose target '%s': no such species.", target)
        } else {
          sprintf(
            "Invalid dose target '%s': it is a %s, not a species.",
            target,
            owner
          )
        },
        class = "qspforge_validation_error",
        component = "dose",
        component_id = target,
        suggestion = "Doses can only target species."
      )
    }
    rule_type <- qsp_rule_type(model, target)
    if (rule_type %in% c("assignment", "algebraic")) {
      qsp_abort(
        sprintf(
          "Invalid dose target '%s': it is determined by an %s rule.",
          target,
          rule_type
        ),
        class = "qspforge_validation_error",
        component = "dose",
        component_id = target
      )
    }
    amount_unit <- qsp_species_amount_unit(model, target)
    tryCatch(
      qsp_unit_factor(d$unit, amount_unit),
      qspforge_unit_error = function(e) {
        qsp_abort(
          sprintf(
            "Dose unit '%s' is not compatible with the amount unit '%s' of species '%s'.",
            d$unit,
            amount_unit,
            target
          ),
          class = "qspforge_unit_error",
          component = "dose",
          component_id = target
        )
      }
    )
  }
  invisible(TRUE)
}

qsp_check_variants <- function(model, variants) {
  check_rules <- function(id, what) {
    type <- qsp_rule_type(model, id)
    if (type %in% c("assignment", "algebraic")) {
      qsp_abort(
        sprintf(
          "Variant sets %s '%s', which is determined by an %s rule.",
          what,
          id,
          type
        ),
        class = "qspforge_validation_error",
        component = "variant",
        component_id = id
      )
    }
    if (identical(type, "initial")) {
      qsp_abort(
        sprintf(
          "Variant sets %s '%s', which also has an initial rule; the variant value would be overwritten.",
          what,
          id
        ),
        class = "qspforge_validation_error",
        component = "variant",
        component_id = id,
        suggestion = "Remove the value from the variant, or change the initial rule."
      )
    }
  }
  unknown <- function(id, what) {
    qsp_abort(
      sprintf("Variant refers to unknown %s '%s'.", what, id),
      class = "qspforge_validation_error",
      component = "variant",
      component_id = id
    )
  }
  for (v in variants) {
    for (id in names(v$parameters)) {
      if (!id %in% names(model$parameters)) {
        unknown(id, "parameter")
      }
      check_rules(id, "parameter")
    }
    for (id in names(v$initials)) {
      is_species <- id %in% names(model$species)
      if (!is_species && !id %in% names(model$states)) {
        unknown(id, "species or state")
      }
      check_rules(id, if (is_species) "species" else "state")
      nonnegative <- if (is_species) {
        model$species[[id]]$nonnegative
      } else {
        model$states[[id]]$nonnegative
      }
      if (nonnegative && v$initials[[id]] < 0) {
        qsp_abort(
          sprintf(
            "Variant initial value for '%s' is negative but nonnegative = TRUE.",
            id
          ),
          class = "qspforge_validation_error",
          component = "variant",
          component_id = id
        )
      }
    }
    for (id in names(v$compartments)) {
      if (!id %in% names(model$compartments)) {
        unknown(id, "compartment")
      }
      check_rules(id, "compartment")
    }
  }
  invisible(TRUE)
}

# Applies variants left to right; later values win (spec 02 §2.14).
qsp_merge_variants <- function(variants) {
  merged <- list(
    parameters = stats::setNames(numeric(), character()),
    initials = stats::setNames(numeric(), character()),
    compartments = stats::setNames(numeric(), character())
  )
  for (v in variants) {
    for (field in names(merged)) {
      vals <- v[[field]]
      merged[[field]][names(vals)] <- vals
    }
  }
  merged
}
