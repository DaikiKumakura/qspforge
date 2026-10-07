# Reactions (spec 02 §2.7).

#' Add a reaction
#'
#' @inheritParams add_compartment
#' @param id Reaction ID.
#' @param reaction Reaction equation such as `"Drug + Target -> Complex"`,
#'   `"2 Drug -> Dimer"` (coefficient, space, species), `"-> Target"`
#'   (synthesis), `"Target ->"` (degradation) or `"A <-> B"` (reversible).
#' @param rate Rate expression of an irreversible (`->`) reaction.
#' @param forward_rate,reverse_rate Rate expressions of a reversible (`<->`)
#'   reaction. A single `rate` is not allowed for reversible reactions.
#' @param rate_basis `"concentration"` (default): the rate is in
#'   concentration/time and all participants must be in the same
#'   compartment; it is multiplied by that compartment's volume.
#'   `"amount"`: the rate is in amount/time (required when participants are
#'   in different compartments).
#'
#' @return The modified `qsp_model`.
#' @export
#' @examples
#' qsp_model("binding", time_unit = "h") |>
#'   add_compartment("central", volume = 1, unit = "L") |>
#'   add_species("Drug", "central", initial = 10, unit = "nmol/L") |>
#'   add_species("Target", "central", initial = 5, unit = "nmol/L") |>
#'   add_species("Complex", "central", initial = 0, unit = "nmol/L") |>
#'   add_parameter("kon", value = 0.1, unit = "L/nmol/h") |>
#'   add_parameter("koff", value = 0.01, unit = "1/h") |>
#'   add_reaction(
#'     "binding",
#'     reaction = "Drug + Target <-> Complex",
#'     forward_rate = "kon * Drug * Target",
#'     reverse_rate = "koff * Complex"
#'   )
add_reaction <- function(
  model,
  id,
  reaction,
  rate = NULL,
  forward_rate = NULL,
  reverse_rate = NULL,
  rate_basis = "concentration",
  label = NULL
) {
  qsp_check_model(model)
  qsp_check_new_id(model, id, "reaction")
  parsed <- qsp_parse_reaction(reaction, id)
  qsp_check_choice(rate_basis, "rate_basis", c("concentration", "amount"),
                   "reaction", id)
  qsp_check_optional_string(label, "label", "reaction", id)

  if (parsed$reversible) {
    if (!is.null(rate)) {
      qsp_abort(
        "A reversible reaction ('<->') cannot have a single `rate`.",
        class = "qspforge_validation_error",
        component = "reaction",
        component_id = id,
        suggestion = "Give `forward_rate` and `reverse_rate`."
      )
    }
    if (is.null(forward_rate) || is.null(reverse_rate)) {
      qsp_abort(
        "A reversible reaction ('<->') needs both `forward_rate` and `reverse_rate`.",
        class = "qspforge_validation_error",
        component = "reaction",
        component_id = id
      )
    }
    qsp_check_expression_syntax(forward_rate, "forward_rate", "reaction", id)
    qsp_check_expression_syntax(reverse_rate, "reverse_rate", "reaction", id)
  } else {
    if (!is.null(forward_rate) || !is.null(reverse_rate)) {
      qsp_abort(
        "`forward_rate` and `reverse_rate` are only for reversible reactions ('<->').",
        class = "qspforge_validation_error",
        component = "reaction",
        component_id = id,
        suggestion = "Use `rate` for an irreversible reaction ('->')."
      )
    }
    if (is.null(rate)) {
      qsp_abort(
        "An irreversible reaction ('->') needs a `rate`.",
        class = "qspforge_validation_error",
        component = "reaction",
        component_id = id
      )
    }
    qsp_check_expression_syntax(rate, "rate", "reaction", id)
  }

  qsp_add_component(
    model,
    "reactions",
    id,
    list(
      reaction = reaction,
      rate = rate,
      forward_rate = forward_rate,
      reverse_rate = reverse_rate,
      rate_basis = rate_basis,
      label = label
    )
  )
}

# Parses a reaction equation:
#   side ("->" | "<->") side
#   side := "" | term ("+" term)*
#   term := [coefficient whitespace] species_id
# Returns list(reactants, products) as named numeric vectors (in written
# order) and `reversible`.
qsp_parse_reaction <- function(reaction, id = NULL) {
  fail <- function(detail) {
    qsp_abort(
      sprintf("Invalid reaction '%s': %s.", reaction, detail),
      class = "qspforge_validation_error",
      component = "reaction",
      component_id = id
    )
  }
  if (!is.character(reaction) || length(reaction) != 1L || is.na(reaction)) {
    qsp_abort(
      "`reaction` must be a single string.",
      class = "qspforge_validation_error",
      component = "reaction",
      component_id = id
    )
  }
  n_reversible <- lengths(regmatches(reaction, gregexpr("<->", reaction,
                                                        fixed = TRUE)))
  without_reversible <- gsub("<->", "", reaction, fixed = TRUE)
  n_forward <- lengths(regmatches(without_reversible,
                                  gregexpr("->", without_reversible,
                                           fixed = TRUE)))
  if (n_reversible + n_forward != 1L) {
    fail("it must contain exactly one arrow ('->' or '<->')")
  }
  reversible <- n_reversible == 1L
  arrow <- if (reversible) "<->" else "->"
  sides <- strsplit(reaction, arrow, fixed = TRUE)[[1]]
  if (length(sides) == 1L) {
    sides <- c(sides, "")
  }
  lhs <- qsp_parse_reaction_side(sides[[1]], fail)
  rhs <- qsp_parse_reaction_side(sides[[2]], fail)
  if (length(lhs) == 0L && length(rhs) == 0L) {
    fail("both sides are empty")
  }
  list(reactants = lhs, products = rhs, reversible = reversible)
}

qsp_parse_reaction_side <- function(side, fail) {
  trimmed <- trimws(side, whitespace = "[ \t]")
  if (!nzchar(trimmed)) {
    return(stats::setNames(numeric(), character()))
  }
  terms <- strsplit(trimmed, "+", fixed = TRUE)[[1]]
  if (grepl("\\+[ \t]*$", trimmed)) {
    terms <- c(terms, "")
  }
  term_pattern <- paste0(
    "^(?:([0-9]+(?:\\.[0-9]*)?(?:[eE][+-]?[0-9]+)?)[ \t]+)?",
    "([A-Za-z_][A-Za-z0-9_]*)$"
  )
  out <- numeric()
  for (term in terms) {
    t <- trimws(term, whitespace = "[ \t]")
    if (!nzchar(t)) {
      fail("a side has an empty term")
    }
    if (!grepl(term_pattern, t, perl = TRUE)) {
      fail(sprintf(
        "'%s' is not a species or 'coefficient species' (e.g. '2 Drug')",
        t
      ))
    }
    coef_text <- sub(term_pattern, "\\1", t, perl = TRUE)
    species <- sub(term_pattern, "\\2", t, perl = TRUE)
    coef <- if (nzchar(coef_text)) as.numeric(coef_text) else 1
    if (!is.finite(coef) || coef <= 0) {
      fail(sprintf("coefficient of '%s' must be a positive number", species))
    }
    if (species %in% names(out)) {
      fail(sprintf(
        "'%s' appears twice on one side (write a coefficient instead)",
        species
      ))
    }
    out[[species]] <- coef
  }
  out
}
