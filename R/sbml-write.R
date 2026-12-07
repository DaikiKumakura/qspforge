# SBML export (Level 3 Version 2 core), used by write_model(format = "sbml").
#
# Mapping (design: species are amounts in SBML):
# - every species has hasOnlySubstanceUnits = "true", so its SBML symbol is
#   the amount; a qspforge concentration X becomes (X / compartment) and
#   amount(X) becomes X;
# - reaction rates become kinetic laws in amount/time (concentration-basis
#   rates are multiplied by the compartment volume);
# - species ODEs become rate rules on the amount (dA/dt = V dC/dt + C dV/dt
#   for concentration-basis equations);
# - states and observables become non-constant parameters;
# - all values are converted to one coherent unit system (one unit per base
#   dimension), because SBML simulators never convert units.
# After writing, the file is read back and simulated against the original
# model; a mismatch stops the export instead of writing a wrong model.

# Lines of the SBML document, checked by reading them back.
qsp_sbml_export_text <- function(model) {
  if (!requireNamespace("xml2", quietly = TRUE)) {
    qsp_abort(
      "Writing SBML needs the 'xml2' package (the file is read back to check it).",
      class = "qspforge_backend_error",
      suggestion = "install.packages(\"xml2\")"
    )
  }
  units <- qsp_sbml_coherent_units(model)
  xml <- qsp_sbml_document(model, units)
  tmp <- tempfile(fileext = ".xml")
  on.exit(unlink(tmp), add = TRUE)
  writeLines(enc2utf8(xml), tmp, useBytes = TRUE)
  qsp_sbml_verify_export(model, tmp)
  xml
}

# --- coherent units ---------------------------------------------------------------

qsp_sbml_base_dims <- c("mass", "substance", "item", "length", "time")

qsp_sbml_pick_unit <- function(scale, candidates, fallback) {
  for (u in candidates) {
    if (abs(qsp_unit_info(u)$scale / scale - 1) < 1e-12) {
      return(u)
    }
  }
  fallback
}

# One unit per base dimension, taken from the model where possible.
qsp_sbml_coherent_units <- function(model) {
  time <- model$time_unit
  vol <- if (length(model$compartments)) {
    model$compartments[[1]]$unit
  } else {
    "L"
  }
  lscale <- qsp_unit_info(vol)$scale^(1 / 3)
  sub <- "mol"
  mass <- "g"
  for (s in model$species) {
    info <- qsp_unit_info(s$unit)
    d <- info$dimensions
    amount_scale <- info$scale / lscale^d[["length"]]
    if (d[["substance"]] == 1L && sub == "mol") {
      sub <- qsp_sbml_pick_unit(
        amount_scale,
        c("mol", "mmol", "umol", "nmol", "pmol", "fmol"),
        "mol"
      )
    }
    if (d[["mass"]] == 1L && mass == "g") {
      mass <- qsp_sbml_pick_unit(
        amount_scale,
        c("kg", "g", "mg", "ug", "ng", "pg"),
        "g"
      )
    }
  }
  list(
    time = time,
    volume = vol,
    substance = sub,
    mass = mass,
    scale = c(
      mass = qsp_unit_info(mass)$scale,
      substance = qsp_unit_info(sub)$scale,
      item = 1,
      length = lscale,
      time = qsp_unit_info(time)$scale
    )
  )
}

# list(factor, unit): value_in_unit * factor = value in the coherent unit.
qsp_sbml_to_coherent <- function(unit, units) {
  info <- qsp_unit_info(unit)
  d <- info$dimensions[qsp_sbml_base_dims]
  factor <- info$scale / prod(units$scale[qsp_sbml_base_dims]^d)
  if (d[["length"]] %% 3L != 0L) {
    qsp_abort(sprintf(
      "SBML export supports lengths only as volumes; unit '%s' has length^%d.",
      unit,
      d[["length"]]
    ))
  }
  terms <- c(
    mass = units$mass,
    substance = units$substance,
    item = "item",
    length = units$volume,
    time = units$time
  )
  pow <- d
  pow[["length"]] <- d[["length"]] %/% 3L
  term <- function(k) {
    p <- abs(pow[[k]])
    if (p == 1L) terms[[k]] else paste0(terms[[k]], "^", p)
  }
  num <- vapply(names(pow)[pow > 0], term, "")
  den <- vapply(names(pow)[pow < 0], term, "")
  text <- if (length(num)) paste(num, collapse = "*") else "1"
  if (length(den)) {
    text <- paste0(text, "/", paste(den, collapse = "/"))
  }
  list(factor = factor, unit = text, dims = d)
}

# SBML unitDefinition for a coherent unit.
qsp_sbml_unit_definition <- function(id, dims, units) {
  kinds <- c(
    mass = "gram",
    substance = "mole",
    item = "item",
    length = "metre",
    time = "second"
  )
  base_scale <- c(
    mass = units$scale[["mass"]],
    substance = units$scale[["substance"]],
    item = 1,
    length = units$scale[["length"]],
    time = units$scale[["time"]]
  )
  rows <- character()
  for (k in names(kinds)) {
    if (dims[[k]] != 0L) {
      rows <- c(
        rows,
        sprintf(
          '<unit kind="%s" exponent="%d" scale="0" multiplier="%s"/>',
          kinds[[k]],
          dims[[k]],
          qsp_sbml_num_text(base_scale[[k]])
        )
      )
    }
  }
  if (!length(rows)) {
    rows <- '<unit kind="dimensionless" exponent="1" scale="0" multiplier="1"/>'
  }
  paste0(
    '<unitDefinition id="',
    id,
    '"><listOfUnits>',
    paste(rows, collapse = ""),
    "</listOfUnits></unitDefinition>"
  )
}

# --- math ------------------------------------------------------------------------

qsp_sbml_num_text <- function(x) {
  formatC(x, digits = 17, format = "g")
}

qsp_sbml_escape <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  gsub('"', "&quot;", x, fixed = TRUE)
}

# qspforge infix expression -> MathML content. `sym` maps a symbol name (and
# amount(X)) to MathML for that quantity in SBML.
qsp_sbml_mathml <- function(text, sym) {
  e <- str2lang(text)
  paste0(
    '<math xmlns="http://www.w3.org/1998/Math/MathML">',
    qsp_sbml_ml(e, sym),
    "</math>"
  )
}

qsp_sbml_ml <- function(e, sym) {
  rec <- function(x) qsp_sbml_ml(x, sym)
  ap <- function(op, args) {
    paste0(
      "<apply><",
      op,
      "/>",
      paste(vapply(args, rec, ""), collapse = ""),
      "</apply>"
    )
  }
  if (is.numeric(e)) {
    return(paste0("<cn>", qsp_sbml_num_text(e), "</cn>"))
  }
  if (is.logical(e)) {
    return(if (isTRUE(e)) "<true/>" else "<false/>")
  }
  if (is.symbol(e)) {
    n <- as.character(e)
    if (n == "time") {
      return(
        '<csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol>'
      )
    }
    if (n == "pi") {
      return("<pi/>")
    }
    if (n %in% c("TRUE", "FALSE")) {
      return(if (n == "TRUE") "<true/>" else "<false/>")
    }
    return(sym(n, FALSE))
  }
  f <- as.character(e[[1]])
  a <- as.list(e)[-1]
  switch(
    f,
    "(" = rec(a[[1]]),
    "+" = ap("plus", a),
    "-" = ap("minus", a),
    "*" = ap("times", a),
    "/" = ap("divide", a),
    "^" = ap("power", a),
    pow = ap("power", a),
    sqrt = ap("root", a),
    exp = ap("exp", a),
    log = ap("ln", a),
    log10 = ap("log", a),
    abs = ap("abs", a),
    floor = ap("floor", a),
    ceiling = ap("ceiling", a),
    min = ap("min", a),
    max = ap("max", a),
    "==" = ap("eq", a),
    "!=" = ap("neq", a),
    ">" = ap("gt", a),
    ">=" = ap("geq", a),
    "<" = ap("lt", a),
    "<=" = ap("leq", a),
    "&&" = ap("and", a),
    "&" = ap("and", a),
    "||" = ap("or", a),
    "|" = ap("or", a),
    "!" = ap("not", a),
    amount = sym(as.character(a[[1]]), TRUE),
    piecewise = {
      n <- length(a)
      pieces <- character()
      for (i in seq(1L, n - 1L, by = 2L)) {
        pieces <- c(
          pieces,
          paste0("<piece>", rec(a[[i]]), rec(a[[i + 1L]]), "</piece>")
        )
      }
      paste0(
        "<piecewise>",
        paste(pieces, collapse = ""),
        "<otherwise>",
        rec(a[[n]]),
        "</otherwise></piecewise>"
      )
    },
    qsp_abort(sprintf("SBML export does not support the function '%s'.", f))
  )
}

# --- document ----------------------------------------------------------------------

qsp_sbml_document <- function(model, units) {
  ci <- function(id) paste0("<ci>", id, "</ci>")
  species_ids <- names(model$species)
  comp_of <- vapply(model$species, `[[`, "", "compartment")
  # SBML symbol of a qspforge quantity: species concentration -> amount / V
  sym <- function(n, amount) {
    if (n %in% species_ids) {
      if (amount) {
        return(ci(n))
      }
      return(paste0("<apply><divide/>", ci(n), ci(comp_of[[n]]), "</apply>"))
    }
    ci(n)
  }
  math <- function(text) qsp_sbml_mathml(text, sym)
  # MathML for an expression giving a species amount from a concentration
  times_volume <- function(text, comp) {
    paste0(
      '<math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/>',
      qsp_sbml_ml(str2lang(text), sym),
      ci(comp),
      "</apply></math>"
    )
  }

  defs <- character()
  def_ids <- character()
  unit_id <- function(unit) {
    co <- qsp_sbml_to_coherent(unit, units)
    key <- co$unit
    id <- def_ids[key]
    if (is.na(id)) {
      id <- paste0("u", length(def_ids) + 1L)
      def_ids[key] <<- id
      defs <<- c(defs, qsp_sbml_unit_definition(id, co$dims, units))
    }
    unname(id)
  }
  coherent <- function(value, unit) {
    value * qsp_sbml_to_coherent(unit, units)$factor
  }

  targets_rule <- vapply(model$rules, `[[`, "", "target")
  targets_event <- unlist(lapply(model$events, function(e) {
    names(e$assignments)
  }))
  targets_ode <- names(model$odes)
  varying <- unique(sub(
    "^amount\\((.*)\\)$",
    "\\1",
    c(targets_rule, targets_event, targets_ode)
  ))

  time_uid <- unit_id(units$time)
  vol_uid <- unit_id(units$volume)
  sub_uid <- unit_id(units$substance)

  comps <- vapply(
    names(model$compartments),
    function(id) {
      c <- model$compartments[[id]]
      sprintf(
        '<compartment id="%s" name="%s" spatialDimensions="3" size="%s" units="%s" constant="%s"/>',
        id,
        qsp_sbml_escape(c$label %||% id),
        qsp_sbml_num_text(coherent(c$volume, c$unit)),
        unit_id(c$unit),
        if (id %in% varying) "false" else "true"
      )
    },
    ""
  )

  amount_unit_of <- function(s) {
    info <- qsp_unit_info(s$unit)
    if (identical(s$initial_type, "amount")) {
      s$unit
    } else {
      qsp_unit_combine(
        s$unit,
        "*",
        model$compartments[[s$compartment]]$unit
      )$display
    }
  }
  spec <- vapply(
    species_ids,
    function(id) {
      s <- model$species[[id]]
      vol <- coherent(
        model$compartments[[s$compartment]]$volume,
        model$compartments[[s$compartment]]$unit
      )
      init <- coherent(s$initial, s$unit)
      amount <- if (identical(s$initial_type, "amount")) init else init * vol
      sprintf(
        '<species id="%s" name="%s" compartment="%s" initialAmount="%s" substanceUnits="%s" hasOnlySubstanceUnits="true" boundaryCondition="%s" constant="false"/>',
        id,
        qsp_sbml_escape(s$label %||% id),
        s$compartment,
        qsp_sbml_num_text(amount),
        unit_id(amount_unit_of(s)),
        if (isTRUE(s$boundary)) "true" else "false"
      )
    },
    ""
  )

  params <- character()
  for (id in names(model$parameters)) {
    p <- model$parameters[[id]]
    params <- c(
      params,
      sprintf(
        '<parameter id="%s" name="%s" value="%s" units="%s" constant="%s"/>',
        id,
        qsp_sbml_escape(p$label %||% id),
        qsp_sbml_num_text(coherent(p$value, p$unit)),
        unit_id(p$unit),
        if (id %in% varying) "false" else "true"
      )
    )
  }
  for (id in names(model$states)) {
    s <- model$states[[id]]
    params <- c(
      params,
      sprintf(
        '<parameter id="%s" name="%s" value="%s" units="%s" constant="false"/>',
        id,
        qsp_sbml_escape(s$label %||% id),
        qsp_sbml_num_text(coherent(s$initial, s$unit)),
        unit_id(s$unit)
      )
    )
  }
  for (id in names(model$observables)) {
    o <- model$observables[[id]]
    params <- c(
      params,
      sprintf(
        '<parameter id="%s" name="%s" units="%s" constant="false"/>',
        id,
        qsp_sbml_escape(o$label %||% id),
        unit_id(o$unit)
      )
    )
  }

  # rule target -> (SBML variable, MathML)
  assign_math <- function(target, text) {
    if (startsWith(target, "amount(")) {
      return(list(
        var = sub("^amount\\((.*)\\)$", "\\1", target),
        math = math(text)
      ))
    }
    if (target %in% species_ids) {
      return(list(var = target, math = times_volume(text, comp_of[[target]])))
    }
    list(var = target, math = math(text))
  }

  init_assign <- character()
  rules <- character()
  for (r in model$rules) {
    if (r$type == "algebraic") {
      rules <- c(
        rules,
        paste0("<algebraicRule>", math(r$expression), "</algebraicRule>")
      )
      next
    }
    am <- assign_math(r$target, r$expression)
    if (r$type == "initial") {
      init_assign <- c(
        init_assign,
        sprintf(
          '<initialAssignment symbol="%s">%s</initialAssignment>',
          am$var,
          am$math
        )
      )
    } else {
      rules <- c(
        rules,
        sprintf(
          '<assignmentRule variable="%s">%s</assignmentRule>',
          am$var,
          am$math
        )
      )
    }
  }
  for (id in names(model$observables)) {
    rules <- c(
      rules,
      sprintf(
        '<assignmentRule variable="%s">%s</assignmentRule>',
        id,
        math(model$observables[[id]]$expression)
      )
    )
  }
  for (target in names(model$odes)) {
    o <- model$odes[[target]]
    if (target %in% species_ids && identical(o$basis, "concentration")) {
      comp <- comp_of[[target]]
      text <- paste0("(", o$rhs, ") * ", comp)
      if (comp %in% names(model$odes)) {
        text <- paste0(
          text,
          " + amount(",
          target,
          ") / ",
          comp,
          " * (",
          model$odes[[comp]]$rhs,
          ")"
        )
      }
      m <- math(text)
    } else {
      m <- math(o$rhs)
    }
    rules <- c(
      rules,
      sprintf('<rateRule variable="%s">%s</rateRule>', target, m)
    )
  }

  reactions <- character()
  for (rid in names(model$reactions)) {
    r <- model$reactions[[rid]]
    parsed <- qsp_parse_reaction(r$reaction, rid)
    refs <- function(x) {
      if (!length(x)) {
        return("")
      }
      paste0(
        vapply(
          names(x),
          function(s) {
            sprintf(
              '<speciesReference species="%s" stoichiometry="%s" constant="true"/>',
              s,
              qsp_sbml_num_text(x[[s]])
            )
          },
          ""
        ),
        collapse = ""
      )
    }
    rate <- if (parsed$reversible) {
      paste0("(", r$forward_rate, ") - (", r$reverse_rate, ")")
    } else {
      r$rate
    }
    participants <- c(names(parsed$reactants), names(parsed$products))
    law <- if (identical(r$rate_basis, "amount")) {
      math(rate)
    } else {
      times_volume(rate, comp_of[[participants[[1]]]])
    }
    reactions <- c(
      reactions,
      paste0(
        sprintf(
          '<reaction id="%s" name="%s" reversible="%s">',
          rid,
          qsp_sbml_escape(r$label %||% rid),
          if (parsed$reversible) "true" else "false"
        ),
        if (length(parsed$reactants)) {
          paste0(
            "<listOfReactants>",
            refs(parsed$reactants),
            "</listOfReactants>"
          )
        } else {
          ""
        },
        if (length(parsed$products)) {
          paste0("<listOfProducts>", refs(parsed$products), "</listOfProducts>")
        } else {
          ""
        },
        "<kineticLaw>",
        law,
        "</kineticLaw></reaction>"
      )
    )
  }

  events <- character()
  for (eid in names(model$events)) {
    e <- model$events[[eid]]
    assigns <- vapply(
      names(e$assignments),
      function(target) {
        am <- assign_math(target, e$assignments[[target]])
        sprintf(
          '<eventAssignment variable="%s">%s</eventAssignment>',
          am$var,
          am$math
        )
      },
      ""
    )
    events <- c(
      events,
      paste0(
        sprintf(
          '<event id="%s" useValuesFromTriggerTime="%s">',
          eid,
          if (isFALSE(e$use_values_from_trigger_time)) "false" else "true"
        ),
        sprintf(
          '<trigger initialValue="%s" persistent="%s">',
          if (isTRUE(e$trigger_initial_value)) "true" else "false",
          if (isFALSE(e$persistent)) "false" else "true"
        ),
        math(e$trigger),
        "</trigger>",
        if (isTRUE(e$delay > 0)) {
          paste0("<delay>", math(qsp_sbml_num_text(e$delay)), "</delay>")
        } else {
          ""
        },
        if (isTRUE(e$priority != 0)) {
          paste0(
            "<priority>",
            math(qsp_sbml_num_text(e$priority)),
            "</priority>"
          )
        } else {
          ""
        },
        "<listOfEventAssignments>",
        paste(assigns, collapse = ""),
        "</listOfEventAssignments></event>"
      )
    )
  }

  section <- function(tag, items) {
    if (length(items)) {
      paste0("<", tag, ">", paste(items, collapse = ""), "</", tag, ">")
    } else {
      ""
    }
  }
  c(
    '<?xml version="1.0" encoding="UTF-8"?>',
    '<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">',
    sprintf(
      '<model id="%s" name="%s" timeUnits="%s" volumeUnits="%s" substanceUnits="%s" extentUnits="%s">',
      gsub("[^A-Za-z0-9_]", "_", sub("^([^A-Za-z_])", "m_\\1", model$name)),
      qsp_sbml_escape(model$name),
      time_uid,
      vol_uid,
      sub_uid,
      sub_uid
    ),
    section("listOfUnitDefinitions", defs),
    section("listOfCompartments", comps),
    section("listOfSpecies", spec),
    section("listOfParameters", params),
    section("listOfInitialAssignments", init_assign),
    section("listOfRules", rules),
    section("listOfReactions", reactions),
    section("listOfEvents", events),
    "</model></sbml>"
  )
}

# Reads the exported file back (numbers as written) and compares a
# simulation with the original model.
qsp_sbml_verify_export <- function(model, file) {
  back <- tryCatch(
    qsp_read_sbml(file, unit_check = "report"),
    error = function(e) {
      qsp_abort(paste0(
        "SBML export failed its check: the written file could not be read back (",
        conditionMessage(e),
        ")."
      ))
    }
  )
  outs <- c(
    paste0("amount(", names(model$species), ")"),
    names(model$states)
  )
  if (!length(outs)) {
    return(invisible(TRUE))
  }
  times <- seq(0, 10, length.out = 11L)
  a <- simulate(
    model,
    times = times,
    outputs = outs,
    rtol = 1e-10,
    atol = 1e-14
  )
  b <- simulate(back, times = times, outputs = outs, rtol = 1e-10, atol = 1e-14)
  units <- qsp_sbml_coherent_units(model)
  for (o in outs) {
    unit <- a$units[[o]]
    va <- as.numeric(a$values[, o]) * qsp_sbml_to_coherent(unit, units)$factor
    vb <- as.numeric(b$values[, o]) *
      qsp_sbml_to_coherent(b$units[[o]], units)$factor
    scale <- max(abs(va), 1e-300)
    if (any(abs(va - vb) > 1e-6 * pmax(abs(va), 1e-9 * scale))) {
      qsp_abort(sprintf(
        paste0(
          "SBML export failed its check: '%s' differs after reading the file back. ",
          "The model probably has a number whose unit changes in the export; ",
          "write it as a parameter with a unit."
        ),
        o
      ))
    }
  }
  invisible(TRUE)
}
