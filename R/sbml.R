# SBML import (spec 05 section 5.3, revised 2026-12-06: pure R reader on xml2).
#
# The SBML document is read with xml2 (a suggested package) and rebuilt with
# the public constructors, so imported models obey exactly the rules of
# models built in code. Supported: SBML Level 2 and Level 3 core;
# compartments, species (including hasOnlySubstanceUnits, boundary and
# constant species), parameters, reactions with kinetic laws and local
# parameters, function definitions (inlined), assignment and rate rules,
# initial assignments and events. Parameters without units get units
# inferred from the equations they appear in.

qsp_sbml_ns <- function(doc) {
  xml2::xml_ns_strip(doc)
  doc
}

qsp_sbml_abort <- function(
  message,
  id = NULL,
  unit = FALSE,
  suggestion = NULL
) {
  qsp_abort(
    message,
    class = if (unit) "qspforge_unit_error" else "qspforge_io_error",
    component = "sbml",
    component_id = id,
    suggestion = suggestion
  )
}

qsp_sbml_attr <- function(node, name, default = NA_character_) {
  v <- xml2::xml_attr(node, name)
  if (is.na(v)) default else v
}

qsp_sbml_num <- function(node, name, default = NA_real_) {
  v <- xml2::xml_attr(node, name)
  if (is.na(v)) default else as.numeric(v)
}

qsp_sbml_bool <- function(node, name, default = FALSE) {
  v <- xml2::xml_attr(node, name)
  if (is.na(v)) default else v %in% c("true", "1")
}

qsp_sbml_children <- function(node, path) {
  xml2::xml_find_all(node, path)
}

# --- units -------------------------------------------------------------------

# Recognised qspforge unit symbols by SBML base kind and factor.
qsp_sbml_unit_forms <- data.frame(
  symbol = c(
    "kg",
    "g",
    "mg",
    "ug",
    "ng",
    "pg",
    "mol",
    "mmol",
    "umol",
    "nmol",
    "pmol",
    "fmol",
    "L",
    "dL",
    "mL",
    "uL",
    "m",
    "cm",
    "mm",
    "s",
    "min",
    "h",
    "day",
    "week",
    "item"
  ),
  kind = c(
    rep("gram", 6),
    rep("mole", 6),
    rep("litre", 4),
    rep("metre", 3),
    rep("second", 5),
    "item"
  ),
  factor = c(
    1e3,
    1,
    1e-3,
    1e-6,
    1e-9,
    1e-12,
    1,
    1e-3,
    1e-6,
    1e-9,
    1e-12,
    1e-15,
    1,
    1e-1,
    1e-3,
    1e-6,
    1,
    1e-2,
    1e-3,
    1,
    60,
    3600,
    86400,
    604800,
    1
  ),
  stringsAsFactors = FALSE
)

qsp_sbml_kind <- function(kind) {
  switch(
    kind,
    kilogram = list(kind = "gram", factor = 1e3),
    liter = list(kind = "litre", factor = 1),
    meter = list(kind = "metre", factor = 1),
    list(kind = kind, factor = 1)
  )
}

# Joins (symbol, exponent) terms into a unit string such as "nmol/L/h".
qsp_sbml_join_units <- function(symbols, exponents) {
  keep <- nzchar(symbols) & exponents != 0
  symbols <- symbols[keep]
  exponents <- exponents[keep]
  if (length(symbols) == 0L) {
    return("1")
  }
  e <- tapply(exponents, factor(symbols, unique(symbols)), sum)
  e <- e[e != 0]
  if (length(e) == 0L) {
    return("1")
  }
  term <- function(s, x) if (abs(x) == 1) s else paste0(s, "^", abs(x))
  num <- vapply(names(e)[e > 0], function(s) term(s, e[[s]]), "")
  den <- vapply(names(e)[e < 0], function(s) term(s, e[[s]]), "")
  out <- if (length(num)) paste(num, collapse = "*") else "1"
  if (length(den)) {
    out <- paste0(out, "/", paste(den, collapse = "/"))
  }
  out
}

# One <unit> element as (symbol, exponent); NULL if it cannot be expressed.
qsp_sbml_unit_term <- function(u) {
  k <- qsp_sbml_kind(qsp_sbml_attr(u, "kind"))
  exponent <- qsp_sbml_num(u, "exponent", 1)
  if (k$kind == "dimensionless") {
    return(list(symbol = "", exponent = 0))
  }
  if (exponent != round(exponent)) {
    return(NULL)
  }
  factor <- k$factor *
    qsp_sbml_num(u, "multiplier", 1) *
    10^qsp_sbml_num(u, "scale", 0)
  f <- qsp_sbml_unit_forms
  hit <- which(
    f$kind == k$kind & abs(f$factor - factor) <= 1e-9 * pmax(f$factor, factor)
  )
  if (length(hit) == 0L) {
    return(NULL)
  }
  list(symbol = f$symbol[[hit[[1]]]], exponent = exponent)
}

# Unit definitions of the document as qspforge unit strings (NA when a
# definition cannot be expressed with the recognised units).
qsp_sbml_unit_definitions <- function(model_node) {
  defs <- qsp_sbml_children(
    model_node,
    "./listOfUnitDefinitions/unitDefinition"
  )
  out <- character()
  for (d in defs) {
    terms <- lapply(
      qsp_sbml_children(d, "./listOfUnits/unit"),
      qsp_sbml_unit_term
    )
    id <- qsp_sbml_attr(d, "id")
    out[[id]] <- if (any(vapply(terms, is.null, TRUE))) {
      NA_character_
    } else {
      qsp_sbml_join_units(
        vapply(terms, `[[`, "", "symbol"),
        vapply(terms, `[[`, 0, "exponent")
      )
    }
  }
  out
}

# Resolves an SBML units reference to a qspforge unit string (NA: unknown).
qsp_sbml_unit <- function(name, defs) {
  if (is.na(name) || !nzchar(name)) {
    return(NA_character_)
  }
  if (name %in% names(defs)) {
    return(defs[[name]])
  }
  if (name == "dimensionless") {
    return("1")
  }
  k <- qsp_sbml_kind(name)
  f <- qsp_sbml_unit_forms
  hit <- which(f$kind == k$kind & f$factor == k$factor)
  if (length(hit)) f$symbol[[hit[[1]]]] else NA_character_
}

# --- MathML ------------------------------------------------------------------

qsp_sbml_number <- function(x) {
  if (!is.finite(x)) {
    qsp_sbml_abort("SBML math contains a non-finite number.")
  }
  text <- formatC(x, digits = 17, format = "g")
  text <- sub("^\\s+", "", text)
  if (x < 0) paste0("(", text, ")") else text
}

# Converts a MathML node to a qspforge expression.
#   ctx$amount_species: species whose symbol means the amount.
#   ctx$functions: list of function definitions (args, body node).
#   env: named character vector of symbol replacements (bound variables of
#        function definitions and promoted local parameters).
qsp_sbml_math <- function(node, ctx, env = character(), where = "math") {
  name <- xml2::xml_name(node)
  unsupported <- function(what) {
    qsp_sbml_abort(
      sprintf("Unsupported SBML math in %s: %s.", where, what),
      suggestion = paste(
        "qspforge supports arithmetic, exp, ln, log, abs, floor, ceiling,",
        "root, power, min, max, piecewise, comparisons, logical operators",
        "and function definitions."
      )
    )
  }
  rec <- function(n) qsp_sbml_math(n, ctx, env, where)
  switch(
    name,
    math = {
      kids <- xml2::xml_children(node)
      if (length(kids) != 1L) {
        unsupported("a math element without one child")
      }
      rec(kids[[1]])
    },
    semantics = rec(xml2::xml_children(node)[[1]]),
    cn = {
      type <- qsp_sbml_attr(node, "type", "real")
      parts <- trimws(xml2::xml_text(xml2::xml_contents(node)))
      parts <- parts[nzchar(parts)]
      if (type == "e-notation") {
        qsp_sbml_number(as.numeric(parts[[1]]) * 10^as.numeric(parts[[2]]))
      } else if (type == "rational") {
        paste0(
          "(",
          qsp_sbml_number(as.numeric(parts[[1]])),
          " / ",
          qsp_sbml_number(as.numeric(parts[[2]])),
          ")"
        )
      } else {
        qsp_sbml_number(as.numeric(paste(parts, collapse = "")))
      }
    },
    ci = {
      id <- trimws(xml2::xml_text(node))
      if (id %in% names(env)) {
        env[[id]]
      } else if (id %in% ctx$amount_species) {
        paste0("amount(", id, ")")
      } else {
        id
      }
    },
    csymbol = {
      url <- qsp_sbml_attr(node, "definitionURL", "")
      if (grepl("time$", url)) {
        "time"
      } else if (grepl("avogadro$", url)) {
        unsupported("the avogadro symbol")
      } else {
        unsupported(paste0("the symbol <", url, ">"))
      }
    },
    exponentiale = "exp(1)",
    pi = "pi",
    true = "(1 > 0)",
    false = "(1 < 0)",
    piecewise = {
      pieces <- qsp_sbml_children(node, "./piece")
      other <- qsp_sbml_children(node, "./otherwise")
      if (length(other) == 0L) {
        unsupported("a piecewise without otherwise")
      }
      args <- unlist(lapply(pieces, function(p) {
        k <- xml2::xml_children(p)
        c(rec(k[[1]]), rec(k[[2]]))
      }))
      paste0(
        "piecewise(",
        paste(
          c(args, rec(xml2::xml_children(other[[1]])[[1]])),
          collapse = ", "
        ),
        ")"
      )
    },
    apply = qsp_sbml_apply(node, ctx, env, where, unsupported, rec),
    unsupported(paste0("the element <", name, ">"))
  )
}

qsp_sbml_apply <- function(node, ctx, env, where, unsupported, rec) {
  kids <- xml2::xml_children(node)
  op <- xml2::xml_name(kids[[1]])
  qualifier <- function(q) {
    hit <- kids[xml2::xml_name(kids) == q]
    if (length(hit)) rec(xml2::xml_children(hit[[1]])[[1]]) else NULL
  }
  args <- kids[-1]
  args <- args[!xml2::xml_name(args) %in% c("degree", "logbase")]
  a <- lapply(args, rec)
  n <- length(a)
  join <- function(sep) paste0("(", paste(unlist(a), collapse = sep), ")")
  rel <- function(o) {
    if (n < 2L) {
      unsupported("a comparison with fewer than 2 arguments")
    }
    parts <- vapply(
      seq_len(n - 1L),
      function(i) paste0("(", a[[i]], " ", o, " ", a[[i + 1L]], ")"),
      ""
    )
    if (length(parts) == 1L) {
      parts
    } else {
      paste0("(", paste(parts, collapse = " && "), ")")
    }
  }
  fn1 <- function(f) {
    if (n != 1L) {
      unsupported(paste0(f, " with ", n, " arguments"))
    }
    paste0(f, "(", a[[1]], ")")
  }
  switch(
    op,
    plus = if (n == 0L) {
      "0"
    } else if (n == 1L) {
      a[[1]]
    } else {
      join(" + ")
    },
    times = if (n == 0L) {
      "1"
    } else if (n == 1L) {
      a[[1]]
    } else {
      join(" * ")
    },
    minus = if (n == 1L) {
      paste0("(-", a[[1]], ")")
    } else if (n == 2L) {
      paste0("(", a[[1]], " - ", a[[2]], ")")
    } else {
      unsupported("minus with more than 2 arguments")
    },
    divide = {
      if (n != 2L) {
        unsupported("divide with other than 2 arguments")
      }
      paste0("(", a[[1]], " / ", a[[2]], ")")
    },
    power = {
      if (n != 2L) {
        unsupported("power with other than 2 arguments")
      }
      paste0("pow(", a[[1]], ", ", a[[2]], ")")
    },
    root = {
      d <- qualifier("degree")
      if (is.null(d) || d %in% c("2", "2.0")) {
        fn1("sqrt")
      } else {
        paste0("pow(", a[[1]], ", (1 / ", d, "))")
      }
    },
    abs = fn1("abs"),
    exp = fn1("exp"),
    ln = fn1("log"),
    floor = fn1("floor"),
    ceiling = fn1("ceiling"),
    log = {
      b <- qualifier("logbase")
      if (is.null(b) || b %in% c("10", "10.0")) {
        fn1("log10")
      } else {
        paste0("(log(", a[[1]], ") / log(", b, "))")
      }
    },
    min = if (n == 1L) {
      a[[1]]
    } else {
      paste0("min(", paste(unlist(a), collapse = ", "), ")")
    },
    max = if (n == 1L) {
      a[[1]]
    } else {
      paste0("max(", paste(unlist(a), collapse = ", "), ")")
    },
    eq = rel("=="),
    neq = rel("!="),
    gt = rel(">"),
    geq = rel(">="),
    lt = rel("<"),
    leq = rel("<="),
    and = if (n == 1L) a[[1]] else join(" && "),
    or = if (n == 1L) a[[1]] else join(" || "),
    not = paste0("(!", a[[1]], ")"),
    xor = {
      if (n != 2L) {
        unsupported("xor with other than 2 arguments")
      }
      paste0(
        "((",
        a[[1]],
        " || ",
        a[[2]],
        ") && !(",
        a[[1]],
        " && ",
        a[[2]],
        "))"
      )
    },
    ci = {
      id <- trimws(xml2::xml_text(kids[[1]]))
      f <- ctx$functions[[id]]
      if (is.null(f)) {
        unsupported(paste0("the unknown function '", id, "'"))
      }
      if (length(f$args) != n) {
        unsupported(sprintf(
          "function '%s' called with %d arguments (defined with %d)",
          id,
          n,
          length(f$args)
        ))
      }
      inner <- stats::setNames(
        vapply(a, function(x) paste0("(", x, ")"), ""),
        f$args
      )
      paste0("(", qsp_sbml_math(f$body, ctx, inner, where), ")")
    },
    csymbol = {
      url <- qsp_sbml_attr(kids[[1]], "definitionURL", "")
      unsupported(paste0("the function <", sub(".*/", "", url), ">"))
    },
    unsupported(paste0("the operator <", op, ">"))
  )
}

qsp_sbml_functions <- function(model_node) {
  out <- list()
  for (f in qsp_sbml_children(
    model_node,
    "./listOfFunctionDefinitions/functionDefinition"
  )) {
    lambda <- xml2::xml_find_first(f, ".//lambda")
    if (inherits(lambda, "xml_missing")) {
      next # a definition without math cannot be called; unused ones are harmless
    }
    kids <- xml2::xml_children(lambda)
    is_bvar <- xml2::xml_name(kids) == "bvar"
    out[[qsp_sbml_attr(f, "id")]] <- list(
      args = vapply(kids[is_bvar], function(b) trimws(xml2::xml_text(b)), ""),
      body = kids[!is_bvar][[1]]
    )
  }
  out
}

# --- reader ------------------------------------------------------------------

# Reads an SBML file into plain data (no qspforge objects yet).
qsp_sbml_parse <- function(path, units, unit_check = "report") {
  doc <- tryCatch(
    xml2::read_xml(path),
    error = function(e) {
      qsp_sbml_abort(sprintf(
        "'%s' is not a readable XML file: %s",
        path,
        conditionMessage(e)
      ))
    }
  )
  root <- qsp_sbml_ns(doc)
  if (xml2::xml_name(root) != "sbml") {
    qsp_sbml_abort(sprintf("'%s' is not an SBML document.", path))
  }
  level <- as.integer(qsp_sbml_attr(root, "level", "3"))
  m <- xml2::xml_find_first(root, "./model")
  if (inherits(m, "xml_missing")) {
    qsp_sbml_abort("The SBML document has no model.")
  }
  qsp_sbml_reject_unsupported(root, m)
  if (
    length(xml2::xml_find_all(root, "./model/listOfConstraints/constraint"))
  ) {
    report_constraints <- TRUE
  } else {
    report_constraints <- FALSE
  }
  defs <- qsp_sbml_unit_definitions(m)
  # Model-wide defaults: Level 2 built-ins (redefinable through unit
  # definitions named substance, volume, time); Level 3 model attributes.
  default_of <- function(what, l2) {
    if (!is.null(units[[what]])) {
      return(units[[what]])
    }
    if (level >= 3L) {
      return(qsp_sbml_unit(qsp_sbml_attr(m, paste0(what, "Units")), defs))
    }
    if (what %in% names(defs)) defs[[what]] else l2
  }
  d <- list(
    level = level,
    name = qsp_sbml_attr(m, "name", qsp_sbml_attr(m, "id", "SBML model")),
    substance = default_of("substance", "mol"),
    volume = default_of("volume", "L"),
    time = default_of("time", "s"),
    defs = defs,
    constraints = report_constraints,
    report = data.frame(
      element = character(),
      id = character(),
      action = character(),
      reason = character(),
      stringsAsFactors = FALSE
    )
  )
  note <- function(element, id, action, reason) {
    d$report[nrow(d$report) + 1L, ] <<- list(element, id, action, reason)
  }
  for (what in c("substance", "volume", "time")) {
    if (is.na(d[[what]])) {
      d[[what]] <- c(substance = "mol", volume = "L", time = "s")[[what]]
      note(
        "model",
        what,
        "default unit",
        sprintf("no model-wide %s unit; '%s' assumed", what, d[[what]])
      )
    }
  }
  if (report_constraints) {
    note(
      "constraint",
      "",
      "ignored",
      "constraints are not checked during simulation"
    )
  }
  # In "report" mode every quantity uses the model-wide unit of its
  # dimension, as SBML simulators do (they never convert units), so the
  # numbers of the file are used as written; declared units that differ are
  # listed in the import report.
  report_mode <- identical(unit_check, "report")
  local_unit <- function(node, fallback, id = NULL, element = "") {
    u <- qsp_sbml_unit(qsp_sbml_attr(node, "units"), defs)
    if (is.na(u)) {
      return(fallback)
    }
    if (report_mode && u != fallback) {
      note(
        element,
        id,
        "declared unit not used",
        sprintf("'%s' declared; '%s' used", u, fallback)
      )
      return(fallback)
    }
    u
  }

  # compartments
  comp <- list()
  for (c in qsp_sbml_children(m, "./listOfCompartments/compartment")) {
    id <- qsp_sbml_attr(c, "id")
    dims <- qsp_sbml_num(c, "spatialDimensions", 3)
    if (!is.na(dims) && dims != 3) {
      qsp_sbml_abort(
        sprintf(
          "Compartment '%s' has %g spatial dimensions; only volumes are supported.",
          id,
          dims
        ),
        id
      )
    }
    size <- qsp_sbml_num(c, "size", qsp_sbml_num(c, "volume"))
    if (is.na(size)) {
      size <- 1
      note(
        "compartment",
        id,
        "placeholder",
        "no size given; 1 used (an initial assignment may set it)"
      )
    }
    comp[[id]] <- list(
      id = id,
      label = qsp_sbml_attr(c, "name"),
      size = size,
      unit = local_unit(c, d$volume, id, "compartment"),
      constant = qsp_sbml_bool(c, "constant", TRUE)
    )
  }
  d$compartments <- comp

  # species
  sp <- list()
  for (s in qsp_sbml_children(m, "./listOfSpecies/species")) {
    id <- qsp_sbml_attr(s, "id")
    cid <- qsp_sbml_attr(s, "compartment")
    hosu <- qsp_sbml_bool(s, "hasOnlySubstanceUnits")
    substance <- qsp_sbml_unit(qsp_sbml_attr(s, "substanceUnits"), defs)
    if (is.na(substance)) {
      substance <- d$substance
    } else if (report_mode && substance != d$substance) {
      note(
        "species",
        id,
        "declared unit not used",
        sprintf("'%s' declared; '%s' used", substance, d$substance)
      )
      substance <- d$substance
    }
    ic <- qsp_sbml_num(s, "initialConcentration")
    ia <- qsp_sbml_num(s, "initialAmount")
    if (!is.na(ic)) {
      init <- ic
      type <- "concentration"
    } else if (!is.na(ia)) {
      init <- ia
      type <- "amount"
    } else {
      init <- 0
      type <- if (hosu) "amount" else "concentration"
      note(
        "species",
        id,
        "placeholder",
        "no initial value given; 0 used (an initial assignment may set it)"
      )
    }
    sp[[id]] <- list(
      id = id,
      label = qsp_sbml_attr(s, "name"),
      compartment = cid,
      hosu = hosu,
      substance = substance,
      initial = init,
      initial_type = type,
      boundary = qsp_sbml_bool(s, "boundaryCondition") ||
        qsp_sbml_bool(s, "constant")
    )
  }
  d$species <- sp
  ctx <- list(
    amount_species = names(Filter(function(x) x$hosu, sp)),
    functions = qsp_sbml_functions(m)
  )

  # parameters
  par <- list()
  for (p in qsp_sbml_children(m, "./listOfParameters/parameter")) {
    id <- qsp_sbml_attr(p, "id")
    v <- qsp_sbml_num(p, "value")
    if (!is.na(v) && !is.finite(v)) {
      qsp_sbml_abort(
        sprintf(
          "Parameter '%s' has the non-finite value %s, which is not supported.",
          id,
          format(v)
        ),
        id
      )
    }
    if (is.na(v)) {
      v <- 0
      note(
        "parameter",
        id,
        "placeholder",
        "no value given; 0 used (a rule may set it)"
      )
    }
    declared <- qsp_sbml_unit(qsp_sbml_attr(p, "units"), defs)
    if (report_mode && !is.na(declared)) {
      note(
        "parameter",
        id,
        "declared unit not used",
        sprintf(
          "'%s' declared; unit inferred from the equations instead",
          declared
        )
      )
      declared <- NA_character_
    }
    par[[id]] <- list(
      id = id,
      label = qsp_sbml_attr(p, "name"),
      value = v,
      unit = declared,
      constant = qsp_sbml_bool(p, "constant", level < 3L)
    )
  }

  # reactions (local parameters promoted to <reaction>_<id>)
  rx <- list()
  for (r in qsp_sbml_children(m, "./listOfReactions/reaction")) {
    rid <- qsp_sbml_attr(r, "id")
    side <- function(path) {
      refs <- qsp_sbml_children(r, path)
      ids <- vapply(refs, qsp_sbml_attr, "", "species")
      st <- vapply(refs, qsp_sbml_num, 0, "stoichiometry", 1)
      if (length(qsp_sbml_children(r, paste0(path, "/stoichiometryMath")))) {
        qsp_sbml_abort(
          sprintf(
            "Reaction '%s' uses stoichiometryMath, which is not supported.",
            rid
          ),
          rid
        )
      }
      if (length(ids) == 0L) {
        return("")
      }
      if (any(!is.finite(st) | st <= 0)) {
        qsp_sbml_abort(
          sprintf(
            "Reaction '%s' has a zero or negative stoichiometry, which is not supported.",
            rid
          ),
          rid
        )
      }
      # A species listed twice on one side: coefficients add up
      st <- vapply(unique(ids), function(i) sum(st[ids == i]), 0)
      ids <- unique(ids)
      paste(
        ifelse(st == 1, ids, paste(vapply(st, qsp_sbml_number, ""), ids)),
        collapse = " + "
      )
    }
    lhs <- side("./listOfReactants/speciesReference")
    rhs <- side("./listOfProducts/speciesReference")
    empty <- !nzchar(lhs) && !nzchar(rhs)
    law <- xml2::xml_find_first(r, "./kineticLaw")
    if (inherits(law, "xml_missing")) {
      qsp_sbml_abort(sprintf("Reaction '%s' has no kinetic law.", rid), rid)
    }
    env <- character()
    locals <- qsp_sbml_children(
      law,
      "./listOfParameters/parameter | ./listOfLocalParameters/localParameter"
    )
    for (p in locals) {
      lid <- qsp_sbml_attr(p, "id")
      gid <- paste0(rid, "_", lid)
      while (gid %in% c(names(par), names(sp), names(comp))) {
        gid <- paste0(gid, "_")
      }
      env[[lid]] <- gid
      par[[gid]] <- list(
        id = gid,
        label = qsp_sbml_attr(p, "name"),
        value = qsp_sbml_num(p, "value", 0),
        unit = if (report_mode) {
          NA_character_
        } else {
          qsp_sbml_unit(qsp_sbml_attr(p, "units"), defs)
        },
        constant = TRUE
      )
      note(
        "parameter",
        gid,
        "promoted",
        sprintf("local parameter '%s' of reaction '%s'", lid, rid)
      )
    }
    math <- xml2::xml_find_first(law, "./math")
    rx[[rid]] <- list(
      id = rid,
      empty = empty,
      label = qsp_sbml_attr(r, "name"),
      equation = paste(lhs, "->", rhs),
      rate = qsp_sbml_math(
        math,
        ctx,
        env,
        sprintf("the kinetic law of reaction '%s'", rid)
      )
    )
    if (qsp_sbml_bool(r, "fast")) {
      note(
        "reaction",
        rid,
        "note",
        "fast reaction simulated as an ordinary reaction"
      )
    }
  }
  d$reactions <- rx

  # rules
  rules <- list()
  for (node in xml2::xml_children(xml2::xml_find_first(m, "./listOfRules"))) {
    kind <- xml2::xml_name(node)
    var <- qsp_sbml_attr(node, "variable")
    where <- sprintf("the %s for '%s'", kind, var)
    math <- xml2::xml_find_first(node, "./math")
    if (kind == "algebraicRule") {
      qsp_sbml_abort(
        "Algebraic rules are not supported by the SBML reader.",
        "algebraicRule"
      )
    }
    rules[[length(rules) + 1L]] <- list(
      kind = kind,
      variable = var,
      expression = qsp_sbml_math(math, ctx, character(), where)
    )
  }
  inits <- list()
  for (node in qsp_sbml_children(
    m,
    "./listOfInitialAssignments/initialAssignment"
  )) {
    var <- qsp_sbml_attr(node, "symbol")
    inits[[length(inits) + 1L]] <- list(
      variable = var,
      expression = qsp_sbml_math(
        xml2::xml_find_first(node, "./math"),
        ctx,
        character(),
        sprintf("the initial assignment for '%s'", var)
      )
    )
  }
  events <- list()
  for (e in qsp_sbml_children(m, "./listOfEvents/event")) {
    eid <- qsp_sbml_attr(e, "id", paste0("event", length(events) + 1L))
    tr <- xml2::xml_find_first(e, "./trigger")
    w <- sprintf("event '%s'", eid)
    asg <- qsp_sbml_children(e, "./listOfEventAssignments/eventAssignment")
    if (!length(asg)) {
      note("event", eid, "ignored", "no event assignments")
      next
    }
    delay <- xml2::xml_find_first(e, "./delay/math")
    prio <- xml2::xml_find_first(e, "./priority/math")
    events[[eid]] <- list(
      id = eid,
      trigger = qsp_sbml_math(
        xml2::xml_find_first(tr, "./math"),
        ctx,
        character(),
        w
      ),
      assignments = stats::setNames(
        vapply(
          asg,
          function(a) {
            qsp_sbml_math(
              xml2::xml_find_first(a, "./math"),
              ctx,
              character(),
              w
            )
          },
          ""
        ),
        vapply(asg, qsp_sbml_attr, "", "variable")
      ),
      delay = if (inherits(delay, "xml_missing")) {
        "0"
      } else {
        qsp_sbml_math(delay, ctx, character(), w)
      },
      priority = if (inherits(prio, "xml_missing")) {
        "0"
      } else {
        qsp_sbml_math(prio, ctx, character(), w)
      },
      # Level 2 events cannot fire at time 0 and are persistent.
      trigger_initial_value = qsp_sbml_bool(tr, "initialValue", TRUE),
      persistent = qsp_sbml_bool(tr, "persistent", TRUE),
      use_values_from_trigger_time = qsp_sbml_bool(
        e,
        "useValuesFromTriggerTime",
        TRUE
      )
    )
  }
  # A constant speciesReference ID used in math is its stoichiometry.
  for (ref in qsp_sbml_children(
    m,
    "./listOfReactions/reaction/*/speciesReference"
  )) {
    sid <- qsp_sbml_attr(ref, "id")
    if (!is.na(sid) && is.null(par[[sid]])) {
      par[[sid]] <- list(
        id = sid,
        label = qsp_sbml_attr(ref, "name"),
        value = qsp_sbml_num(ref, "stoichiometry", 1),
        unit = "1",
        constant = TRUE
      )
    }
  }
  # A reaction ID used in math stands for the reaction rate (SBML): the
  # rate becomes a parameter set by an assignment rule, and the reaction
  # (renamed <id>_reaction) uses it.
  exprs <- c(
    vapply(rules, `[[`, "", "expression"),
    vapply(inits, `[[`, "", "expression"),
    unlist(lapply(events, function(e) {
      c(e$trigger, e$assignments, e$delay, e$priority)
    })),
    vapply(rx, `[[`, "", "rate")
  )
  used <- unique(unlist(lapply(exprs, function(x) all.names(str2lang(x)))))
  for (rid in intersect(names(rx), used)) {
    new_id <- paste0(rid, "_reaction")
    while (new_id %in% c(names(par), names(sp), names(comp), names(rx))) {
      new_id <- paste0(new_id, "_")
    }
    par[[rid]] <- list(
      id = rid,
      label = rx[[rid]]$label,
      value = 0,
      unit = NA_character_,
      constant = FALSE
    )
    rules[[length(rules) + 1L]] <- list(
      kind = "assignmentRule",
      variable = rid,
      expression = rx[[rid]]$rate
    )
    r <- rx[[rid]]
    r$id <- new_id
    r$rate <- rid
    rx[[rid]] <- NULL
    if (!isTRUE(r$empty)) {
      rx[[new_id]] <- r
    }
    note(
      "reaction",
      rid,
      "renamed",
      sprintf(
        "'%s' is used as its rate in expressions; reaction renamed '%s'",
        rid,
        new_id
      )
    )
  }
  for (rid in names(rx)) {
    if (isTRUE(rx[[rid]]$empty)) {
      note("reaction", rid, "ignored", "no reactants or products")
      rx[[rid]] <- NULL
    }
  }
  d$reactions <- rx
  d$parameters <- par
  d$rules <- rules
  d$initial_assignments <- inits
  d$events <- events
  d$ctx <- ctx
  d
}

# --- unit inference ----------------------------------------------------------

# Concentration unit of a species.
qsp_sbml_species_conc <- function(d, s) {
  vol <- d$compartments[[s$compartment]]$unit
  qsp_unit_combine(s$substance, "/", vol)$display
}

# Infers missing parameter units from the equations. Each equation has an
# expected unit (kinetic laws: substance/time; rules and initial
# assignments: the unit of the target; rate rules: the target unit per
# time). The expected unit is pushed down the expression tree: sums pass it
# to every term, a product or quotient with one known operand passes the
# remaining unit to the other, function arguments of exp/log are
# dimensionless, comparisons share the unit of their known side. A
# parameter reached this way gets that unit. Repeated until nothing changes.
qsp_sbml_infer_units <- function(d, parameter_units) {
  for (id in names(parameter_units)) {
    if (!id %in% names(d$parameters)) {
      qsp_sbml_abort(
        sprintf("`parameter_units` names an unknown parameter '%s'.", id),
        id
      )
    }
    d$parameters[[id]]$unit <- parameter_units[[id]]
  }
  unit <- c(
    vapply(d$compartments, `[[`, "", "unit"),
    vapply(d$species, function(s) qsp_sbml_species_conc(d, s), ""),
    vapply(d$parameters, function(p) p$unit, "")
  )
  kinds <- c(
    rep("compartment", length(d$compartments)),
    rep("species", length(d$species)),
    rep("parameter", length(d$parameters))
  )
  amount <- c(
    rep(NA_character_, length(d$compartments)),
    vapply(d$species, `[[`, "", "substance"),
    rep(NA_character_, length(d$parameters))
  )
  unknown <- names(d$parameters)[is.na(unit[names(d$parameters)])]
  inferred <- character()
  conflicts <- character()
  combine <- function(a, op, b) {
    tryCatch(qsp_unit_combine(a, op, b)$display, error = function(e) NULL)
  }
  per_time <- function(u) combine(u, "/", d$time)
  text_of <- function(e) paste(deparse(e, width.cutoff = 500L), collapse = "")
  # Unit of an expression whose symbols are all known (NULL otherwise).
  # Numbers alone take the unit of what they are combined with (D-022), so
  # they never determine a unit: unit_of() is NULL for them.
  is_num <- function(e) {
    length(setdiff(all.names(e, functions = FALSE), "pi")) == 0L
  }
  unit_of <- function(e) {
    syms <- all.names(e, functions = FALSE)
    if (is_num(e) || any(syms %in% unknown)) {
      return(NULL)
    }
    u <- unit
    u[is.na(u)] <- "1"
    tab <- qsp_symbol_table(names(u), kinds, u, amount)
    info <- tryCatch(
      qsp_expr_check(text_of(e), tab, d$time),
      error = function(err) NULL
    )
    if (is.null(info) || isTRUE(info$boolean)) NULL else info$unit
  }
  assign_unit <- function(id, u) {
    if (is.null(u) || !id %in% unknown) {
      return(invisible())
    }
    unit[[id]] <<- u
    unknown <<- setdiff(unknown, id)
    inferred[[id]] <<- u
  }
  push <- function(e, u) {
    if (is.null(u) || length(unknown) == 0L) {
      return(invisible())
    }
    if (is.name(e)) {
      assign_unit(as.character(e), u)
      return(invisible())
    }
    if (!is.call(e)) {
      return(invisible())
    }
    f <- as.character(e[[1]])
    a <- as.list(e)[-1]
    if (f %in% c("+", "-", "(", "min", "max")) {
      for (x in a) {
        push(x, u)
      }
    } else if (f == "*" && length(a) == 2L) {
      ua <- if (is_num(a[[1]])) "1" else unit_of(a[[1]])
      ub <- if (is_num(a[[2]])) "1" else unit_of(a[[2]])
      if (!is.null(ua) && is.null(ub)) {
        push(a[[2]], combine(u, "/", ua))
      }
      if (is.null(ua) && !is.null(ub)) push(a[[1]], combine(u, "/", ub))
    } else if (f == "/" && length(a) == 2L) {
      ua <- if (is_num(a[[1]])) "1" else unit_of(a[[1]])
      ub <- if (is_num(a[[2]])) "1" else unit_of(a[[2]])
      if (is.null(ua) && !is.null(ub)) {
        push(a[[1]], combine(u, "*", ub))
      }
      if (!is.null(ua) && is.null(ub)) push(a[[2]], combine(ua, "/", u))
    } else if (f == "piecewise") {
      for (i in seq_along(a)) {
        if (i %% 2L == 1L || i == length(a)) push(a[[i]], u) else relate(a[[i]])
      }
    } else if (f == "sqrt") {
      push(a[[1]], combine(u, "*", u))
    } else if (f == "pow") {
      push(a[[2]], "1")
      if (is.numeric(a[[2]]) && a[[2]] == 1) push(a[[1]], u)
    }
    if (f %in% c("exp", "log", "log10")) {
      push(a[[1]], "1")
    }
    invisible()
  }
  # Comparisons and logical expressions (no expected unit of their own).
  relate <- function(e) {
    if (!is.call(e)) {
      return(invisible())
    }
    f <- as.character(e[[1]])
    a <- as.list(e)[-1]
    if (f %in% c("&&", "||", "!", "(")) {
      for (x in a) {
        relate(x)
      }
    } else if (f %in% c("<", "<=", ">", ">=", "==", "!=")) {
      ua <- unit_of(a[[1]])
      ub <- unit_of(a[[2]])
      if (!is.null(ua) && is.null(ub)) {
        push(a[[2]], ua)
      }
      if (is.null(ua) && !is.null(ub)) push(a[[1]], ub)
    } else {
      walk(e)
    }
    invisible()
  }
  # Expressions without an expected unit: only function arguments.
  walk <- function(e) {
    if (!is.call(e)) {
      return(invisible())
    }
    f <- as.character(e[[1]])
    a <- as.list(e)[-1]
    if (f %in% c("exp", "log", "log10")) {
      push(a[[1]], "1")
    }
    if (f %in% c("+", "-", "min", "max") && length(a) > 1L) {
      known <- Filter(Negate(is.null), lapply(a, unit_of))
      if (length(known)) {
        for (x in a) {
          push(x, known[[1]])
        }
      }
    }
    if (f %in% c("<", "<=", ">", ">=", "==", "!=")) {
      relate(e)
    }
    for (x in a) {
      walk(x)
    }
  }
  target_unit <- function(var) {
    if (var %in% unknown) {
      return(NULL)
    }
    if (var %in% names(d$species) && d$species[[var]]$hosu) {
      return(d$species[[var]]$substance)
    }
    unit[[var]]
  }
  items <- list()
  add_item <- function(text, target = NULL, expected = NULL, rate = FALSE) {
    items[[length(items) + 1L]] <<- list(
      expr = str2lang(text),
      target = target,
      expected = expected,
      rate = rate
    )
  }
  for (r in d$reactions) {
    add_item(r$rate, expected = per_time(d$substance))
  }
  for (r in d$rules) {
    add_item(r$expression, target = r$variable, rate = r$kind == "rateRule")
  }
  for (r in d$initial_assignments) {
    add_item(r$expression, target = r$variable)
  }
  for (e in d$events) {
    relate(str2lang(e$trigger))
    for (v in names(e$assignments)) {
      add_item(e$assignments[[v]], target = v)
    }
  }
  repeat {
    n_before <- length(unknown)
    for (it in items) {
      if (length(unknown) == 0L) {
        break
      }
      expected <- it$expected
      if (!is.null(it$target)) {
        tu <- target_unit(it$target)
        if (is.null(tu)) {
          # an unknown target defined by a known expression
          u <- unit_of(it$expr)
          if (!is.null(u) && it$rate) {
            u <- combine(u, "*", d$time)
          }
          assign_unit(it$target, u)
          next
        }
        expected <- if (it$rate) per_time(tu) else tu
      }
      push(it$expr, expected)
      walk(it$expr)
    }
    if (length(unknown) == n_before || length(unknown) == 0L) break
  }
  for (id in names(d$parameters)) {
    d$parameters[[id]]$unit <- if (is.na(unit[[id]])) "1" else unit[[id]]
  }
  d$inferred_units <- inferred
  d$unresolved_units <- unknown
  d
}

# --- model construction ------------------------------------------------------

qsp_read_sbml <- function(
  path,
  units = list(),
  parameter_units = character(),
  unit_check = "report"
) {
  qsp_check_choice(unit_check, "unit_check", c("report", "strict"))
  if (!requireNamespace("xml2", quietly = TRUE)) {
    qsp_abort(
      "Reading SBML needs the 'xml2' package.",
      class = "qspforge_backend_error",
      suggestion = "install.packages(\"xml2\")"
    )
  }
  if (!is.character(path) || length(path) != 1L || !file.exists(path)) {
    qsp_sbml_abort(sprintf("File '%s' does not exist.", path))
  }
  d <- qsp_sbml_parse(path, units, unit_check)
  d <- qsp_sbml_infer_units(d, parameter_units)
  label <- function(x) if (is.na(x) || !nzchar(x)) NULL else x
  rebuild <- function(what, expr) {
    tryCatch(expr, qspforge_error = function(e) {
      qsp_abort(
        sprintf(
          "Cannot import SBML %s: %s",
          what,
          conditionMessage_first_line(e)
        ),
        class = class(e)[[1]],
        component = e$component,
        component_id = e$component_id,
        suggestion = e$suggestion
      )
    })
  }
  rate_targets <- vapply(
    Filter(function(r) r$kind == "rateRule", d$rules),
    `[[`,
    "",
    "variable"
  )
  model <- qsp_model(d$name, d$time)
  model$metadata$unit_check <- unit_check
  model$metadata$source <- paste0("SBML Level ", d$level)
  for (c in d$compartments) {
    if (c$id %in% rate_targets) {
      qsp_sbml_abort(
        sprintf(
          "Compartment '%s' has a rate rule; varying volumes are not supported.",
          c$id
        ),
        c$id
      )
    }
    model <- rebuild(
      sprintf("compartment '%s'", c$id),
      add_compartment(model, c$id, c$size, c$unit, label = label(c$label))
    )
  }
  for (s in d$species) {
    model <- rebuild(
      sprintf("species '%s'", s$id),
      add_species(
        model,
        s$id,
        s$compartment,
        s$initial,
        if (s$initial_type == "amount") {
          s$substance
        } else {
          qsp_sbml_species_conc(d, s)
        },
        initial_type = s$initial_type,
        label = label(s$label),
        nonnegative = FALSE,
        boundary = s$boundary
      )
    )
  }
  for (p in d$parameters) {
    if (p$id %in% rate_targets) {
      model <- rebuild(
        sprintf("parameter '%s'", p$id),
        add_state(model, p$id, p$value, p$unit, label = label(p$label))
      )
    } else {
      model <- rebuild(
        sprintf("parameter '%s'", p$id),
        add_parameter(model, p$id, p$value, p$unit, label = label(p$label))
      )
    }
  }
  for (r in d$reactions) {
    model <- rebuild(
      sprintf("reaction '%s'", r$id),
      add_reaction(
        model,
        r$id,
        r$equation,
        rate = r$rate,
        rate_basis = "amount",
        label = label(r$label)
      )
    )
  }
  for (r in d$rules) {
    if (r$kind == "rateRule") {
      basis <- if (r$variable %in% names(d$species)) {
        if (d$species[[r$variable]]$hosu) "amount" else "concentration"
      } else {
        NULL
      }
      model <- rebuild(
        sprintf("rate rule '%s'", r$variable),
        add_ode(model, r$variable, r$expression, basis = basis)
      )
    } else {
      target <- if (r$variable %in% d$ctx$amount_species) {
        paste0("amount(", r$variable, ")")
      } else {
        r$variable
      }
      model <- rebuild(
        sprintf("assignment rule '%s'", r$variable),
        add_rule(model, "assignment", target, r$expression)
      )
    }
  }
  for (r in d$initial_assignments) {
    target <- if (r$variable %in% d$ctx$amount_species) {
      paste0("amount(", r$variable, ")")
    } else {
      r$variable
    }
    model <- rebuild(
      sprintf("initial assignment '%s'", r$variable),
      add_rule(model, "initial", target, r$expression)
    )
  }
  for (e in d$events) {
    asg <- e$assignments
    names(asg) <- ifelse(
      names(asg) %in% d$ctx$amount_species,
      paste0("amount(", names(asg), ")"),
      names(asg)
    )
    delay <- suppressWarnings(as.numeric(e$delay))
    prio <- suppressWarnings(as.numeric(e$priority))
    if (is.na(delay) || is.na(prio)) {
      qsp_sbml_abort(
        sprintf(
          "Event '%s' has a non-constant delay or priority, which is not supported.",
          e$id
        ),
        e$id
      )
    }
    model <- rebuild(
      sprintf("event '%s'", e$id),
      add_event(model, e$id, e$trigger, asg, delay = delay, priority = prio)
    )
    model$events[[e$id]]$trigger_initial_value <- e$trigger_initial_value
    model$events[[e$id]]$persistent <- e$persistent
    model$events[[e$id]]$use_values_from_trigger_time <-
      e$use_values_from_trigger_time
  }
  report <- d$report
  for (id in names(d$inferred_units)) {
    report[nrow(report) + 1L, ] <- list(
      "parameter",
      id,
      "unit inferred",
      d$inferred_units[[id]]
    )
  }
  for (id in d$unresolved_units) {
    report[nrow(report) + 1L, ] <- list(
      "parameter",
      id,
      "unit unknown",
      "no units in the file and none could be inferred; \"1\" used (set it with parameter_units)"
    )
  }
  attr(model, "import_report") <- report
  model
}

#' Import report of an SBML model
#'
#' Lists what [read_model()] changed or assumed while importing an SBML
#' file: placeholders for missing values, promoted local parameters,
#' inferred parameter units and units that could not be determined.
#'
#' @param model A model returned by `read_model(format = "sbml")`.
#' @return A data frame with columns `element`, `id`, `action` and `reason`.
#' @export
import_report <- function(model) {
  qsp_check_model(model)
  r <- attr(model, "import_report")
  if (is.null(r)) {
    r <- data.frame(
      element = character(),
      id = character(),
      action = character(),
      reason = character(),
      stringsAsFactors = FALSE
    )
  }
  r
}

#' Choose how unit mismatches are handled
#'
#' Models built in code use `"strict"` unit checking: every mismatch is an
#' error and units of the same dimension are converted. Models imported from
#' SBML use `"report"` by default: quantities share one unit per dimension,
#' no conversion is made, and mismatches are listed as notes by
#' [validate()] so the model still runs with the numbers of the file.
#'
#' @param model A `qsp_model`.
#' @param mode `"strict"` or `"report"`.
#' @return The modified `qsp_model`.
#' @export
set_unit_check <- function(model, mode = c("strict", "report")) {
  qsp_check_model(model)
  mode <- match.arg(mode)
  model$metadata$unit_check <- mode
  model
}

# Constructs that would change the numbers if ignored are errors, never
# silently dropped.
qsp_sbml_reject_unsupported <- function(root, m) {
  attrs <- xml2::xml_attrs(root)
  # Core SBML has no 'required' attribute: any is a package flag
  # (namespace prefixes may have been stripped).
  req <- attrs[grepl("(^|:)required$", names(attrs))]
  req <- req[tolower(req) == "true"]
  if (length(req)) {
    pkg <- sub(":?required$", "", names(req)[[1]])
    qsp_sbml_abort(sprintf(
      "An SBML package%s is required by this file but not supported.",
      if (nzchar(pkg)) paste0(" ('", pkg, "')") else ""
    ))
  }
  if (!is.na(qsp_sbml_attr(m, "conversionFactor"))) {
    qsp_sbml_abort("Conversion factors are not supported.")
  }
  for (s in qsp_sbml_children(m, "./listOfSpecies/species")) {
    if (!is.na(qsp_sbml_attr(s, "conversionFactor"))) {
      qsp_sbml_abort(
        sprintf(
          "Species '%s' has a conversion factor, which is not supported.",
          qsp_sbml_attr(s, "id")
        ),
        qsp_sbml_attr(s, "id")
      )
    }
  }
  # Variable stoichiometry: a speciesReference id assigned by a rule,
  # initial assignment or event (Level 3).
  ref_ids <- unlist(lapply(
    qsp_sbml_children(
      m,
      "./listOfReactions/reaction/*/speciesReference"
    ),
    qsp_sbml_attr,
    "id"
  ))
  ref_ids <- ref_ids[!is.na(ref_ids)]
  for (ref in qsp_sbml_children(
    m,
    "./listOfReactions/reaction/*/speciesReference"
  )) {
    if (identical(qsp_sbml_attr(ref, "constant"), "false")) {
      qsp_sbml_abort(
        sprintf(
          "Species reference '%s' has a non-constant stoichiometry, which is not supported.",
          qsp_sbml_attr(ref, "id", qsp_sbml_attr(ref, "species"))
        )
      )
    }
  }
  for (r in qsp_sbml_children(m, "./listOfReactions/reaction")) {
    if (identical(tolower(qsp_sbml_attr(r, "fast", "false")), "true")) {
      rid <- qsp_sbml_attr(r, "id")
      qsp_sbml_abort(
        sprintf(
          "Reaction '%s' is a fast reaction, which is not supported.",
          rid
        ),
        rid
      )
    }
  }
  if (length(ref_ids)) {
    targets <- c(
      vapply(
        qsp_sbml_children(m, "./listOfRules/*"),
        qsp_sbml_attr,
        "",
        "variable"
      ),
      vapply(
        qsp_sbml_children(m, "./listOfInitialAssignments/initialAssignment"),
        qsp_sbml_attr,
        "",
        "symbol"
      ),
      vapply(
        qsp_sbml_children(
          m,
          "./listOfEvents/event/listOfEventAssignments/eventAssignment"
        ),
        qsp_sbml_attr,
        "",
        "variable"
      )
    )
    hit <- intersect(ref_ids, targets)
    if (length(hit)) {
      qsp_sbml_abort(
        sprintf(
          "Stoichiometry '%s' is set by a rule or event (variable stoichiometry), which is not supported.",
          hit[[1]]
        ),
        hit[[1]]
      )
    }
  }
  invisible(TRUE)
}
