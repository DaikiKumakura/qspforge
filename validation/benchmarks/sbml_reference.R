# Independent reference for SBML benchmarks: converts the SBML file to an
# rxode2 model with a small MathML translator written here (it does not use
# qspforge's SBML import), then integrates it with rxode2 (LSODA).
# Supports what the benchmark models use: constant compartments, species with
# initial concentrations, global and local parameters, assignment rules,
# reactions with mass-action or rate-law kinetics. Anything else stops.

mathml_to_infix <- function(node) {
  nm <- xml2::xml_name(node)
  if (nm == "math") {
    return(mathml_to_infix(xml2::xml_children(node)[[1]]))
  }
  if (nm == "ci") {
    return(trimws(xml2::xml_text(node)))
  }
  if (nm == "cn") {
    type <- xml2::xml_attr(node, "type")
    if (!is.na(type) && type == "e-notation") {
      parts <- trimws(xml2::xml_text(xml2::xml_children(node)))
      txt <- trimws(strsplit(xml2::xml_text(node), "\\s+")[[1]])
      return(sprintf("(%se%s)", txt[1], txt[length(txt)]))
    }
    return(sprintf("(%s)", trimws(xml2::xml_text(node))))
  }
  if (nm == "apply") {
    kids <- xml2::xml_children(node)
    op <- xml2::xml_name(kids[[1]])
    args <- vapply(kids[-1], mathml_to_infix, character(1))
    bin <- c(plus = "+", minus = "-", times = "*", divide = "/", power = "^")
    if (op %in% names(bin)) {
      if (op == "minus" && length(args) == 1L) {
        return(sprintf("(-%s)", args))
      }
      return(sprintf(
        "(%s)",
        paste(args, collapse = paste0(" ", bin[[op]], " "))
      ))
    }
    fun <- c(exp = "exp", ln = "log", root = "sqrt", abs = "abs")
    if (op %in% names(fun)) {
      return(sprintf("%s(%s)", fun[[op]], args[1]))
    }
    stop("Unsupported MathML operator: ", op)
  }
  stop("Unsupported MathML element: ", nm)
}

sbml_reference_model <- function(path) {
  x <- xml2::read_xml(path)
  xml2::xml_ns_strip(x)
  q <- function(xpath, from = x) xml2::xml_find_all(from, xpath)
  comps <- q("//listOfCompartments/compartment")
  vols <- stats::setNames(
    as.numeric(xml2::xml_attr(comps, "size")),
    xml2::xml_attr(comps, "id")
  )
  if (anyNA(vols)) {
    stop("Every compartment needs a constant size.")
  }
  sp <- q("//listOfSpecies/species")
  sp_id <- xml2::xml_attr(sp, "id")
  init <- as.numeric(xml2::xml_attr(sp, "initialConcentration"))
  amt <- as.numeric(xml2::xml_attr(sp, "initialAmount"))
  sp_comp <- xml2::xml_attr(sp, "compartment")
  init[is.na(init)] <- amt[is.na(init)] / vols[sp_comp[is.na(init)]]
  boundary <- xml2::xml_attr(sp, "boundaryCondition") %in% "true"
  gp <- q("//model/listOfParameters/parameter")
  params <- stats::setNames(
    as.numeric(xml2::xml_attr(gp, "value")),
    xml2::xml_attr(gp, "id")
  )
  params[names(vols)] <- vols
  rules <- character()
  for (r in q("//listOfRules/*")) {
    if (xml2::xml_name(r) != "assignmentRule") {
      stop("Only assignment rules are supported.")
    }
    rules <- c(
      rules,
      sprintf(
        "%s = %s;",
        xml2::xml_attr(r, "variable"),
        mathml_to_infix(q("math", r)[[1]])
      )
    )
  }
  rate_lines <- character()
  deriv <- stats::setNames(rep("", length(sp_id)), sp_id)
  for (rx in q("//listOfReactions/reaction")) {
    rid <- xml2::xml_attr(rx, "id")
    law <- q("kineticLaw", rx)[[1]]
    expr <- mathml_to_infix(q("math", law)[[1]])
    lp <- q(
      "listOfParameters/parameter|listOfLocalParameters/localParameter",
      law
    )
    for (j in seq_along(lp)) {
      lid <- xml2::xml_attr(lp[[j]], "id")
      new <- paste0(rid, "_", lid)
      expr <- gsub(paste0("\\b", lid, "\\b"), new, expr, perl = TRUE)
      params[[new]] <- as.numeric(xml2::xml_attr(lp[[j]], "value"))
    }
    rate_lines <- c(rate_lines, sprintf("v_%s = %s;", rid, expr))
    add <- function(refs, sign) {
      for (s in refs) {
        sid <- xml2::xml_attr(s, "species")
        st <- xml2::xml_attr(s, "stoichiometry")
        st <- if (is.na(st)) "1" else st
        deriv[[sid]] <<- paste0(
          deriv[[sid]],
          sprintf(" %s %s * v_%s", sign, st, rid)
        )
      }
    }
    add(q("listOfReactants/speciesReference", rx), "-")
    add(q("listOfProducts/speciesReference", rx), "+")
  }
  # Rate laws are in amount/time; species are concentrations in their compartment.
  odes <- vapply(
    sp_id,
    function(s) {
      rhs <- if (boundary[match(s, sp_id)] || deriv[[s]] == "") {
        "0"
      } else {
        sprintf("(%s) / %s", deriv[[s]], sp_comp[match(s, sp_id)])
      }
      sprintf("d/dt(%s) = %s;", s, rhs)
    },
    character(1)
  )
  list(
    code = paste(c(rules, rate_lines, odes), collapse = "\n"),
    params = params,
    init = stats::setNames(init, sp_id),
    species = sp_id
  )
}

sbml_reference_simulate <- function(path, times) {
  ref <- sbml_reference_model(path)
  mod <- rxode2::rxode2(ref$code)
  keep <- intersect(names(ref$params), mod$params)
  out <- rxode2::rxSolve(
    mod,
    params = ref$params[keep],
    inits = ref$init,
    events = rxode2::et(times),
    atol = 1e-14,
    rtol = 1e-12,
    maxsteps = 1e7,
    returnType = "data.frame"
  )
  out[, c("time", ref$species)]
}
