# Native model files (.qsp.json) (spec 05 §5.1-5.2).

qsp_component_fields <- list(
  compartments = c("volume", "unit", "label"),
  species = c(
    "compartment",
    "initial",
    "unit",
    "initial_type",
    "nonnegative",
    "boundary",
    "label"
  ),
  states = c("initial", "unit", "nonnegative", "label"),
  parameters = c("value", "unit", "label"),
  reactions = c(
    "reaction",
    "rate",
    "forward_rate",
    "reverse_rate",
    "rate_basis",
    "label"
  ),
  odes = c("rhs", "basis"),
  rules = c("type", "target", "expression"),
  events = c(
    "trigger",
    "assignments",
    "delay",
    "priority",
    "trigger_initial_value",
    "persistent",
    "use_values_from_trigger_time"
  ),
  observables = c("expression", "unit", "label")
)

# A function (not a constant) because R files are collated alphabetically and
# qsp_component_collections is defined in model.R.
qsp_top_level_fields <- function() {
  c(
    "schema_version",
    "name",
    "description",
    "time_unit",
    qsp_component_collections,
    "metadata"
  )
}

# Migrations from older schema versions: name = version migrated from,
# value = function(document) returning the next version's document.
qsp_schema_migrations <- list()

#' Write a model to a file
#'
#' Saves a model in the native QSPForge format (`.qsp.json`): UTF-8 JSON with
#' keys in canonical order, two-space indentation and LF line endings, so the
#' same model always gives the same bytes. The model is validated first.
#'
#' @param model A `qsp_model`.
#' @param path File path ending in `.qsp.json` (any path for SBML).
#' @param format `"qsp_json"` (default) or `"sbml"`: SBML Level 3 Version 2
#'   core. Species are written as amounts and all values in one coherent
#'   unit system, because SBML simulators do not convert units. The file is
#'   read back and simulated against `model` before it is written; a
#'   mismatch is an error (needs the xml2 package).
#' @param overwrite If `FALSE` (default), an existing file is an error.
#'
#' @return `path`, invisibly.
#' @export
#' @examples
#' model <- qsp_model("PK", time_unit = "h") |>
#'   add_compartment("central", volume = 3, unit = "L")
#' path <- tempfile(fileext = ".qsp.json")
#' write_model(model, path)
#' identical(read_model(path)$compartments, model$compartments)
write_model <- function(model, path, format = "qsp_json", overwrite = FALSE) {
  qsp_check_model(model)
  qsp_check_io_format(format)
  if (format == "sbml") {
    qsp_check_xml_path(path)
  } else {
    qsp_check_model_path(path)
  }
  qsp_check_flag(overwrite, "overwrite")
  validate(model)
  if (file.exists(path) && !overwrite) {
    qsp_abort(
      sprintf("File '%s' already exists.", path),
      class = "qspforge_io_error",
      suggestion = "Use overwrite = TRUE to replace it."
    )
  }
  text <- if (format == "sbml") {
    paste0(paste(qsp_sbml_export_text(model), collapse = "\n"), "\n")
  } else {
    paste0(qsp_json_pretty(qsp_model_document(model), 0L, ""), "\n")
  }
  dir <- dirname(path)
  if (!dir.exists(dir)) {
    qsp_abort(
      sprintf("Directory '%s' does not exist.", dir),
      class = "qspforge_io_error"
    )
  }
  tmp <- tempfile(pattern = ".qspforge-", tmpdir = dir, fileext = ".tmp")
  on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)
  con <- file(tmp, open = "wb")
  writeBin(charToRaw(enc2utf8(text)), con)
  close(con)
  if (file.exists(path)) {
    unlink(path)
  }
  if (!file.rename(tmp, path)) {
    qsp_abort(
      sprintf("Could not write '%s'.", path),
      class = "qspforge_io_error"
    )
  }
  invisible(path)
}

#' Read a model from a file
#'
#' Reads a model saved by [write_model()] or an SBML file. Native files are
#' checked strictly against the model schema: unknown, missing or duplicated
#' keys and wrong types are errors. Reading a model never evaluates code.
#'
#' SBML Level 2 and Level 3 core models (for example from BioModels) are
#' read with `format = "sbml"` (needs the xml2 package). Function
#' definitions are inlined, local parameters become global parameters
#' named `<reaction>_<parameter>`, rate rules on parameters become states,
#' and kinetic laws are amount/time rates. Units come from the file; where
#' a parameter has none, its unit is inferred from the equations it appears
#' in. [import_report()] lists every assumption, and [validate()] then
#' checks the units of the whole model.
#'
#' @param path File path: ending in `.qsp.json` for native files.
#' @param format `"qsp_json"` (default) or `"sbml"`.
#' @param units SBML only: named list overriding the model-wide default
#'   units, with any of `substance`, `volume` and `time` (for example
#'   `list(time = "day")` for a model whose time is in days but declares
#'   none).
#' @param parameter_units SBML only: named character vector of units for
#'   parameters, used before inference (for example `c(k1 = "1/h")`).
#' @param unit_check SBML only. `"report"` (default): numbers are used as
#'   written in the file, as SBML simulators do. Every quantity takes the
#'   model-wide unit of its dimension (declared units that differ are listed
#'   in [import_report()]), and unit mismatches are reported as notes by
#'   [validate()] instead of stopping the simulation. `"strict"`: declared
#'   units are kept, converted where needed, and mismatches are errors, as
#'   for models built in code. See [set_unit_check()].
#'
#' @return A `qsp_model`.
#' @export
read_model <- function(
  path,
  format = "qsp_json",
  units = list(),
  parameter_units = character(),
  unit_check = "report"
) {
  qsp_check_choice(format, "format", c("qsp_json", "sbml"))
  if (format == "sbml") {
    return(qsp_read_sbml(
      path,
      units = units,
      parameter_units = parameter_units,
      unit_check = unit_check
    ))
  }
  qsp_check_model_path(path)
  if (!file.exists(path)) {
    qsp_abort(
      sprintf("File '%s' does not exist.", path),
      class = "qspforge_io_error"
    )
  }
  bytes <- readBin(path, "raw", n = file.size(path))
  if (
    length(bytes) >= 3L && identical(bytes[1:3], as.raw(c(0xef, 0xbb, 0xbf)))
  ) {
    qsp_abort(
      "The file starts with a byte-order mark; save it as UTF-8 without BOM.",
      class = "qspforge_io_error"
    )
  }
  if (any(bytes == as.raw(0))) {
    qsp_abort("The file contains NUL bytes.", class = "qspforge_io_error")
  }
  text <- rawToChar(bytes)
  Encoding(text) <- "UTF-8"
  if (!validUTF8(text)) {
    qsp_abort("The file is not valid UTF-8.", class = "qspforge_io_error")
  }
  doc <- tryCatch(
    jsonlite::parse_json(text, simplifyVector = FALSE),
    error = function(e) {
      qsp_abort(
        sprintf("The file is not valid JSON: %s", conditionMessage(e)),
        class = "qspforge_io_error"
      )
    }
  )
  qsp_check_duplicate_keys(doc, "")
  doc <- qsp_migrate_document(doc)
  qsp_model_from_document(doc)
}

qsp_check_io_format <- function(format) {
  qsp_check_choice(format, "format", c("qsp_json", "sbml"))
  invisible(format)
}

qsp_check_xml_path <- function(path) {
  if (
    !is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)
  ) {
    qsp_abort("`path` must be a single file path.", class = "qspforge_io_error")
  }
  invisible(path)
}

qsp_check_model_path <- function(path) {
  if (
    !is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)
  ) {
    qsp_abort("`path` must be a single file path.", class = "qspforge_io_error")
  }
  if (!grepl("\\.qsp\\.json$", path)) {
    qsp_abort(
      sprintf("Native model files must end in '.qsp.json': '%s'.", path),
      class = "qspforge_io_error"
    )
  }
  invisible(path)
}

# --- deterministic pretty printing -------------------------------------------

qsp_json_pretty <- function(x, indent, path) {
  pad <- function(n) strrep(" ", n)
  if (is.list(x)) {
    nms <- names(x)
    if (length(x) == 0L) {
      return("{}")
    }
    if (!is.null(nms)) {
      ord <- qsp_utf16_order(nms)
      members <- vapply(
        ord,
        function(i) {
          paste0(
            pad(indent + 2L),
            qsp_json_string(nms[[i]]),
            ": ",
            qsp_json_pretty(x[[i]], indent + 2L, paste0(path, "/", nms[[i]]))
          )
        },
        ""
      )
      return(paste0(
        "{\n",
        paste(members, collapse = ",\n"),
        "\n",
        pad(indent),
        "}"
      ))
    }
    items <- vapply(
      seq_along(x),
      function(i) {
        paste0(
          pad(indent + 2L),
          qsp_json_pretty(x[[i]], indent + 2L, paste0(path, "/", i - 1L))
        )
      },
      ""
    )
    return(paste0(
      "[\n",
      paste(items, collapse = ",\n"),
      "\n",
      pad(indent),
      "]"
    ))
  }
  qsp_json_value(x, path)
}

# --- strict reading ----------------------------------------------------------

qsp_check_duplicate_keys <- function(x, path) {
  if (is.list(x)) {
    nms <- names(x)
    if (!is.null(nms)) {
      if (anyDuplicated(nms)) {
        key <- nms[anyDuplicated(nms)]
        qsp_abort(
          sprintf("Duplicate key '%s' at '%s'.", key, path %||% "/"),
          class = "qspforge_io_error",
          component = paste0(path, "/", key)
        )
      }
      for (i in seq_along(x)) {
        qsp_check_duplicate_keys(x[[i]], paste0(path, "/", nms[[i]]))
      }
    } else {
      for (i in seq_along(x)) {
        qsp_check_duplicate_keys(x[[i]], paste0(path, "/", i - 1L))
      }
    }
  }
  invisible(NULL)
}

qsp_io_fail <- function(path, message) {
  qsp_abort(
    sprintf("Invalid model file at '%s': %s", path, message),
    class = "qspforge_io_error",
    component = path
  )
}

qsp_check_keys <- function(obj, expected, path) {
  if (!is.list(obj) || (length(obj) > 0L && is.null(names(obj)))) {
    qsp_io_fail(path, "expected an object.")
  }
  keys <- names(obj) %||% character()
  unknown <- setdiff(keys, expected)
  if (length(unknown) > 0L) {
    qsp_io_fail(paste0(path, "/", unknown[1]), "unknown key.")
  }
  missing <- setdiff(expected, keys)
  if (length(missing) > 0L) {
    qsp_io_fail(paste0(path, "/", missing[1]), "missing key.")
  }
  invisible(obj)
}

qsp_doc_string <- function(x, path, nullable = FALSE) {
  if (is.null(x) && nullable) {
    return(NULL)
  }
  if (!is.character(x) || length(x) != 1L) {
    qsp_io_fail(
      path,
      if (nullable) {
        "expected a string or null."
      } else {
        "expected a string."
      }
    )
  }
  x
}

qsp_doc_number <- function(x, path) {
  if (!is.numeric(x) || length(x) != 1L) {
    qsp_io_fail(path, "expected a number.")
  }
  as.double(x)
}

qsp_doc_flag <- function(x, path) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    qsp_io_fail(path, "expected true or false.")
  }
  x
}

qsp_migrate_document <- function(doc) {
  if (!is.list(doc) || is.null(names(doc))) {
    qsp_io_fail("/", "expected an object at the top level.")
  }
  version <- doc$schema_version
  if (!is.character(version) || length(version) != 1L) {
    qsp_io_fail("/schema_version", "expected a string.")
  }
  repeat {
    if (identical(version, qsp_schema_version)) {
      return(doc)
    }
    if (version %in% names(qsp_schema_migrations)) {
      doc <- qsp_schema_migrations[[version]](doc)
      version <- doc$schema_version
      next
    }
    newer <- tryCatch(
      package_version(version) > package_version(qsp_schema_version),
      error = function(e) NA
    )
    if (isTRUE(newer)) {
      qsp_abort(
        sprintf(
          "The file uses model schema %s, which is newer than the schema %s supported by this version of qspforge.",
          version,
          qsp_schema_version
        ),
        class = "qspforge_io_error",
        component = "/schema_version",
        suggestion = "Upgrade qspforge to read this file."
      )
    }
    qsp_io_fail(
      "/schema_version",
      sprintf("unsupported schema version '%s'.", version)
    )
  }
}

# Rebuilds a model through the public constructors so that read models obey
# exactly the same rules as models built in code.
qsp_model_from_document <- function(doc) {
  qsp_check_keys(doc, qsp_top_level_fields(), "")
  name <- qsp_doc_string(doc$name, "/name")
  time_unit <- qsp_doc_string(doc$time_unit, "/time_unit")
  description <- qsp_doc_string(
    doc$description,
    "/description",
    nullable = TRUE
  )
  for (collection in qsp_component_collections) {
    obj <- doc[[collection]]
    if (!is.list(obj) || (length(obj) > 0L && is.null(names(obj)))) {
      qsp_io_fail(paste0("/", collection), "expected an object.")
    }
    for (key in names(obj)) {
      qsp_check_keys(
        obj[[key]],
        qsp_component_fields[[collection]],
        paste0("/", collection, "/", key)
      )
    }
  }
  if (
    !is.list(doc$metadata) ||
      (length(doc$metadata) > 0L && is.null(names(doc$metadata)))
  ) {
    qsp_io_fail("/metadata", "expected an object.")
  }

  rebuild <- function(path, expr) {
    tryCatch(expr, qspforge_error = function(e) {
      if (inherits(e, "qspforge_io_error")) {
        stop(e)
      }
      qsp_abort(
        sprintf(
          "Invalid model file at '%s': %s",
          path,
          conditionMessage_first_line(e)
        ),
        class = "qspforge_io_error",
        component = path,
        suggestion = e$suggestion
      )
    })
  }

  model <- rebuild("/", qsp_model(name, time_unit, description))
  p <- function(collection, key, field) {
    paste0("/", collection, "/", key, "/", field)
  }
  sorted <- function(obj) {
    names(obj)[qsp_utf16_order(names(obj) %||% character())]
  }

  for (id in sorted(doc$compartments)) {
    c <- doc$compartments[[id]]
    model <- rebuild(
      paste0("/compartments/", id),
      add_compartment(
        model,
        id,
        volume = qsp_doc_number(c$volume, p("compartments", id, "volume")),
        unit = qsp_doc_string(c$unit, p("compartments", id, "unit")),
        label = qsp_doc_string(c$label, p("compartments", id, "label"), TRUE)
      )
    )
  }
  for (id in sorted(doc$species)) {
    s <- doc$species[[id]]
    model <- rebuild(
      paste0("/species/", id),
      add_species(
        model,
        id,
        compartment = qsp_doc_string(
          s$compartment,
          p("species", id, "compartment")
        ),
        initial = qsp_doc_number(s$initial, p("species", id, "initial")),
        unit = qsp_doc_string(s$unit, p("species", id, "unit")),
        initial_type = qsp_doc_string(
          s$initial_type,
          p("species", id, "initial_type")
        ),
        label = qsp_doc_string(s$label, p("species", id, "label"), TRUE),
        nonnegative = qsp_doc_flag(
          s$nonnegative,
          p("species", id, "nonnegative")
        ),
        boundary = qsp_doc_flag(s$boundary, p("species", id, "boundary"))
      )
    )
  }
  for (id in sorted(doc$states)) {
    s <- doc$states[[id]]
    model <- rebuild(
      paste0("/states/", id),
      add_state(
        model,
        id,
        initial = qsp_doc_number(s$initial, p("states", id, "initial")),
        unit = qsp_doc_string(s$unit, p("states", id, "unit")),
        nonnegative = qsp_doc_flag(
          s$nonnegative,
          p("states", id, "nonnegative")
        ),
        label = qsp_doc_string(s$label, p("states", id, "label"), TRUE)
      )
    )
  }
  for (id in sorted(doc$parameters)) {
    x <- doc$parameters[[id]]
    model <- rebuild(
      paste0("/parameters/", id),
      add_parameter(
        model,
        id,
        value = qsp_doc_number(x$value, p("parameters", id, "value")),
        unit = qsp_doc_string(x$unit, p("parameters", id, "unit")),
        label = qsp_doc_string(x$label, p("parameters", id, "label"), TRUE)
      )
    )
  }
  for (id in sorted(doc$reactions)) {
    r <- doc$reactions[[id]]
    model <- rebuild(
      paste0("/reactions/", id),
      add_reaction(
        model,
        id,
        reaction = qsp_doc_string(r$reaction, p("reactions", id, "reaction")),
        rate = qsp_doc_string(r$rate, p("reactions", id, "rate"), TRUE),
        forward_rate = qsp_doc_string(
          r$forward_rate,
          p("reactions", id, "forward_rate"),
          TRUE
        ),
        reverse_rate = qsp_doc_string(
          r$reverse_rate,
          p("reactions", id, "reverse_rate"),
          TRUE
        ),
        rate_basis = qsp_doc_string(
          r$rate_basis,
          p("reactions", id, "rate_basis")
        ),
        label = qsp_doc_string(r$label, p("reactions", id, "label"), TRUE)
      )
    )
  }
  for (target in sorted(doc$odes)) {
    o <- doc$odes[[target]]
    model <- rebuild(
      paste0("/odes/", target),
      add_ode(
        model,
        target,
        rhs = qsp_doc_string(o$rhs, p("odes", target, "rhs")),
        basis = qsp_doc_string(o$basis, p("odes", target, "basis"), TRUE)
      )
    )
  }
  for (key in sorted(doc$rules)) {
    r <- doc$rules[[key]]
    target <- qsp_doc_string(r$target, p("rules", key, "target"))
    model <- rebuild(
      paste0("/rules/", key),
      add_rule(
        model,
        type = qsp_doc_string(r$type, p("rules", key, "type")),
        target = target,
        expression = qsp_doc_string(r$expression, p("rules", key, "expression"))
      )
    )
    if (!key %in% names(model$rules)) {
      qsp_io_fail(
        paste0("/rules/", key),
        sprintf("the key must be the ID of the target '%s'.", target)
      )
    }
  }
  for (id in sorted(doc$events)) {
    e <- doc$events[[id]]
    a <- e$assignments
    if (!is.list(a) || length(a) == 0L || is.null(names(a))) {
      qsp_io_fail(
        p("events", id, "assignments"),
        "expected a non-empty object."
      )
    }
    assignments <- vapply(
      names(a),
      function(t) {
        qsp_doc_string(a[[t]], paste0(p("events", id, "assignments"), "/", t))
      },
      ""
    )
    model <- rebuild(
      paste0("/events/", id),
      add_event(
        model,
        id,
        trigger = qsp_doc_string(e$trigger, p("events", id, "trigger")),
        assignments = assignments,
        delay = qsp_doc_number(e$delay, p("events", id, "delay")),
        priority = qsp_doc_number(e$priority, p("events", id, "priority"))
      )
    )
    for (flag in c(
      "trigger_initial_value",
      "persistent",
      "use_values_from_trigger_time"
    )) {
      model$events[[id]][[flag]] <- qsp_doc_flag(
        e[[flag]],
        p("events", id, flag)
      )
    }
  }
  for (id in sorted(doc$observables)) {
    o <- doc$observables[[id]]
    model <- rebuild(
      paste0("/observables/", id),
      add_observable(
        model,
        id,
        expression = qsp_doc_string(
          o$expression,
          p("observables", id, "expression")
        ),
        unit = qsp_doc_string(o$unit, p("observables", id, "unit")),
        label = qsp_doc_string(o$label, p("observables", id, "label"), TRUE)
      )
    )
  }
  model$metadata <- doc$metadata
  qsp_check_metadata(model$metadata, "/metadata")
  model
}

# Metadata may hold any JSON except numbers that are not finite (impossible
# in JSON) — strings, numbers, booleans, null, objects and arrays.
qsp_check_metadata <- function(x, path) {
  if (is.list(x)) {
    nms <- names(x)
    for (i in seq_along(x)) {
      qsp_check_metadata(
        x[[i]],
        paste0(path, "/", if (is.null(nms)) i - 1L else nms[[i]])
      )
    }
    return(invisible(NULL))
  }
  if (
    is.null(x) ||
      (length(x) == 1L &&
        (is.character(x) || is.numeric(x) || is.logical(x)))
  ) {
    return(invisible(NULL))
  }
  qsp_io_fail(path, "unsupported metadata value.")
}
