# Canonical JSON (RFC 8785, JSON Canonicalization Scheme) used for the
# deterministic .qsp.json model files (spec 05 §5.2, D-152).
#
# R values are mapped to JSON as follows (and nothing else is accepted):
#   NULL                      -> null
#   character(1)              -> string
#   numeric(1) (finite)       -> number (ECMAScript formatting)
#   logical(1) (not NA)       -> true / false
#   named list (incl. empty)  -> object (keys sorted by UTF-16 code units)
#   unnamed list              -> array
# Empty lists are objects: every list in a model document is a map.

qsp_json_value <- function(x, path) {
  if (is.null(x)) {
    return("null")
  }
  if (is.list(x)) {
    nms <- names(x)
    if (length(x) == 0L || !is.null(nms)) {
      return(qsp_json_object(x, path))
    }
    return(paste0(
      "[",
      paste(
        vapply(
          seq_along(x),
          function(i) {
            qsp_json_value(x[[i]], paste0(path, "/", i - 1L))
          },
          ""
        ),
        collapse = ","
      ),
      "]"
    ))
  }
  if (length(x) != 1L) {
    qsp_abort(
      sprintf(
        "Cannot write a vector of length %d to JSON at '%s'.",
        length(x),
        path
      ),
      class = "qspforge_io_error",
      component = path
    )
  }
  if (is.character(x)) {
    if (is.na(x)) {
      qsp_abort(
        sprintf("Missing string at '%s'.", path),
        class = "qspforge_io_error",
        component = path
      )
    }
    return(qsp_json_string(x))
  }
  if (is.logical(x)) {
    if (is.na(x)) {
      qsp_abort(
        sprintf("Missing logical value at '%s'.", path),
        class = "qspforge_io_error",
        component = path
      )
    }
    return(if (x) "true" else "false")
  }
  if (is.numeric(x)) {
    return(qsp_jcs_number(x))
  }
  qsp_abort(
    sprintf("Unsupported value of type '%s' at '%s'.", typeof(x), path),
    class = "qspforge_io_error",
    component = path
  )
}

qsp_json_object <- function(x, path) {
  keys <- names(x) %||% character()
  if (anyNA(keys) || any(keys == "")) {
    qsp_abort(
      sprintf("Object at '%s' has an empty key.", path),
      class = "qspforge_io_error",
      component = path
    )
  }
  if (anyDuplicated(keys)) {
    qsp_abort(
      sprintf(
        "Object at '%s' has the duplicate key '%s'.",
        path,
        keys[anyDuplicated(keys)]
      ),
      class = "qspforge_io_error",
      component = path
    )
  }
  ord <- qsp_utf16_order(keys)
  members <- vapply(
    ord,
    function(i) {
      paste0(
        qsp_json_string(keys[[i]]),
        ":",
        qsp_json_value(x[[i]], paste0(path, "/", keys[[i]]))
      )
    },
    ""
  )
  paste0("{", paste(members, collapse = ","), "}")
}

# JCS string escaping: '"' and '\' escaped, U+0000-U+001F as \b \t \n \f \r
# or \u00xx (lowercase hex); everything else literal UTF-8.
qsp_json_string <- function(x) {
  x <- enc2utf8(x)
  cps <- utf8ToInt(x)
  if (anyNA(cps)) {
    qsp_abort("String is not valid UTF-8.", class = "qspforge_io_error")
  }
  out <- character(length(cps))
  for (i in seq_along(cps)) {
    cp <- cps[[i]]
    out[[i]] <- if (cp == 0x22) {
      "\\\""
    } else if (cp == 0x5c) {
      "\\\\"
    } else if (cp == 0x08) {
      "\\b"
    } else if (cp == 0x09) {
      "\\t"
    } else if (cp == 0x0a) {
      "\\n"
    } else if (cp == 0x0c) {
      "\\f"
    } else if (cp == 0x0d) {
      "\\r"
    } else if (cp < 0x20) {
      sprintf("\\u%04x", cp)
    } else {
      intToUtf8(cp)
    }
  }
  paste0("\"", paste(out, collapse = ""), "\"")
}

# Order of strings by their UTF-16 code units (RFC 8785 §3.2.3).
qsp_utf16_order <- function(keys) {
  units <- lapply(keys, function(k) {
    cps <- utf8ToInt(enc2utf8(k))
    unlist(lapply(cps, function(cp) {
      if (cp < 0x10000) {
        cp
      } else {
        v <- cp - 0x10000
        c(0xD800 + v %/% 0x400, 0xDC00 + v %% 0x400)
      }
    }))
  })
  less <- function(a, b) {
    n <- min(length(a), length(b))
    for (i in seq_len(n)) {
      if (a[[i]] != b[[i]]) return(a[[i]] < b[[i]])
    }
    length(a) < length(b)
  }
  idx <- seq_along(keys)
  # Insertion sort is adequate for the small objects in model documents.
  if (length(idx) > 1L) {
    for (i in 2:length(idx)) {
      j <- i
      while (j > 1L && less(units[[idx[[j]]]], units[[idx[[j - 1L]]]])) {
        tmp <- idx[[j]]
        idx[[j]] <- idx[[j - 1L]]
        idx[[j - 1L]] <- tmp
        j <- j - 1L
      }
    }
  }
  idx
}

# RFC 8785 canonical JSON text of an R value.
qsp_canonical_json <- function(x) {
  qsp_json_value(x, "")
}

# The model document: the model as a plain named list with every field
# present (spec 05 §5.1.2).
qsp_model_document <- function(model) {
  doc <- unclass(model)
  doc[c(
    "schema_version",
    "name",
    "description",
    "time_unit",
    qsp_component_collections,
    "metadata"
  )]
}
