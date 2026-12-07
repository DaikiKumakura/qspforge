# SBML semantic test suite conformance for qspforge.
#
# Usage: Rscript run.R <semantic dir> <out.csv> [first last]
# Suite: https://github.com/sbmlteam/sbml-test-suite/releases/tag/3.5.0
# (semantic_tests_v3.5.0.zip, SHA-256
# 523bed258b384f761da211c233c5b4a7f28cd6cc2197ff709c6e253a6eacea77).
# Each case is read from its newest Level 3/Level 2 file and simulated with
# rtol 1e-10, atol 1e-14. A case passes when every value satisfies
# |sim - expected| <= absolute + relative * |expected| (suite settings).
# Status:
#   pass, fail             numbers compared
#   unsupported            qspforge stops with a reason (never silent)
#   import_error, sim_error  other errors
#   skipped                no numeric results, or random-order events
suppressMessages(library(qspforge))
a <- commandArgs(TRUE)
dir <- a[1]
out <- a[2]
cases <- sort(list.files(dir, pattern = "^[0-9]{5}$"))
if (length(a) >= 4) {
  n <- as.integer(cases)
  cases <- cases[n >= as.integer(a[3]) & n <= as.integer(a[4])]
}
kv <- function(f) {
  l <- readLines(f, warn = FALSE)
  l <- l[grepl(":", l)]
  stats::setNames(trimws(sub("^[^:]*:", "", l)), trimws(sub(":.*", "", l)))
}
split_ <- function(x) {
  x <- trimws(strsplit(x, ",")[[1]])
  x[nzchar(x)]
}
unsupported_pattern <- paste(
  "not supported|Unsupported SBML|only volumes are supported",
  "this name is reserved|have the same priority and both assign",
  "must be numeric, not a condition|must be a condition",
  sep = "|"
)
run_case <- function(id) {
  cd <- file.path(dir, id)
  st <- kv(file.path(cd, paste0(id, "-settings.txt")))
  m <- kv(file.path(cd, paste0(id, "-model.m")))
  tags <- paste(m[["componentTags"]], "|", m[["testTags"]])
  f <- NA_character_
  for (v in c("l3v2", "l3v1", "l2v5", "l2v4")) {
    p <- file.path(cd, sprintf("%s-sbml-%s.xml", id, v))
    if (file.exists(p)) {
      f <- p
      break
    }
  }
  row <- function(status, msg = "", err = NA_real_) {
    data.frame(
      case = id,
      status = status,
      max_excess = err,
      message = substr(gsub("[\r\n]+", " ", msg), 1, 200),
      tags = tags,
      file = if (is.na(f)) "" else basename(f),
      stringsAsFactors = FALSE
    )
  }
  if (is.na(f)) {
    return(row("skipped", "no Level 2/3 file"))
  }
  if (grepl("RandomEventExecution", tags)) {
    return(row("skipped", "events in random order"))
  }
  num <- function(x) suppressWarnings(as.numeric(trimws(x)))
  t0 <- num(st[["start"]])
  dur <- num(st[["duration"]])
  steps <- num(st[["steps"]])
  if (!is.finite(t0 + dur + steps)) {
    return(row("skipped", "no numeric results"))
  }
  times <- seq(t0, t0 + dur, length.out = steps + 1L)
  vars <- split_(st[["variables"]])
  amt <- split_(st[["amount"]])
  expected <- utils::read.csv(
    file.path(cd, paste0(id, "-results.csv")),
    check.names = FALSE
  )
  names(expected) <- trimws(names(expected))
  classify <- function(e, other) {
    msg <- conditionMessage(e)
    row(if (grepl(unsupported_pattern, msg)) "unsupported" else other, msg)
  }
  model <- tryCatch(
    suppressWarnings(read_model(f, format = "sbml")),
    error = function(e) e
  )
  if (inherits(model, "error")) {
    return(classify(model, "import_error"))
  }
  outs <- ifelse(
    vars %in% amt & vars %in% names(model$species),
    paste0("amount(", vars, ")"),
    vars
  )
  sim <- tryCatch(
    suppressWarnings(as.data.frame(simulate(
      model,
      times = times,
      outputs = outs,
      rtol = 1e-10,
      atol = 1e-14
    ))),
    error = function(e) e
  )
  if (inherits(sim, "error")) {
    return(classify(sim, "sim_error"))
  }
  sim <- sim[!duplicated(sim$time, fromLast = TRUE), , drop = FALSE]
  if (nrow(sim) != length(times)) {
    return(row("sim_error", "time grid mismatch"))
  }
  abs_tol <- num(st[["absolute"]])
  rel_tol <- num(st[["relative"]])
  worst <- -Inf
  for (k in seq_along(vars)) {
    e <- expected[[vars[k]]]
    s <- as.numeric(sim[[outs[k]]])
    ex <- abs(s - e) - (abs_tol + rel_tol * abs(e))
    ex[(is.nan(e) & is.nan(s)) | (is.infinite(e) & e == s)] <- -Inf
    worst <- max(worst, ex)
  }
  if (is.na(worst)) {
    return(row("fail", "NA in comparison"))
  }
  row(if (worst <= 0) "pass" else "fail", "", worst)
}
res <- do.call(rbind, lapply(cases, run_case))
utils::write.csv(res, out, row.names = FALSE)
print(table(res$status))
