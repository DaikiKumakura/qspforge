# NONMEM-style event data (one table of doses, observations and covariates).

#' Read a NONMEM-style data set
#'
#' Converts a data frame in the event-record format used by NONMEM, nlmixr2
#' and mrgsolve into the pieces qspforge uses: per-subject doses, long-format
#' observations for [fit()], and per-subject covariate values.
#'
#' @param data A data frame. Column names are matched case-insensitively.
#'   Required: `ID` (whole numbers), `TIME` (`>= 0`), `CMT` and, for dose
#'   rows, `AMT`. Optional: `EVID` (0 observation, 1 dose, 2 other; without
#'   it a row with `AMT > 0` is a dose), `DV`, `MDV` (1 skips an observation
#'   row), `RATE` (0 bolus, `> 0` infusion rate in amount per time unit),
#'   `II` and `ADDL` (repeated doses), `SS` (must be 0), `LLOQ` (lower limit
#'   of quantification, passed to [fit()]). Other columns are ignored unless
#'   named in `covariates`.
#' @param compartments Named character vector mapping each `CMT` value used
#'   by a dose row to the ID of the dosed species, e.g.
#'   `c("1" = "Depot", "2" = "Drug")`.
#' @param amount_unit Unit of `AMT` (and of `RATE` per time unit), e.g.
#'   `"mg"`.
#' @param observables Named character vector mapping each `CMT` value used
#'   by an observation row to an output name. Defaults to `compartments`.
#' @param dv_unit `NULL` (DV is in the unit of the output) or the unit of
#'   `DV` and `LLOQ`, converted by [fit()].
#' @param covariates Character vector of columns to carry as per-subject
#'   parameter values (names as in the model, matched exactly after the
#'   case-insensitive column lookup). Values must be constant within a
#'   subject; time-varying covariates are not supported.
#'
#' @details Times are in the model's time unit. `EVID` 3 and 4 (reset) and
#'   steady-state doses (`SS != 0`) are errors, as are `RATE` -1 and -2
#'   (modelled rate or duration). Bioavailability and lag belong to
#'   [dose()] or the model, not to the data. A subject without
#'   observations is kept for simulation but contributes nothing to a fit.
#'
#' @return A `qsp_nonmem` object: a list with `doses` (named by subject ID,
#'   each a list of [dose()] objects, suitable for `dose =` in
#'   [simulate()] of a population and in [fit()]), `observations` (data
#'   frame with `id`, `time`, `observable`, `value` and, when present,
#'   `lloq` and `unit`) and `covariates` (data frame with `id` and one
#'   column per covariate, suitable for [population()] and `covariates =`
#'   in [fit()]).
#' @export
#' @examples
#' nm <- data.frame(
#'   ID = c(1, 1, 1, 2, 2, 2), TIME = c(0, 2, 8, 0, 2, 8),
#'   EVID = c(1, 0, 0, 1, 0, 0), AMT = c(100, 0, 0, 200, 0, 0),
#'   CMT = 1, DV = c(NA, 25, 9, NA, 48, 20), WT = c(60, 60, 60, 85, 85, 85)
#' )
#' d <- nonmem_data(nm, compartments = c("1" = "Drug"), amount_unit = "mg",
#'                  covariates = "WT")
#' d
nonmem_data <- function(
  data,
  compartments,
  amount_unit,
  observables = NULL,
  dv_unit = NULL,
  covariates = NULL
) {
  if (!is.data.frame(data)) {
    qsp_abort("`data` must be a data frame.")
  }
  if (nrow(data) == 0L) {
    qsp_abort("`data` has no rows.")
  }
  qsp_check_cmt_map(compartments, "compartments")
  qsp_check_string(amount_unit, "amount_unit")
  observables <- observables %||% compartments
  qsp_check_cmt_map(observables, "observables")
  if (!is.null(dv_unit)) {
    qsp_check_string(dv_unit, "dv_unit")
  }

  upper <- toupper(names(data))
  if (anyDuplicated(upper)) {
    qsp_abort(sprintf(
      "Column '%s' appears twice (names are matched case-insensitively).",
      names(data)[anyDuplicated(upper)]
    ))
  }
  col <- function(name, default = NULL) {
    j <- match(name, upper)
    if (is.na(j)) {
      return(default)
    }
    data[[j]]
  }
  for (req in c("ID", "TIME", "CMT")) {
    if (is.null(col(req))) {
      qsp_abort(sprintf("`data` needs the column '%s'.", req))
    }
  }
  n <- nrow(data)
  num <- function(name, default) {
    v <- col(name, rep(default, n))
    if (all(is.na(v))) {
      v <- rep(NA_real_, n)
    } else if (is.logical(v)) {
      v <- as.double(v)
    }
    if (!is.numeric(v)) {
      qsp_abort(sprintf("Column '%s' must be numeric.", name))
    }
    v
  }
  id <- num("ID", NA)
  if (
    anyNA(id) || any(id != round(id)) || any(abs(id) > .Machine$integer.max)
  ) {
    qsp_abort("`ID` must be whole numbers without missing values.")
  }
  time <- num("TIME", NA)
  if (anyNA(time) || any(!is.finite(time)) || any(time < 0)) {
    qsp_abort("`TIME` must be finite and non-negative.")
  }
  amt <- num("AMT", 0)
  amt[is.na(amt)] <- 0
  evid <- if (is.null(col("EVID"))) ifelse(amt > 0, 1, 0) else num("EVID", 0)
  if (anyNA(evid)) {
    qsp_abort("`EVID` must not contain missing values.")
  }
  bad <- setdiff(unique(evid), c(0, 1, 2))
  if (length(bad) > 0L) {
    qsp_abort(sprintf(
      "EVID %s is not supported (only 0, 1 and 2; resets are not available).",
      format(bad[1])
    ))
  }
  mdv <- num("MDV", 0)
  mdv[is.na(mdv)] <- 0
  rate <- num("RATE", 0)
  rate[is.na(rate)] <- 0
  ii <- num("II", 0)
  ii[is.na(ii)] <- 0
  addl <- num("ADDL", 0)
  addl[is.na(addl)] <- 0
  ss <- num("SS", 0)
  ss[is.na(ss)] <- 0
  dv <- num("DV", NA)
  lloq <- col("LLOQ")
  if (!is.null(lloq) && all(is.na(lloq))) {
    lloq <- rep(NA_real_, n)
  }
  if (!is.null(lloq) && !is.numeric(lloq)) {
    qsp_abort("Column 'LLOQ' must be numeric.")
  }
  cmt <- as.character(col("CMT"))

  is_dose <- evid == 1
  is_obs <- evid == 0 & mdv == 0
  dose_rows <- which(is_dose)
  if (any(ss[is_dose] != 0)) {
    qsp_abort(
      "Steady-state doses (SS != 0) are not supported.",
      suggestion = "Give the doses explicitly with II and ADDL."
    )
  }
  if (any(rate[is_dose] < 0)) {
    qsp_abort("RATE -1 and -2 (modelled rate or duration) are not supported.")
  }
  if (any(amt[is_dose] <= 0)) {
    qsp_abort(sprintf(
      "Dose row %d has AMT <= 0.",
      dose_rows[which(amt[is_dose] <= 0)[1]]
    ))
  }
  if (any(addl[is_dose] != round(addl[is_dose]) | addl[is_dose] < 0)) {
    qsp_abort("`ADDL` must be a non-negative whole number.")
  }
  if (any(addl[is_dose] > 0 & ii[is_dose] <= 0)) {
    qsp_abort("`II` must be positive when `ADDL` > 0.")
  }
  unmapped <- setdiff(unique(cmt[is_dose]), names(compartments))
  if (length(unmapped) > 0L) {
    qsp_abort(sprintf(
      "Dose rows use CMT %s, which is not in `compartments`.",
      unmapped[1]
    ))
  }
  unmapped <- setdiff(unique(cmt[is_obs]), names(observables))
  if (length(unmapped) > 0L) {
    qsp_abort(sprintf(
      "Observation rows use CMT %s, which is not in `observables`.",
      unmapped[1]
    ))
  }

  ids <- unique(id)
  doses <- lapply(ids, function(s) {
    lapply(dose_rows[id[dose_rows] == s], function(r) {
      dose(
        target = compartments[[cmt[r]]],
        amount = amt[r],
        unit = amount_unit,
        time = time[r],
        n = addl[r] + 1,
        interval = if (addl[r] > 0) ii[r] else NULL,
        rate = if (rate[r] > 0) rate[r] else NULL
      )
    })
  })
  names(doses) <- as.character(ids)

  obs <- data.frame(
    id = as.integer(id[is_obs]),
    time = time[is_obs],
    observable = unname(observables[cmt[is_obs]]),
    value = dv[is_obs],
    stringsAsFactors = FALSE
  )
  if (!is.null(lloq)) {
    obs$lloq <- lloq[is_obs]
  }
  if (!is.null(dv_unit)) {
    obs$unit <- rep(dv_unit, nrow(obs))
  }
  censored <- if (is.null(lloq)) rep(FALSE, nrow(obs)) else !is.na(obs$lloq)
  if (any(is.na(obs$value) & !censored)) {
    qsp_abort(
      "An observation row (EVID 0, MDV 0) has a missing DV.",
      suggestion = "Set MDV = 1 for rows without a measurement, or give LLOQ."
    )
  }

  cov <- data.frame(id = as.integer(ids))
  if (!is.null(covariates)) {
    if (
      !is.character(covariates) ||
        anyNA(covariates) ||
        anyDuplicated(covariates)
    ) {
      qsp_abort(
        "`covariates` must be a character vector of distinct column names."
      )
    }
    for (cv in covariates) {
      j <- match(toupper(cv), upper)
      if (is.na(j)) {
        qsp_abort(sprintf("Covariate column '%s' is not in `data`.", cv))
      }
      v <- data[[j]]
      if (!is.numeric(v) || anyNA(v) || any(!is.finite(v))) {
        qsp_abort(sprintf("Covariate '%s' must be numeric and finite.", cv))
      }
      first <- v[match(ids, id)]
      varying <- v != first[match(id, ids)]
      if (any(varying)) {
        qsp_abort(sprintf(
          "Covariate '%s' changes within subject %s; time-varying covariates are not supported.",
          cv,
          format(id[which(varying)[1]])
        ))
      }
      cov[[cv]] <- first
    }
  }

  structure(
    list(doses = doses, observations = obs, covariates = cov),
    class = "qsp_nonmem"
  )
}

qsp_check_cmt_map <- function(x, arg) {
  if (
    !is.character(x) ||
      length(x) == 0L ||
      anyNA(x) ||
      is.null(names(x)) ||
      any(names(x) == "") ||
      anyDuplicated(names(x))
  ) {
    qsp_abort(sprintf(
      "`%s` must be a character vector named by CMT value, e.g. c(\"1\" = \"Drug\").",
      arg
    ))
  }
}

#' @export
print.qsp_nonmem <- function(x, ...) {
  qsp_check_dots_empty(...)
  n_dose <- sum(vapply(x$doses, length, integer(1)))
  cat(
    "<qsp_nonmem> ",
    length(x$doses),
    " subjects, ",
    n_dose,
    " dose records, ",
    nrow(x$observations),
    " observations\n",
    sep = ""
  )
  if (nrow(x$observations) > 0L) {
    cat(
      "  observables: ",
      paste(unique(x$observations$observable), collapse = ", "),
      "\n",
      sep = ""
    )
  }
  if (ncol(x$covariates) > 1L) {
    cat(
      "  covariates: ",
      paste(names(x$covariates)[-1], collapse = ", "),
      "\n",
      sep = ""
    )
  }
  invisible(x)
}
