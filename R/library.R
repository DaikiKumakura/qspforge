# Ready-made models built with the public builder functions.

#' Standard compartmental PK model
#'
#' Builds a one-, two- or three-compartment pharmacokinetic model in one
#' call. The model is an ordinary `qsp_model`: it can be inspected, edited
#' with the `add_*()` functions, saved with [write_model()] and used in
#' [population()].
#'
#' @param compartments `1`, `2` or `3`.
#' @param absorption `"iv"` (doses go to `A1`, the amount in the central
#'   compartment) or `"first_order"` (doses go to `depot` and are absorbed
#'   with rate constant `KA`).
#' @param elimination `"linear"` (clearance `CL`) or `"michaelis_menten"`
#'   (`VMAX` and `KM`).
#' @param time_unit Time unit of the model.
#' @param amount_unit Unit of drug amounts (and of doses).
#' @param volume_unit Unit of the volumes; clearances are in
#'   `volume_unit/time_unit`.
#' @param name Model name.
#'
#' @details Amounts are the states: `A1` (central), `A2` and `A3`
#'   (peripheral), and `depot` with first-order absorption. Parameters (all
#'   with value 1 until changed with [variant()] or [population()]) are `CL`
#'   or `VMAX` and `KM`, `V1`, and `Q`, `V2`, `Q3`, `V3` as needed, and
#'   `KA`. The observable `Cc = A1 / V1` is the central concentration.
#'   Volumes are parameters, so they can vary between subjects; the
#'   compartment `body` only holds the amounts and its volume is not used.
#'
#' @return A `qsp_model`.
#' @export
#' @examples
#' m <- pk_model(compartments = 2, absorption = "first_order")
#' r <- simulate(m, dose = dose("depot", 100, "mg"), end = 24, step = 0.5,
#'               variant = variant(parameters = c(CL = 5, V1 = 20, Q = 2,
#'                                                V2 = 40, KA = 1)),
#'               outputs = "Cc")
#' head(as.data.frame(r))
pk_model <- function(
  compartments = 1,
  absorption = c("iv", "first_order"),
  elimination = c("linear", "michaelis_menten"),
  time_unit = "h",
  amount_unit = "mg",
  volume_unit = "L",
  name = NULL
) {
  if (!length(compartments) == 1L || !compartments %in% 1:3) {
    qsp_abort("`compartments` must be 1, 2 or 3.")
  }
  absorption <- match.arg(absorption)
  elimination <- match.arg(elimination)
  conc_unit <- paste0(amount_unit, "/", volume_unit)
  flow_unit <- paste0(volume_unit, "/", time_unit)
  name <- name %||%
    sprintf(
      "%d-compartment PK, %s absorption, %s elimination",
      compartments,
      if (absorption == "iv") "IV" else "first-order",
      if (elimination == "linear") "linear" else "Michaelis-Menten"
    )
  m <- qsp_model(name, time_unit = time_unit) |>
    add_compartment(
      "body",
      volume = 1,
      unit = volume_unit,
      label = "Holds the amounts; its volume is not used"
    ) |>
    add_parameter("V1", 1, volume_unit, label = "Central volume")
  amount <- function(m, id, label) {
    add_species(
      m,
      id,
      compartment = "body",
      initial = 0,
      unit = amount_unit,
      initial_type = "amount",
      label = label
    )
  }
  m <- amount(m, "A1", "Amount in the central compartment")
  if (elimination == "linear") {
    m <- m |>
      add_parameter("CL", 1, flow_unit, label = "Clearance") |>
      add_reaction(
        "elimination",
        "A1 ->",
        rate = "CL / V1 * amount(A1)",
        rate_basis = "amount"
      )
  } else {
    m <- m |>
      add_parameter(
        "VMAX",
        1,
        paste0(amount_unit, "/", time_unit),
        label = "Maximum elimination rate"
      ) |>
      add_parameter(
        "KM",
        1,
        conc_unit,
        label = "Concentration at half-maximum elimination rate"
      ) |>
      add_reaction(
        "elimination",
        "A1 ->",
        rate = "VMAX * (amount(A1) / V1) / (KM + amount(A1) / V1)",
        rate_basis = "amount"
      )
  }
  peripheral <- list(
    c(q = "Q", v = "V2", a = "A2"),
    c(q = "Q3", v = "V3", a = "A3")
  )
  for (k in seq_len(compartments - 1L)) {
    p <- peripheral[[k]]
    m <- amount(
      m,
      p[["a"]],
      sprintf("Amount in peripheral compartment %d", k)
    ) |>
      add_parameter(
        p[["q"]],
        1,
        flow_unit,
        label = sprintf("Inter-compartmental clearance %d", k)
      ) |>
      add_parameter(
        p[["v"]],
        1,
        volume_unit,
        label = sprintf("Peripheral volume %d", k)
      ) |>
      add_reaction(
        sprintf("distribution%d", k),
        sprintf("A1 -> %s", p[["a"]]),
        rate = sprintf("%s / V1 * amount(A1)", p[["q"]]),
        rate_basis = "amount"
      ) |>
      add_reaction(
        sprintf("redistribution%d", k),
        sprintf("%s -> A1", p[["a"]]),
        rate = sprintf("%s / %s * amount(%s)", p[["q"]], p[["v"]], p[["a"]]),
        rate_basis = "amount"
      )
  }
  if (absorption == "first_order") {
    m <- amount(m, "depot", "Amount at the absorption site") |>
      add_parameter(
        "KA",
        1,
        paste0("1/", time_unit),
        label = "Absorption rate constant"
      ) |>
      add_reaction(
        "absorption",
        "depot -> A1",
        rate = "KA * amount(depot)",
        rate_basis = "amount"
      )
  }
  add_observable(
    m,
    "Cc",
    "amount(A1) / V1",
    conc_unit,
    label = "Central concentration"
  )
}

#' Target-mediated drug disposition (TMDD) model
#'
#' One-compartment model of a drug `L` that binds a target `R` to form a
#' complex `P` (full binding model): `L + R <-> P` with rate constants
#' `kon` and `koff`; `L` is eliminated with `kel`, `P` is internalised with
#' `kint`, and `R` is synthesised with rate `ksyn` and degraded with `kdeg`.
#' The target starts at its baseline `ksyn / kdeg`.
#'
#' @param amount_unit Amount unit of drug, target and complex (concentrations
#'   are `amount_unit/volume_unit`).
#' @param time_unit,volume_unit Units of time and volume.
#' @param name Model name.
#'
#' @details Concentrations `L`, `R` and `P` are species of the compartment
#'   `central` (volume 1 until changed with [variant()] or [population()],
#'   for example `variant(compartments = c(central = 2))`). Parameters
#'   (all 1 by default) are `kon`, `koff`, `kel`, `kint`, `ksyn` and `kdeg`;
#'   the observable `Ltot_conc` is `L + P` (total drug) and `Rtot` is `R + P`
#'   (total target). Doses go to `L`.
#' @return A `qsp_model`.
#' @export
#' @examples
#' m <- tmdd_model(amount_unit = "nmol")
#' r <- simulate(m, dose = dose("L", 100, "nmol"), end = 168, step = 1,
#'               variant = variant(parameters = c(kon = 0.1, koff = 0.01,
#'                                                kel = 0.05, kint = 0.1,
#'                                                ksyn = 1, kdeg = 0.25)),
#'               outputs = c("L", "R", "P"))
#' head(as.data.frame(r))
tmdd_model <- function(
  amount_unit = "nmol",
  time_unit = "h",
  volume_unit = "L",
  name = "TMDD"
) {
  conc <- paste0(amount_unit, "/", volume_unit)
  qsp_model(name, time_unit = time_unit) |>
    add_compartment("central", volume = 1, unit = volume_unit) |>
    add_parameter(
      "kon",
      1,
      paste0(volume_unit, "/", amount_unit, "/", time_unit),
      label = "Association rate constant"
    ) |>
    add_parameter(
      "koff",
      1,
      paste0("1/", time_unit),
      label = "Dissociation rate constant"
    ) |>
    add_parameter(
      "kel",
      1,
      paste0("1/", time_unit),
      label = "Elimination rate constant of free drug"
    ) |>
    add_parameter(
      "kint",
      1,
      paste0("1/", time_unit),
      label = "Internalisation rate constant of the complex"
    ) |>
    add_parameter(
      "ksyn",
      1,
      paste0(conc, "/", time_unit),
      label = "Target synthesis rate"
    ) |>
    add_parameter(
      "kdeg",
      1,
      paste0("1/", time_unit),
      label = "Target degradation rate constant"
    ) |>
    add_species("L", "central", 0, conc, label = "Free drug") |>
    add_species("R", "central", 0, conc, label = "Free target") |>
    add_species("P", "central", 0, conc, label = "Drug-target complex") |>
    add_rule("initial", "R", "ksyn / kdeg") |>
    add_reaction(
      "binding",
      "L + R <-> P",
      forward_rate = "kon * L * R",
      reverse_rate = "koff * P"
    ) |>
    add_reaction("elimination", "L ->", rate = "kel * L") |>
    add_reaction("internalization", "P ->", rate = "kint * P") |>
    add_reaction("synthesis", "-> R", rate = "ksyn") |>
    add_reaction("degradation", "R ->", rate = "kdeg * R") |>
    add_observable("Ltot_conc", "L + P", conc, label = "Total drug") |>
    add_observable("Rtot", "R + P", conc, label = "Total target")
}

#' Indirect response model
#'
#' Adds a response `R` driven by a drug concentration to a PK model, in one
#' of the four classical forms (Dayneka et al.): drug inhibits the
#' production (type 1) or the loss (type 2) of the response, or stimulates
#' the production (type 3) or the loss (type 4).
#'
#' @param type `1`, `2`, `3` or `4`.
#' @param pk A PK model from [pk_model()] or any model with the central
#'   concentration `Cc` as an observable. Default: `pk_model()` with
#'   first-order absorption.
#' @param response_unit Unit of the response.
#' @param name Model name.
#'
#' @details The response state `R` has the baseline `R0` and the turnover
#'   rate constant `kout`; production is `kin = kout * R0`, so `R` stays at
#'   `R0` without drug. Type 1: `dR/dt = kin (1 - Imax C / (IC50 + C)) - kout R`;
#'   type 2: `dR/dt = kin - kout (1 - Imax C / (IC50 + C)) R`; type 3:
#'   `dR/dt = kin (1 + Emax C / (EC50 + C)) - kout R`; type 4:
#'   `dR/dt = kin - kout (1 + Emax C / (EC50 + C)) R`, with `C` the central
#'   concentration. New parameters (all 1 by default, `Imax` for
#'   inhibition limited to values below 1 by the user): `R0`, `kout`,
#'   `Imax` and `IC50` (types 1, 2) or `Emax` and `EC50` (types 3, 4).
#' @return A `qsp_model`.
#' @references Dayneka NL, Garg V, Jusko WJ. Comparison of four basic models
#'   of indirect pharmacodynamic responses. J Pharmacokinet Biopharm.
#'   1993;21(4):457-478.
#' @export
#' @examples
#' m <- indirect_response_model(type = 1, response_unit = "1")
#' head(names(m$parameters))
indirect_response_model <- function(
  type = 1,
  pk = NULL,
  response_unit = "1",
  name = NULL
) {
  if (length(type) != 1L || !type %in% 1:4) {
    qsp_abort("`type` must be 1, 2, 3 or 4.")
  }
  pk <- pk %||% pk_model(absorption = "first_order")
  if (!inherits(pk, "qsp_model")) {
    qsp_abort("`pk` must be a qsp_model.")
  }
  if (!"Cc" %in% names(pk$observables)) {
    qsp_abort("`pk` needs an observable `Cc` with the drug concentration.")
  }
  conc_unit <- pk$observables$Cc$unit
  rate_unit <- paste0("1/", pk$time_unit)
  name <- name %||% sprintf("Indirect response type %d", type)
  inhibition <- type %in% 1:2
  pk$name <- name
  m <- pk |>
    add_parameter("R0", 1, response_unit, label = "Baseline response") |>
    add_parameter(
      "kout",
      1,
      rate_unit,
      label = "Response turnover rate constant"
    )
  if (inhibition) {
    m <- m |>
      add_parameter("Imax", 1, "1", label = "Maximum inhibition (fraction)") |>
      add_parameter(
        "IC50",
        1,
        conc_unit,
        label = "Concentration at half-maximum inhibition"
      )
    effect <- "Imax * Cc / (IC50 + Cc)"
    drug <- sprintf("(1 - %s)", effect)
  } else {
    m <- m |>
      add_parameter(
        "Emax",
        1,
        "1",
        label = "Maximum stimulation (fold change)"
      ) |>
      add_parameter(
        "EC50",
        1,
        conc_unit,
        label = "Concentration at half-maximum stimulation"
      )
    effect <- "Emax * Cc / (EC50 + Cc)"
    drug <- sprintf("(1 + %s)", effect)
  }
  # ODEs cannot refer to observables, so the concentration is written out
  drug <- gsub("Cc", "(amount(A1) / V1)", drug, fixed = TRUE)
  rhs <- switch(
    type,
    sprintf("kout * R0 * %s - kout * R", drug),
    sprintf("kout * R0 - kout * %s * R", drug),
    sprintf("kout * R0 * %s - kout * R", drug),
    sprintf("kout * R0 - kout * %s * R", drug)
  )
  m |>
    add_state("R", initial = 0, unit = response_unit, label = "Response") |>
    add_rule("initial", "R", "R0") |>
    add_ode("R", rhs)
}
