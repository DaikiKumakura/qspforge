# qspforge vs rxode2 on the same TMDD model (cold start, single run, accuracy,
# dependencies). Needs qspforge and rxode2 installed.
#   Rscript tools/bench/vs-rxode2.R
# Note: system.time() has ~10 ms resolution on Windows; use best-of-N.

suppressPackageStartupMessages({
  library(qspforge)
  library(rxode2)
})
times <- seq(0, 168, by = 1)

qsp <- function() {
  qsp_model("tmdd", "h") |>
    add_compartment("central", 2, "L") |>
    add_species("L", "central", 0, "nmol/L") |>
    add_species("R", "central", 4, "nmol/L") |>
    add_species("P", "central", 0, "nmol/L") |>
    add_parameter("kon", 0.1, "L/nmol/h") |>
    add_parameter("koff", 0.01, "1/h") |>
    add_parameter("kel", 0.05, "1/h") |>
    add_parameter("ksyn", 1, "nmol/L/h") |>
    add_parameter("kdeg", 0.25, "1/h") |>
    add_parameter("kint", 0.1, "1/h") |>
    add_reaction(
      "binding",
      "L + R <-> P",
      forward_rate = "kon * L * R",
      reverse_rate = "koff * P"
    ) |>
    add_reaction("elim", "L ->", rate = "kel * L") |>
    add_reaction("syn", "-> R", rate = "ksyn") |>
    add_reaction("deg", "R ->", rate = "kdeg * R") |>
    add_reaction("int", "P ->", rate = "kint * P")
}
rx_code <- "
  kon=0.1; koff=0.01; kel=0.05; ksyn=1; kdeg=0.25; kint=0.1;
  d/dt(L) = -(kon*L*R - koff*P) - kel*L;
  d/dt(R) = -(kon*L*R - koff*P) + ksyn - kdeg*R;
  d/dt(P) =  (kon*L*R - koff*P) - kint*P;
  L(0) = 0; R(0) = 4; P(0) = 0;
"
ev <- et(amt = 50, cmt = "L") |> et(times) # 100 nmol / 2 L = 50 nmol/L

t_cold_q <- system.time({
  m <- qsp()
  r <- simulate(m, times = times, dose = dose("L", 100, "nmol"))
})[["elapsed"]]
rxode2::rxClean() # drop compiled models cached by earlier runs (real cold start)
t_cold_r <- system.time({
  mod <- rxode2(rx_code)
  r2 <- rxSolve(mod, ev)
})[["elapsed"]]
cat(sprintf(
  "cold start (model -> first result): qspforge %.3f s | rxode2 %.1f s\n",
  t_cold_q,
  t_cold_r
))

d <- dose("L", 100, "nmol")
# One run is shorter than the timer resolution: time `reps` runs together,
# take the best of `blocks` blocks and divide by `reps`.
per_run <- function(f, reps = 200, blocks = 5) {
  min(vapply(
    seq_len(blocks),
    function(i) {
      system.time(
        for (k in seq_len(reps)) {
          f()
        }
      )[["elapsed"]]
    },
    0
  )) /
    reps
}
cat(sprintf(
  "warm single run (best of 5 blocks of 200): qspforge %.2f ms | rxode2 %.2f ms\n",
  1e3 * per_run(function() simulate(m, times = times, dose = d)),
  1e3 * per_run(function() rxSolve(mod, ev))
))

ref <- simulate(
  m,
  times = times,
  dose = d,
  rtol = 1e-12,
  atol = 1e-14,
  outputs = c("L", "R", "P")
)
q <- simulate(m, times = times, dose = d, outputs = c("L", "R", "P"))
r2 <- as.data.frame(rxSolve(mod, ev))
rel <- function(a, b) max(abs(a - b) / pmax(abs(b), 1e-3 * max(abs(b))))
cat(sprintf(
  "max rel err vs tight reference: qspforge default %.1e | rxode2 default %.1e\n",
  max(
    rel(q$values[, "L"], ref$values[, "L"]),
    rel(q$values[, "R"], ref$values[, "R"])
  ),
  max(
    rel(r2$L[r2$time > 0], ref$values[times > 0, "L"]),
    rel(r2$R[r2$time > 0], ref$values[times > 0, "R"])
  )
))

n_imports <- function(p) {
  length(strsplit(packageDescription(p)$Imports, ",")[[1]])
}
size_mb <- function(p) {
  round(
    sum(
      file.info(list.files(
        find.package(p),
        recursive = TRUE,
        full.names = TRUE
      ))$size
    ) /
      1e6,
    1
  )
}
cat(
  "Imports - qspforge:",
  n_imports("qspforge"),
  "| rxode2:",
  n_imports("rxode2"),
  "\n"
)
cat(
  "installed size MB - qspforge:",
  size_mb("qspforge"),
  "| rxode2:",
  size_mb("rxode2"),
  "\n"
)
