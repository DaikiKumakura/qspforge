# Time of one simulation versus the number of species (dense Jacobian:
# large models are slow; see docs/progress.md, next steps).
#   Rscript tools/bench/model-size.R

suppressPackageStartupMessages(library(qspforge))
chain <- function(n) {
  mod <- qsp_model("chain", "h") |> add_compartment("c", 1, "L")
  for (i in seq_len(n)) {
    mod <- add_species(mod, paste0("X", i), "c", if (i == 1) 1 else 0, "nmol/L")
  }
  mod <- add_parameter(mod, "k", 0.5, "1/h")
  mod <- add_parameter(mod, "K", 10, "nmol/L")
  for (i in seq_len(n - 1)) {
    mod <- add_reaction(mod, paste0("r", i), sprintf("X%d -> X%d", i, i + 1),
                        rate = sprintf("k * X%d / (1 + X%d / K)", i, i + 1))
  }
  add_reaction(mod, "out", sprintf("X%d ->", n), rate = sprintf("k * X%d", n))
}
for (n in c(50, 200, 500)) {
  m <- chain(n)
  tb <- system.time(r <- simulate(m, times = seq(0, 48, 1),
                                  outputs = "X1"))[["elapsed"]]
  cat(sprintf("chain with %3d species: one simulate() = %.2f s (steps %d, jac evals %d)\n",
              n, tb, r$diagnostics$stats$steps, r$diagnostics$stats$jac_evals))
}
