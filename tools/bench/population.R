# Population of 1000 subjects on the TMDD reference model: native batch runs
# (1/4/12 threads), results independent of the thread count, comparison with
# rxode2, and a breakdown of the per-run time.
#   Rscript tools/bench/population.R
# Uses the internal helper qspforge:::qsp_simulate_many().

suppressPackageStartupMessages({
  library(qspforge)
  library(rxode2)
})
times <- seq(0, 168, by = 1)
m <- read_model(system.file(
  "examples",
  "R07_tmdd.qsp.json",
  package = "qspforge"
))
d <- dose("L", 100, "nmol")
set.seed(1)
n <- 1000
ov <- cbind(
  kel = exp(rnorm(n, log(0.05), 0.3)),
  kdeg = exp(rnorm(n, log(0.25), 0.3))
)
outs <- c("L", "R", "P")
many <- function(...) {
  qspforge:::qsp_simulate_many(m, ov, d, times, outputs = outs, ...)
}

cat("population of", n, "subjects (kel, kdeg varied); TMDD, 169 time points\n")
for (cores in c(1, 4, 12)) {
  t <- system.time(a <- many(cores = cores))[["elapsed"]]
  cat(sprintf("qspforge cores=%2d: %.2f s\n", cores, t))
}
cat("identical for 1 vs 12 cores:", identical(a, many(cores = 1)), "\n")

mod <- rxode2(
  "kon=0.1; koff=0.01; ksyn=1; kint=0.1;
 d/dt(L) = -(kon*L*R - koff*P) - kel*L; d/dt(R) = -(kon*L*R - koff*P) + ksyn - kdeg*R;
 d/dt(P) = (kon*L*R - koff*P) - kint*P; L(0)=0; R(0)=4; P(0)=0;"
)
ev <- et(amt = 50, cmt = "L") |> et(times) |> et(id = 1:n)
par <- data.frame(id = 1:n, kel = ov[, "kel"], kdeg = ov[, "kdeg"])
for (cores in c(1, 4)) {
  t <- system.time(rxSolve(mod, par, ev, cores = cores))[["elapsed"]]
  cat(sprintf("rxode2   cores=%2d: %.2f s\n", cores, t))
}

cat("\nbreakdown (1 core, qspforge):\n")
f <- function(tt, o = outs) {
  system.time(qspforge:::qsp_simulate_many(m, ov, d, tt, outputs = o))[[
    "elapsed"
  ]]
}
cat(sprintf("  only t=0 (setup, no integration): %.2f s\n", f(0)))
cat(sprintf("  t=0,168 (integrate, 2 outputs):   %.2f s\n", f(c(0, 168))))
cat(sprintf("  169 time points:                   %.2f s\n", f(times)))
