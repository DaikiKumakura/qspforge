# Why is a serial population run slower than rxode2? Counts the work done per
# subject (steps, right-hand-side and Jacobian evaluations) by qspforge's
# integrators and by rxode2 (LSODA) at the same tolerances, and the time per
# subject, on the TMDD reference model (1000 subjects, 1 core).
#   Rscript tools/bench/population-profile.R

suppressPackageStartupMessages({
  library(qspforge)
  library(rxode2)
})
times <- seq(0, 168, by = 1)
n <- 1000
set.seed(1)
m <- read_model(system.file(
  "examples",
  "R07_tmdd.qsp.json",
  package = "qspforge"
))
d <- dose("L", 100, "nmol")
ov <- cbind(
  kel = exp(rnorm(n, log(0.05), 0.3)),
  kdeg = exp(rnorm(n, log(0.25), 0.3))
)
outs <- c("L", "R", "P")
tols <- list(c(1e-6, 1e-8), c(1e-8, 1e-10))
reps <- 3

best_time <- function(expr_fn) {
  min(vapply(seq_len(reps), function(i) system.time(expr_fn())[["elapsed"]], 0))
}

cat("qspforge: work for subject 1 (simulate()) and time for", n, "subjects\n")
for (solver in c("cvode_bdf", "cvode_adams")) {
  for (tol in tols) {
    v <- variant(parameters = ov[1, ])
    s <- simulate(
      m,
      times = times,
      dose = d,
      variant = v,
      outputs = outs,
      solver = solver,
      rtol = tol[1],
      atol = tol[2]
    )$diagnostics$stats
    t <- best_time(function() {
      qspforge:::qsp_simulate_many(
        m,
        ov,
        d,
        times,
        outputs = outs,
        solver = solver,
        rtol = tol[1],
        atol = tol[2]
      )
    })
    cat(sprintf(
      "  %-11s rtol %.0e: steps %4d, rhs %4d, jac %3d, setups %3d | %.3f s (%.0f us/subject)\n",
      solver,
      tol[1],
      s$steps,
      s$rhs_evals,
      s$jac_evals %||% 0L,
      s$lin_setups %||% 0L,
      t,
      1e6 * t / n
    ))
  }
}

mod <- rxode2(
  "kon=0.1; koff=0.01; ksyn=1; kint=0.1;
 d/dt(L) = -(kon*L*R - koff*P) - kel*L; d/dt(R) = -(kon*L*R - koff*P) + ksyn - kdeg*R;
 d/dt(P) = (kon*L*R - koff*P) - kint*P; L(0)=0; R(0)=4; P(0)=0;"
)
ev <- et(amt = 50, cmt = "L") |> et(times) |> et(id = 1:n)
par <- data.frame(id = 1:n, kel = ov[, "kel"], kdeg = ov[, "kdeg"])
cat("rxode2 (LSODA): work for subject 1 and time for", n, "subjects\n")
for (tol in tols) {
  r1 <- rxSolve(
    mod,
    par[1, ],
    et(amt = 50, cmt = "L") |> et(times),
    cores = 1,
    rtol = tol[1],
    atol = tol[2]
  )
  cnt <- r1$counts
  t <- best_time(function() {
    rxSolve(mod, par, ev, cores = 1, rtol = tol[1], atol = tol[2])
  })
  cat(sprintf(
    "  lsoda       rtol %.0e: %s | %.3f s (%.0f us/subject)\n",
    tol[1],
    if (is.null(cnt)) {
      "counts unavailable"
    } else {
      paste(names(cnt), unlist(cnt[1, ]), collapse = ", ")
    },
    t,
    1e6 * t / n
  ))
}
