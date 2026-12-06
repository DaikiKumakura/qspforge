# Speed at equal accuracy: qspforge and rxode2, 1000 subjects, 1 core. The
# reference is qspforge at rtol 1e-12 / atol 1e-14. The first call of each
# loop includes warm-up, so repeat the script and compare the later rows.
#   Rscript tools/bench/equal-accuracy.R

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
ref <- qspforge:::qsp_simulate_many(
  m,
  ov,
  d,
  times,
  outputs = outs,
  rtol = 1e-12,
  atol = 1e-14,
  cores = 12
)
err <- function(a, r = ref) {
  max(abs(a - r) / pmax(abs(r), 1e-3 * max(abs(r))))
}
cat("qspforge (1 core):\n")
for (tol in list(c(1e-6, 1e-8), c(1e-7, 1e-9), c(1e-8, 1e-10))) {
  t <- system.time(
    a <- qspforge:::qsp_simulate_many(
      m,
      ov,
      d,
      times,
      outputs = outs,
      rtol = tol[1],
      atol = tol[2]
    )
  )[["elapsed"]]
  cat(sprintf(
    "  rtol %.0e atol %.0e: %.2f s, max rel err %.1e\n",
    tol[1],
    tol[2],
    t,
    err(a)
  ))
}

mod <- rxode2(
  "kon=0.1; koff=0.01; ksyn=1; kint=0.1;
 d/dt(L) = -(kon*L*R - koff*P) - kel*L; d/dt(R) = -(kon*L*R - koff*P) + ksyn - kdeg*R;
 d/dt(P) = (kon*L*R - koff*P) - kint*P; L(0)=0; R(0)=4; P(0)=0;"
)
ev <- et(amt = 50, cmt = "L") |> et(times) |> et(id = 1:n)
par <- data.frame(id = 1:n, kel = ov[, "kel"], kdeg = ov[, "kdeg"])
cat("rxode2 (1 core):\n")
for (tol in list(c(1e-6, 1e-8), c(1e-8, 1e-10))) {
  t <- system.time(
    r <- rxSolve(mod, par, ev, cores = 1, rtol = tol[1], atol = tol[2])
  )[["elapsed"]]
  r <- as.data.frame(r)
  r <- r[order(r$id, r$time), ]
  a <- array(NA_real_, c(length(times), 3, n))
  a[, 1, ] <- matrix(r$L, length(times))
  a[, 2, ] <- matrix(r$R, length(times))
  a[, 3, ] <- matrix(r$P, length(times))
  e <- err(a[-1, , ], ref[-1, , ])
  cat(sprintf(
    "  rtol %.0e atol %.0e: %.2f s, max rel err %.1e\n",
    tol[1],
    tol[2],
    t,
    e
  ))
}
