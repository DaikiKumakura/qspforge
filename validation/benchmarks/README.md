# Usability benchmarks

Public models and data run end to end through qspforge (read, simulate,
fit) and compared with references computed independently of qspforge.
Run from the package root: `Rscript validation/benchmarks/run.R`
(needs rxode2, xml2 and nlmixr2data). Results: [`results.csv`](results.csv).

Acceptance: simulation max relative error <= 1e-6; each estimate within 5%
of the reference.

| Case | Source | Reference | Result (2026-12-06) |
|---|---|---|---|
| Theophylline, pooled 1-cpt oral fit | `datasets::Theoph` (R) | least squares on the closed-form solution, `stats::optim` | pass, max rel. diff 6e-8 |
| Warfarin PK, pooled 1-cpt oral fit, no lag | `nlmixr2data::warfarin` (cp rows) | same | pass, max rel. diff 1e-7 |
| BIOMD0000000012 repressilator (Elowitz 2000) | BioModels | own MathML translation in `sbml_reference.R`, rxode2 (LSODA) | pass, 3e-10 |
| BIOMD0000000010 MAPK cascade (Kholodenko 2000) | BioModels | same | pass, 7e-10 |
| BIOMD0000000021 circadian clock (Leloup 1999) | BioModels | same | pass, 1e-8 |

SBML files in `data/` were downloaded from BioModels (CC0) on 2026-12-06:

| File | SHA-256 |
|---|---|
| BIOMD0000000010.xml | 906964e07ffd570ad94a03c1222e230b54b913cd536b008392bfb6155930a966 |
| BIOMD0000000012.xml | d535c84bc5fe68b01728cac5c53f8fed971176e3f0f2367a9ba1e9c043b11a2d |
| BIOMD0000000021.xml | 02376379c0270208b2fd72529a50ccefcdd68c8b23a40585bfdcdd0926a4c8da |

## Limits found while setting these up

The checks above pass, but the way these data sets are normally analysed
could not be reproduced:

- **Population (mixed-effects) estimation is missing.** Theophylline and
  warfarin are usually fitted with NLME (e.g. nlmixr2 FOCEI). qspforge can
  only fit pooled or per-subject least squares/maximum likelihood, so a
  comparison with published typical values and between-subject variability
  is not possible.
- **Absorption lag time cannot be estimated.** The usual warfarin PK model
  has a lag time; in qspforge a lag belongs to `dose()` and is not a model
  parameter, so `fit()` cannot estimate it. The warfarin case therefore
  omits the lag.
- The warfarin PD (prothrombin complex activity, turnover model) was not
  attempted.
