# Vendor a fixed SUNDIALS release into src/vendor/sundials/.
#
# Usage (from the package root):
#   Rscript tools/update-sundials.R <path/to/sundials-X.Y.Z.tar.gz>
#
# The tarball must be the official release asset from
# https://github.com/LLNL/sundials/releases. Its SHA-256 must match
# `expected_sha256` below; changing the version requires revising the
# specification (docs/design/README.md, Q-09 / D-194 / D-195) first and
# re-running all reference tests afterwards.
#
# Only the modules qspforge needs are copied (spec 06 §6.5, D-194):
# core, CVODES, IDAS, KINSOL, serial N_Vector, dense/band/sparse SUNMatrix,
# dense/band SUNLinearSolver, Newton and fixed-point SUNNonlinearSolver.
# (Band and sparse matrices are referenced by the CVODES/IDAS/KINSOL linear
# solver interfaces; qspforge itself uses dense matrices only.) CVODE and IDA
# are not vendored because they define the same symbols as CVODES and IDAS.
# Vendored files are never edited; build configuration lives in
# src/sundials-config/.

sundials_version <- "7.9.0"
expected_sha256 <- "13f898a27b48fe3449483f9e438a800ed545abf93bc2e2ceec2d1e00ae8db5ef"

# Band/BBD preconditioners (need extra modules, unused by qspforge). The core
# profiler (sundials_profiler.c) is also not compiled because profiling is
# disabled in src/sundials-config/ (SUNDIALS_ENABLE_PROFILING undefined).
excluded_sources <- c(
  "cvodes_bandpre.c",
  "cvodes_bbdpre.c",
  "idas_bbdpre.c",
  "kinsol_bbdpre.c"
)

core_sources <- c(
  "sundatanode/sundatanode_inmem.c",
  "sundials_adaptcontroller.c",
  "sundials_adjointcheckpointscheme.c",
  "sundials_adjointstepper.c",
  "sundials_band.c",
  "sundials_cli.c",
  "sundials_context.c",
  "sundials_dense.c",
  "sundials_datanode.c",
  "sundials_direct.c",
  "sundials_errors.c",
  "sundials_domeigestimator.c",
  "sundials_futils.c",
  "sundials_hashmap.c",
  "sundials_iterative.c",
  "sundials_linearsolver.c",
  "sundials_logger.c",
  "sundials_math.c",
  "sundials_matrix.c",
  "sundials_memory.c",
  "sundials_nonlinearsolver.c",
  "sundials_nvector_senswrapper.c",
  "sundials_nvector.c",
  "sundials_stepper.c",
  "sundials_version.c"
)

module_dirs <- c(
  "cvodes",
  "idas",
  "kinsol",
  "nvector/serial",
  "sunmatrix/dense",
  "sunmatrix/band",
  "sunmatrix/sparse",
  "sunlinsol/dense",
  "sunlinsol/band",
  "sunnonlinsol/newton",
  "sunnonlinsol/fixedpoint"
)

include_items <- c(
  "sundials",
  "cvodes",
  "idas",
  "kinsol",
  "nvector/nvector_serial.h",
  "sunmatrix/sunmatrix_dense.h",
  "sunmatrix/sunmatrix_band.h",
  "sunmatrix/sunmatrix_sparse.h",
  "sunlinsol/sunlinsol_dense.h",
  "sunlinsol/sunlinsol_band.h",
  "sunnonlinsol/sunnonlinsol_newton.h",
  "sunnonlinsol/sunnonlinsol_fixedpoint.h"
)

main <- function(args) {
  stopifnot(
    "run from the package root" = file.exists("DESCRIPTION"),
    "pass the release tarball path" = length(args) == 1L,
    file.exists(args[[1]])
  )
  tarball <- normalizePath(args[[1]])
  sha <- unname(tools::sha256sum(tarball))
  if (!identical(sha, expected_sha256)) {
    stop("SHA-256 mismatch: got ", sha, ", expected ", expected_sha256)
  }

  tmp <- tempfile("sundials-")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  utils::untar(tarball, exdir = tmp)
  root <- file.path(tmp, paste0("sundials-", sundials_version))
  stopifnot(dir.exists(root))

  dest <- file.path("src", "vendor", "sundials")
  unlink(dest, recursive = TRUE)
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)

  # Licence files.
  file.copy(file.path(root, c("LICENSE", "NOTICE")), dest)

  # Headers.
  for (item in include_items) {
    from <- file.path(root, "include", item)
    to <- file.path(dest, "include", item)
    dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE)
    if (dir.exists(from)) {
      copy_tree(from, to)
    } else {
      stopifnot(file.copy(from, to))
    }
  }
  # The configure-time template is replaced by src/sundials-config/.
  unlink(file.path(dest, "include", "sundials", "sundials_config.in"))

  # Core sources and private headers.
  core_from <- file.path(root, "src", "sundials")
  core_to <- file.path(dest, "src", "sundials")
  for (f in core_sources) {
    copy_file(file.path(core_from, f), file.path(core_to, f))
  }
  headers <- list.files(
    core_from,
    pattern = "\\.(h|hpp)$",
    recursive = TRUE
  )
  for (h in headers) {
    copy_file(file.path(core_from, h), file.path(core_to, h))
  }

  # Modules: all C sources and headers except excluded ones.
  for (m in module_dirs) {
    from <- file.path(root, "src", m)
    files <- list.files(from, pattern = "\\.(c|h)$")
    files <- setdiff(files, excluded_sources)
    for (f in files) {
      copy_file(file.path(from, f), file.path(dest, "src", m, f))
    }
    for (extra in c("LICENSE", "NOTICE")) {
      if (file.exists(file.path(from, extra))) {
        copy_file(file.path(from, extra), file.path(dest, "src", m, extra))
      }
    }
  }

  writeLines(
    c(
      paste0("SUNDIALS ", sundials_version),
      "Source: https://github.com/LLNL/sundials/releases/download/",
      paste0(
        "        v",
        sundials_version,
        "/sundials-",
        sundials_version,
        ".tar.gz"
      ),
      paste0("SHA-256: ", sha),
      "Modules: core, CVODES, IDAS, KINSOL, nvector/serial,",
      "         sunmatrix/dense, sunmatrix/band, sunmatrix/sparse,",
      "         sunlinsol/dense, sunlinsol/band,",
      "         sunnonlinsol/newton, sunnonlinsol/fixedpoint",
      paste0("Excluded sources: ", paste(excluded_sources, collapse = ", ")),
      "Files in this directory are copies of the release, with one recorded patch",
      "(2026-12-06): tools/sundials-patches/0001-replace-sprintf.patch replaces",
      "sprintf by strcpy/snprintf (R CMD check forbids sprintf). Re-apply it after",
      "updating SUNDIALS: git apply tools/sundials-patches/*.patch"
    ),
    file.path(dest, "VERSION")
  )

  # Recorded patches (R CMD check requirements); fails loudly if one no
  # longer applies to the new release.
  for (patch in sort(Sys.glob(file.path(
    "tools",
    "sundials-patches",
    "*.patch"
  )))) {
    status <- system2("git", c("apply", shQuote(patch)))
    if (status != 0) stop("Patch does not apply: ", patch)
  }

  source(file.path("tools", "gen-makevars.R"), local = new.env())
  message("Vendored SUNDIALS ", sundials_version, " into ", dest)
}

copy_file <- function(from, to) {
  dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE)
  stopifnot(file.copy(from, to, overwrite = FALSE))
}

copy_tree <- function(from, to) {
  files <- list.files(from, recursive = TRUE)
  for (f in files) {
    copy_file(file.path(from, f), file.path(to, f))
  }
}

main(commandArgs(trailingOnly = TRUE))
