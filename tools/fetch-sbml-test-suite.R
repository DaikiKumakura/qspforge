# Download the SBML Test Suite archives (version-pinned, SHA-256 checked) into
# tests/sbml-test-suite/ (spec 05 §5.3.4). The directory is excluded from the
# package (.Rbuildignore) and from git (.gitignore).
#
# Usage (from the package root):
#   Rscript tools/fetch-sbml-test-suite.R [target_dir]

version <- "3.5.0"
base <- paste0("https://github.com/sbmlteam/sbml-test-suite/releases/download/",
               version, "/")
archives <- list(
  list(file = paste0("semantic_tests_v", version, ".zip"),
       sha256 = "523bed258b384f761da211c233c5b4a7f28cd6cc2197ff709c6e253a6eacea77"),
  list(file = paste0("stochastic_tests_v", version, ".zip"),
       sha256 = "e0054fbd340808093eb0a0c623b6f6773cfe577e6b60135935fdbdb7a0ee5a2e")
)

stopifnot("run from the package root" = file.exists("DESCRIPTION"))
args <- commandArgs(trailingOnly = TRUE)
target <- if (length(args) >= 1L) args[[1]] else file.path("tests", "sbml-test-suite")
dir.create(target, recursive = TRUE, showWarnings = FALSE)

for (a in archives) {
  zip <- file.path(target, a$file)
  if (!file.exists(zip)) {
    message("Downloading ", a$file)
    utils::download.file(paste0(base, a$file), zip, mode = "wb", quiet = TRUE)
  }
  sha <- unname(tools::sha256sum(zip))
  if (!identical(sha, a$sha256)) {
    stop(a$file, ": SHA-256 mismatch (got ", sha, ", expected ", a$sha256, ")")
  }
  utils::unzip(zip, exdir = target)
}
message("SBML Test Suite ", version, " ready in ", target)
