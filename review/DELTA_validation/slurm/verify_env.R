#!/usr/bin/env Rscript
# Checks that the environment can actually run the simulation correctly.
# Exits non-zero on any failure so setup_env.sh and the sbatch preamble can
# both use it as a gate.

ok <- TRUE
say <- function(label, good, detail = "") {
  cat(sprintf("%-28s %s %s\n", label, if (good) "OK  " else "FAIL", detail))
  if (!good) ok <<- FALSE
}

cat("R: ", R.version.string, "\n\n", sep = "")

for (p in c("phiper", "phiperio", "future", "future.apply", "furrr", "Matrix",
            "dplyr", "purrr", "readr", "tibble", "tidyr", "ggplot2",
            "RcppParallel")) {
  v <- tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_)
  say(p, !is.na(v), if (is.na(v)) "not installed" else v)
}

# compute_delta must exist and must take no seed argument - the simulation
# controls randomness through the ambient RNG, so a signature change would
# invalidate the seeding scheme in R/39.
has_cd <- tryCatch(is.function(phiper::compute_delta), error = function(e) FALSE)
say("phiper::compute_delta", has_cd)

# The branch that matters. With >= 2 workers compute_delta hands every work unit
# its own L'Ecuyer stream and results are core-count independent; with 1 worker
# it takes a different path over the ambient RNG and produces different numbers.
# Any array task must therefore see more than one worker.
suppressPackageStartupMessages(library(future))
plan(multicore, workers = 2)
nw <- tryCatch(future::nbrOfWorkers(), error = function(e) 1L)
say("future workers > 1", nw > 1, sprintf("nbrOfWorkers() = %s", nw))
plan(sequential)

cat("\n", if (ok) "environment OK\n" else "environment NOT usable - fix the above\n", sep = "")
quit(status = if (ok) 0L else 1L)
