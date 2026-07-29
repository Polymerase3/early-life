#!/usr/bin/env Rscript
################################################################################
########## REVIEW: DELTA VALIDATION - BUILD EFFECT TEMPLATES FOR POWER #########
################################################################################
# adapted from anchors_DELTA_calibration/R/prepare_effect_templates.R. The
# approach is deliberately unchanged: power is measured against effect sizes
# taken from real comparisons rather than invented ones, so the peptide
# prevalence spectrum, the spread of per-peptide effects and the fraction of
# peptides that move in the "wrong" direction are all realistic for this assay!!!
#
# Two things differ from the original:
#   * the peptide library is results/peptide_library.rds, the one the paper
#     ran with, instead of phiperio::get_peptide_library();
#   * paths sit under review/DELTA_validation/.
#
# The six source POP tables are carried over unchanged from the earlier
# calibration project i ran, so the resulting effect_A..effect_F templates are
# identical to the ones that the last project used. They span 15 to ~1100 peptides,
# which is what gives the power analysis its annotation-size axis
#
# input:  review/DELTA_validation/effect_templates/unprocessed_data/*.csv
#         Filename convention {rank}_{Name_With_Underscores}[_{variant}].csv
# output: review/DELTA_validation/effect_templates/processed/effect_{A..}.csv
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(readr)
})

source("R/37-delta-validation-common.R")

UNPROCESSED_DIR <- "review/DELTA_validation/effect_templates/unprocessed_data"
OUT_DIR         <- "review/DELTA_validation/effect_templates/processed"

# -- 1. load peptide library ---------------------------------------------------
message("Loading peptide library...")
peplib <- load_study_peplib() |>
  select(peptide_id, genus, species)

# -- 2. parse filenames --> rank + taxon name ------------------------------------
# trailing pure-numeric suffix (e.g. _1, _2) is a variant tag, not part of the
# name: the two Staphylococcus aureus files are the same species taken from two
# different comparisons!
parse_filename <- function(path) {
  stem  <- tools::file_path_sans_ext(basename(path))
  parts <- strsplit(stem, "_")[[1]]
  rank  <- parts[1]
  rest  <- parts[-1]
  if (grepl("^\\d+$", tail(rest, 1))) rest <- rest[-length(rest)]
  list(rank = rank, taxon = paste(rest, collapse = " "), path = path)
}

csv_files <- sort(list.files(UNPROCESSED_DIR, pattern = "\\.csv$", full.names = TRUE))
stopifnot("no POP tables found" = length(csv_files) > 0)
file_meta <- map(csv_files, parse_filename)

# -- 3. for each file: look up matching peptide IDs, then filter the POP table -
process_one <- function(meta) {
  message(sprintf("  Processing: %s %s", meta$rank, meta$taxon))

  pep_ids <- switch(meta$rank,
    species = filter(peplib, species == meta$taxon),
    genus   = filter(peplib, genus   == meta$taxon),
    stop("Unsupported rank in filename: ", meta$rank)
  ) |> pull(peptide_id)

  if (length(pep_ids) == 0) {
    warning("No peptides found in library for: ", meta$rank, " ", meta$taxon)
    return(NULL)
  }

  pop <- read_csv(meta$path, show_col_types = FALSE)

  out <- pop |>
    filter(rank == "peptide_id", feature %in% pep_ids) |>
    transmute(
      peptide_id = feature,
      rank       = meta$rank,
      feature    = meta$taxon,
      prop1,
      prop2
    )

  if (nrow(out) == 0) {
    warning("0 matching rows in POP table for: ", meta$rank, " ", meta$taxon)
    return(NULL)
  }

  message(sprintf("    -> %d peptides retained (library had %d)", nrow(out), length(pep_ids)))
  out
}

message("Processing files...")
results <- map(file_meta, process_one)

# -- 4. name tables effect_A, effect_B, … -------------------------------------
effect_labels  <- paste0("effect_", LETTERS[seq_along(results)])
names(results) <- effect_labels
results        <- Filter(Negate(is.null), results)

# -- 5. save -------------------------------------------------------------------
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

iwalk(results, function(df, label) {
  out_path <- file.path(OUT_DIR, paste0(label, ".csv"))
  write_csv(df, out_path)
  message(sprintf("  Saved %s (%d rows) -> %s", label, nrow(df), out_path))
})

message("Done. ", length(results), " effect template(s) written to: ", OUT_DIR) #logs
