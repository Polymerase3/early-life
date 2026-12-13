################################################################################
############### REVIEW: DELTA VALIDATION - FETCH ALL ANCHOR CONTROLS ###########
################################################################################
# reviewer concern (comments 5 and 7): DELTA is a new method and the manuscript
# provides no formal validation - no type-I / FDR calibration, no power, no
# robustness to unequal repertoire richness, small n, annotation size or
# overlapping peptide correlation, and no benchmark against an established
# method.
#
# The anchor samples are the resource that makes an EMPIRICAL! null possible:
# the same serum sample is IPd in quadruplicate on every plate, so any two
# random groups of anchors differ by technical noise alone. Splitting them at
# random gives a null that carries the real peptide correlation structure, the
# real prevalence spectrum and the real richness variability - none of which a
# parametric simulation reproduces.
#
# R/33-review-batch-effects.R pulled the anchors for the R25/R26/R27 plates
# only, because the batch argument concerned the plates the study ran on. Here
# we want statistical power for the null, so this script pulls EVERY@ anchor
# currently in the database, regardless of plate or run
#
# run/plate are parsed from the file name (^R<run>P<plate>_)
#
# outputs:
#   data/review_validation/{counts,zigp_norm}/     - downloaded payloads
#   data/review_validation/anchor_manifest.csv     - run/plate/well per anchor
#   data/review_validation/anchors_full.parquet    - long table, expanded exist
#   data/review_validation/anchors_exist.rds       - sparse sample x peptide
#   data/review_validation/anchor_richness.csv     - richness per anchor
################################################################################

library(dplyr)
library(readr)
library(tidyr)
library(tibble)
library(arrow)
library(Matrix)
library(phiperio)

set.seed(632961)

NOXDB_VENV   <- "~/Documents/tools/lab/phiper-db/.venv"
DATA_DIR     <- "data/review_validation"
STORAGE_ROOT <- "/lisc/data/work/ccr/mariaDB"

# only anchors
ANCHOR_RE <- "^R[0-9]+P[0-9]+_[0-9]+_Anchor_[0-9]+_"

# Re-list the remote directory even if a manifest is already on disk. Set to
# TRUE when new runs have been added to the database since the last pull.
FORCE_LIST <- FALSE

args <- commandArgs(trailingOnly = TRUE)
for (arg in args) {
  if (grepl("=", arg)) {
    parts <- strsplit(arg, "=")[[1]]
    if (parts[1] == "FORCE_LIST") FORCE_LIST <- tolower(parts[2]) %in% c("true", "t", "1")
  }
}

dir.create(file.path(DATA_DIR, "counts"),    recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(DATA_DIR, "zigp_norm"), recursive = TRUE, showWarnings = FALSE)

# parse run / plate / well / replicate out of an anchor sample name
parse_anchors <- function(sample_name) {
  tibble(sample_name = sample_name) %>%
    mutate(
      run_id    = sub("^(R[0-9]+)P[0-9]+_.*$", "\\1", sample_name),
      plate_id  = sub("^R[0-9]+(P[0-9]+)_.*$", "\\1", sample_name),
      run_plate = sub("^(R[0-9]+P[0-9]+)_.*$", "\\1", sample_name),
      well      = as.integer(sub("^R[0-9]+P[0-9]+_([0-9]+)_.*$", "\\1", sample_name)),
      replicate = as.integer(sub("^.*_Anchor_([0-9]+)_.*$", "\\1", sample_name))
    )
}

# =============================================================================
# 1) download every anchor in the database
# =============================================================================
# take whatever anchors exist in the noxDB
manifest_path <- file.path(DATA_DIR, "anchor_manifest.csv")

manifest_is_complete <- function() {
  if (FORCE_LIST || !file.exists(manifest_path)) return(FALSE)
  m <- read_csv(manifest_path, show_col_types = FALSE)
  if (nrow(m) == 0) return(FALSE)
  all(file.exists(file.path(DATA_DIR, "counts",    paste0(m$sample_name, ".count.gz")))) &&
    all(file.exists(file.path(DATA_DIR, "zigp_norm", paste0(m$sample_name, ".csv"))))
}

if (manifest_is_complete()) {
  anchors <- read_csv(manifest_path, show_col_types = FALSE)
  message(sprintf("manifest complete - %d anchors already on disk, skipping download",
                  nrow(anchors)))
} else {
  library(reticulate)
  use_virtualenv(NOXDB_VENV, required = TRUE)
  noxdb   <- import("noxdb")
  fetch   <- import("noxdb.fetch")
  pathlib <- import("pathlib")

  # _Transport resolves to SFTP through the SSH gateway when ~/.my.cnf defines
  # [noxdb-ssh], and to a plain file copy when running on LiSC itself
  creds     <- fetch$`_ssh_credentials`()
  transport <- fetch$`_Transport`(creds)
  transport$`__enter__`()
  on.exit(transport$close(), add = TRUE)

  message("listing ", file.path(STORAGE_ROOT, "counts"), " ...")
  count_files <- unlist(transport$`_sftp`$listdir(file.path(STORAGE_ROOT, "counts")))
  samples <- sub("\\.count\\.gz$", "", count_files)
  samples <- sort(samples[grepl(ANCHOR_RE, samples)])

  stopifnot("no anchor samples found in the counts directory" = length(samples) > 0)
  anchors <- parse_anchors(samples)

  message(sprintf("%d anchors found across %d run-plates (%d runs)",
                  nrow(anchors), n_distinct(anchors$run_plate),
                  n_distinct(anchors$run_id)))

  transfers <- bind_rows(
    anchors %>% mutate(file_type = "counts",
                       src  = file.path(STORAGE_ROOT, "counts", paste0(sample_name, ".count.gz")),
                       dest = file.path(DATA_DIR, "counts", paste0(sample_name, ".count.gz"))),
    anchors %>% mutate(file_type = "zigp_norm",
                       src  = file.path(STORAGE_ROOT, "zigp", paste0(sample_name, ".csv")),
                       dest = file.path(DATA_DIR, "zigp_norm", paste0(sample_name, ".csv")))
  )

  todo <- transfers %>% filter(!file.exists(dest))
  message(sprintf("%d/%d files missing - downloading", nrow(todo), nrow(transfers))) #logs

  # ome anchors may have a counts file but no ZIGP payload (or vice versa) if a
  # run was only partially processed. It shouldnt theoretically happen, but noxDB is not finished
  # yet, so errors may occur. Record the failures rather than aborting
  # the whole pull, then drop those anchors from the manifest below
  failed <- character(0)
  for (i in seq_len(nrow(todo))) {
    ok <- tryCatch({
      transport$fetch(todo$src[i], pathlib$Path(todo$dest[i]))
      TRUE
    }, error = function(e) {
      message(sprintf("  ! failed: %s (%s)", basename(todo$src[i]), conditionMessage(e)))
      FALSE
    })
    if (!ok) failed <- c(failed, todo$sample_name[i])
    if (i %% 50L == 0L) message(sprintf("  %d/%d", i, nrow(todo)))
  }

  transport$close()

  if (length(failed) > 0) {
    failed <- unique(failed)
    message(sprintf("dropping %d anchors with incomplete payloads", length(failed)))
    anchors <- anchors %>% filter(!sample_name %in% failed)
  }

  # keep only anchors where both payloads actually landed
  anchors <- anchors %>%
    filter(file.exists(file.path(DATA_DIR, "counts",    paste0(sample_name, ".count.gz"))),
           file.exists(file.path(DATA_DIR, "zigp_norm", paste0(sample_name, ".csv"))))

  write_csv(anchors, manifest_path)
}

message(sprintf("%d anchors across %d run-plates", nrow(anchors), n_distinct(anchors$run_plate)))
print(anchors %>% count(run_id, plate_id) %>% arrange(run_id, plate_id), n = Inf)

# =============================================================================
# 2) data import
# =============================================================================
# the ZIGP files hold only the enriched peptides, so `exist` comes from the
# expansion to the full sample x peptide grid - same construction as the main
# pipeline in R/01-data-prepare.R and as R/33.
zigp_files <- file.path(DATA_DIR, "zigp_norm", paste0(anchors$sample_name, ".csv"))

import_dir <- file.path(DATA_DIR, "zigp_norm_import")
unlink(import_dir, recursive = TRUE)
dir.create(import_dir, showWarnings = FALSE)
file.symlink(normalizePath(zigp_files), file.path(import_dir, basename(zigp_files)))

withr::with_preserve_seed({
  ps <- phiperio::convert_standard(
    data_long_path           = import_dir,
    sample_id_from_filenames = TRUE,
    peptide_id               = "ID",
    fold_change              = "fold_change",
    counts_input             = "input",
    counts_hit               = "count",
    peptide_library          = TRUE,
    materialise_table        = TRUE,
    auto_expand              = FALSE,
    n_cores                  = 10
  )
})

ps <- phiperio::expand_data(ps, add_exist = TRUE, exist_col = "exist") # actually auto_expand would work too, but whatever lol

ps <- dplyr::left_join(ps, anchors %>% select(sample_name, run_id, plate_id, run_plate),
                       by = c("sample_id" = "sample_name"), copy = "temp-table")

anchors_long <- ps$data_long %>%
  select(sample_id, peptide_id, exist, run_id, plate_id, run_plate) %>%
  collect() %>%
  mutate(exist = as.integer(exist))

arrow::write_parquet(anchors_long, file.path(DATA_DIR, "anchors_full.parquet"))
message(sprintf("wrote anchors_full.parquet: %d rows, %d samples, %d peptides",
                nrow(anchors_long), n_distinct(anchors_long$sample_id),
                n_distinct(anchors_long$peptide_id)))

# =============================================================================
# 3) sparse exist matrix
# =============================================================================
# the GSEA benchmark recomputes every peptide-level statistic on each of its
# phenotype permutations. Done on the long table that is prohibitive; done as a
# matrix product against a group-indicator vector it is a single BLAS call. The
# matrix is ~2-5% dense, so the sparse form costs a fraction of the parquet!
samp_lvl <- sort(unique(anchors_long$sample_id))
pep_lvl  <- sort(unique(anchors_long$peptide_id))

hits <- anchors_long %>% filter(exist == 1L)

exist_mat <- Matrix::sparseMatrix(
  i        = match(hits$sample_id,  samp_lvl),
  j        = match(hits$peptide_id, pep_lvl),
  x        = 1,
  dims     = c(length(samp_lvl), length(pep_lvl)),
  dimnames = list(samp_lvl, pep_lvl)
)

saveRDS(exist_mat, file.path(DATA_DIR, "anchors_exist.rds"))
message(sprintf("wrote anchors_exist.rds: %d x %d, %.2f%% dense",
                nrow(exist_mat), ncol(exist_mat),
                100 * Matrix::nnzero(exist_mat) / prod(dim(exist_mat))))

# =============================================================================
# 4) richness per anchor
# =============================================================================
# used in two ways downstream: as the stratifier for the richness-imbalanced null
# arm in R/39, and as the prevalence spectrum the GSEA background is drawn from
# in R/40
richness <- tibble(
  sample_id = rownames(exist_mat),
  richness  = as.integer(Matrix::rowSums(exist_mat))
) %>%
  left_join(anchors %>% select(sample_name, run_id, plate_id, run_plate, replicate),
            by = c("sample_id" = "sample_name")) %>%
  arrange(richness)

write_csv(richness, file.path(DATA_DIR, "anchor_richness.csv"))

message("richness across anchors:")
print(summary(richness$richness))
print(richness %>%
        group_by(run_id) %>%
        summarise(n = n(), min = min(richness), median = median(richness),
                  max = max(richness), .groups = "drop"))

message("done.")
