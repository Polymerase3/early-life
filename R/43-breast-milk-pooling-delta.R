#!/usr/bin/env Rscript
################################################################################
###### REVIEWER RESPONSE: FIGURE 3d-g WITHOUT THE POOLED MILK TIMEPOINTS #######
################################################################################
## The reviewer objected to pooling the raw breast-milk collection timepoints
## when `timepoint_recoded` is built in R/01-data-prepare.R:671-673:
##     W2 (T3) -> M1 (T4)      M2 (T5) -> M3 (T6)
## R/42-breast-milk-pooling-check.R answered that for panels 3a-c, where the
## all-timepoints restriction leaves only 2 W2 samples and no M2 at all.
##
## Panels 3d-g are a different matter. They are DELTA/POP results on the full
## per-timepoint groups, so every pooled sample is in play:
##     mom_milk_T4 = 84 M1 +  8 W2        mom_milk_T6 = 87 M3 + 7 M2
## This script therefore re-runs the underlying comparisons with W2 and M2
## dropped, rebuilds the four panels, and quantifies what moved.
##
## PANEL MAP (established from main_figures/inkscape_figures/final_exports/figure3.png)
##   3d  mom_milk_T4_vs_mom_milk_T7   BM_M1 vs BM_M6      n 51 -> 49
##   3e  mom_serum_T2_vs_mom_milk_T4  BM_M1 vs M_B        n 72 -> 65
##   3f  kid_serum_T6_vs_mom_milk_T6  BM_M3 vs I_M3       n 85 -> 78
##   3g  NES concordance (R/24-sankey-fig2.R):
##         x  kid_serum_T2_vs_kid_serum_T6   pure infant serum, 60 -> 60,
##            i.e. UNAFFECTED - the published table is reused verbatim
##         y  kid_serum_T6_vs_mom_milk_T6, sign reversed - re-run with 3f
##
## HOW THE RE-RUN STAYS COMPARABLE
##   * Input is `results/results/<cmp>/<cmp>_data.rds`, the exact frame that
##     R/03-analysis.R handed to compute_delta()/ph_prevalence_compare(). The
##     only edit is the row filter, so nothing else can drift.
##   * Raw timepoints come from sample_id via R/42's parse_raw_tp(), with the
##     same assertions against the timepoint vocabulary and the recoding rule.
##   * After dropping W2/M2 the pairing filter is re-applied, exactly as
##     R/03-analysis.R does: keep pairing units present in BOTH arms.
##   * phiper 0.2.6, and the compute_delta()/ph_prevalence_compare() arguments
##     copied literally from R/03-analysis.R:439-462 and :543-570. This script
##     sits outside the R/33+ 0.4.2 range on purpose; see README.md.
##
## BASELINE. The comparison is against the tables already on disk under
## results/results/, which were produced by the same version through the same
## code path. The one uncontrolled term is permutation Monte-Carlo noise:
## B = 150000 gives SE ~ 0.00056 at p = 0.05, so a feature sitting on the
## threshold can cross it by chance. concordance_summary.csv reports how many
## of the observed flips are inside that band.
##
## NOTE ON THE PUBLISHED INSET NUMBERS. Figure 3 prints 1085 / 1192 / 1222
## independent tests for d/e/f. Those predate the FDR dedup-key correction
## documented in the header of R/10-fdr.R; the corrected tables on disk give
## 1871 / 1926 / 1842. Concordance runs against the corrected baseline, and
## both numbers are carried in concordance_panel_counts.csv.
##
## Cost: three compute_delta() runs at B = 150000, ~40-70 min each. The work is
## dispatch-bound rather than permutation-bound - a B = 2000 pilot runs at
## essentially the same contrast rate - so lowering B buys much less than it
## looks like it should.
##
## Environment:
##   BMP_PERM, BMP_CORES, BMP_MAXGB   permutations, workers, future memory cap
##   BMP_PHIPER_LIB                   library holding phiper 0.2.6
##   BMP_PANELS=d[,e,f]               restrict to named panels (one per SLURM task)
##   BMP_COMPUTE_ONLY=TRUE            stop after DELTA/POP, skip figures
##   BMP_SKIP_COMPUTE=TRUE            figures and concordance only, from disk
## A restricted BMP_PANELS run is compute-only by construction: the panels and
## the concordance tables need all four at once. Cluster deployment is in
## review/breast_milk_pooling/slurm/DEPLOY.md.
##
## Output -> review/breast_milk_pooling/delta/
##   excluded_samples.csv, sample_sizes.csv
##   <cmp>/POP_framework/single_peptide.csv
##   <cmp>/DELTA_framework/{delta_table.csv,delta_table_fdr.csv,log.txt}
##   fig3{d,e,f,g}_no_pooling.{svg,png}   - W2/M2 excluded
##   fig3{d,e,f,g}_baseline.{svg,png}     - same code on the published tables
##   concordance_panel_counts.csv, concordance_features.csv,
##   concordance_summary.csv, changed_significance.csv,
##   highlighted_features_check.csv, fig3g_quadrant_shift.csv
################################################################################

## -- phiper 0.2.6 -------------------------------------------------------------
## The default library holds 0.4.2 locally and 0.4.3 in the LiSC conda env, both
## of which dropped ph_prevalence_compare() and whose compute_delta() takes a
## perm_method argument 0.2.6 does not have. Re-running the published
## comparisons means running the published version.
## BMP_PHIPER_LIB points at the 0.2.6 library; see review/breast_milk_pooling/slurm/DEPLOY.md.
.libPaths(c(path.expand(Sys.getenv("BMP_PHIPER_LIB", "~/R/phiper-0.2.6")), .libPaths()))

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
  library(ggplot2)
  library(digest)
  library(phiper)
})

## ggrepel is used only to label panel 3g, and it is not in the LiSC conda env.
## Attaching it at the top would abort a compute-only cluster run over a
## dependency that stage never touches, so it is required where it is used.

if (packageVersion("phiper") != "0.2.6") {
  stop("phiper 0.2.6 required, found ", packageVersion("phiper"),
       ". Populate ~/R/phiper-0.2.6 first.", call. = FALSE)
}

set.seed(632961)   # R/03-analysis.R:11

OUT_DIR  <- file.path("review", "breast_milk_pooling", "delta")
BASE_DIR <- file.path("results", "results")
PEPLIB   <- file.path("results", "peptide_library.rds")

B_PERM  <- as.integer(Sys.getenv("BMP_PERM", "150000"))
N_CORES <- as.integer(Sys.getenv("BMP_CORES", "16"))   # published logs: workers 16
MAX_GB  <- as.numeric(Sys.getenv("BMP_MAXGB", "40"))
SKIP_COMPUTE <- toupper(Sys.getenv("BMP_SKIP_COMPUTE", "FALSE")) %in% c("TRUE", "T", "1")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

BH_CUTOFF  <- 0.1
SIG_CUTOFF <- 0.05

## Montserrat is what theme_phip() asks for; registering it here rather than
## leaning on R/01-data-prepare.R, which this script never sources.
MONTSERRAT <- path.expand("~/.local/share/fonts/montserrat/Montserrat[wght].ttf")
FONT <- ""
if (file.exists(MONTSERRAT) &&
    requireNamespace("sysfonts", quietly = TRUE) &&
    requireNamespace("showtext", quietly = TRUE)) {
  sysfonts::font_add("Montserrat", regular = MONTSERRAT)
  showtext::showtext_auto()
  showtext::showtext_opts(dpi = 300)
  FONT <- "Montserrat"
}
theme_panel <- function(base_size = 11) phiper::theme_phip(base_size = base_size,
                                                          base_family = FONT)

################################################################################
## 1. raw timepoint recovery -- identical to R/42-breast-milk-pooling-check.R
################################################################################

TP_VOCAB    <- c("P12", "P28", "B", "W2", "M1", "M2", "M3", "M6", "M12")
POOLED_INTO <- c(W2 = "M1", M2 = "M3")

## sample_id looks like  R25P01_01_<participant>-K-M12-EDTA-1_LLNext_P1_A_T_C2
## the material token varies (EDTA / Melk / Nav-EDTA), the timepoint is always
## the field directly after -K- (kid) or -M- (mother).
parse_raw_tp <- function(sample_id) {
  tp <- sub("^.*?_[0-9]+_[0-9]+-[KM]-([A-Za-z0-9]+)-.*$", "\\1", sample_id)
  bad <- setdiff(unique(tp), TP_VOCAB)
  if (length(bad)) {
    stop("unparsable timepoint token(s) in sample_id: ",
         paste(bad, collapse = ", "), call. = FALSE)
  }
  tp
}

## the recoding rule must reproduce from sample_metadata.csv before anything
## downstream is allowed to depend on the parse
verify_recoding <- function() {
  sm <- readr::read_csv("data/sample_metadata.csv", show_col_types = FALSE,
                        col_types = readr::cols(subject_id = readr::col_character(),
                                                dyade = readr::col_character())) %>%
    dplyr::select(sample_id, big_group, timepoint_recoded) %>%
    dplyr::mutate(raw_tp = parse_raw_tp(sample_id))

  chk <- sm %>%
    dplyr::filter(big_group == "mom_milk", raw_tp %in% names(POOLED_INTO)) %>%
    dplyr::mutate(expected = unname(POOLED_INTO[raw_tp])) %>%
    dplyr::left_join(
      tibble::tibble(timepoint_recoded = c("T4", "T6", "T7"),
                     recoded_lbl = c("M1", "M3", "M6")),
      by = "timepoint_recoded"
    )
  stopifnot(identical(chk$expected, chk$recoded_lbl))
  message("recoding rule verified on ", nrow(chk), " pooled milk samples")
  invisible(TRUE)
}

################################################################################
## 2. comparison specification
################################################################################

## Display labels for the group flags, as printed on Figure 3.
GROUP_LBL <- c(
  mom_milk_T4  = "BM_M1", mom_milk_T6  = "BM_M3", mom_milk_T7  = "BM_M6",
  mom_serum_T2 = "M_B",   kid_serum_T6 = "I_M3",  kid_serum_T2 = "I_B"
)

## x_group / y_group give the axis orientation of the published panel; the POP
## table's own group1/group2 decide which percent column feeds which axis, so
## the R/08-custom-scatters.R `swap` flag is derived rather than restated.
COMPARISONS <- list(
  d = list(
    panel      = "d",
    id         = "mom_milk_T4_vs_mom_milk_T7",
    paired_col = "subject_id",
    x_group    = "mom_milk_T4",
    y_group    = "mom_milk_T7",
    x_lab      = "Percent of breast milk samples at month 1 (BM_M1)\nin whom a peptide is significantly bound",
    y_lab      = "Percent of breast milk samples\nat month 6 (BM_M6)",
    hdr_col    = "#3953A4",
    published  = list(n = 51, tests = 1085)
  ),
  e = list(
    panel      = "e",
    id         = "mom_serum_T2_vs_mom_milk_T4",
    paired_col = "dyade_recoded",
    x_group    = "mom_milk_T4",
    y_group    = "mom_serum_T2",
    x_lab      = "Percent of breast milk samples at month 1 (BM_M1)\nin whom a peptide is significantly bound",
    y_lab      = "Percent of mothers at birth\n(M_B, serum samples)",
    hdr_col    = "#8B1A1A",
    published  = list(n = 72, tests = 1192)
  ),
  f = list(
    panel      = "f",
    id         = "kid_serum_T6_vs_mom_milk_T6",
    paired_col = "dyade_recoded",
    x_group    = "mom_milk_T6",
    y_group    = "kid_serum_T6",
    x_lab      = "Percent of breast milk samples at month 3 (BM_M3)\nin whom a peptide is significantly bound",
    y_lab      = "Percent of infants at month 3 (I_M3)\nin whom a peptide is significantly bound",
    hdr_col    = "#2E8B57",
    published  = list(n = 85, tests = 1222)
  )
)

## panel g's x axis: infant serum only, no milk sample enters it, so it is
## unaffected by the pooling and the published table is used as-is
G_X_COMPARISON <- "kid_serum_T2_vs_kid_serum_T6"
G_Y_COMPARISON <- "kid_serum_T6_vs_mom_milk_T6"

## BMP_PANELS restricts the run to named panels, for pilots and for
## one-comparison-per-task cluster jobs; the role CMP_KEY plays in
## R/03-analysis.R and VACC_ARMS in R/41-vaccination-delta.R.
COMPARISONS_ALL <- COMPARISONS
panels_env <- Sys.getenv("BMP_PANELS", "")
if (nzchar(panels_env)) {
  wanted <- trimws(strsplit(panels_env, ",")[[1]])
  unknown <- setdiff(wanted, names(COMPARISONS_ALL))
  if (length(unknown)) {
    stop("Unknown panel(s) in BMP_PANELS: ", paste(unknown, collapse = ", "),
         ". Available: ", paste(names(COMPARISONS_ALL), collapse = ", "),
         call. = FALSE)
  }
  COMPARISONS <- COMPARISONS_ALL[wanted]
}
FULL_SCOPE <- identical(names(COMPARISONS), names(COMPARISONS_ALL))

## The figures and the concordance tables need all four panels at once, so a
## restricted run is compute-only whether it was asked for or not. BMP_COMPUTE_ONLY
## also lets a full cluster run stop before the plotting stage, which wants
## ggrepel and a font the compute nodes have no reason to carry.
COMPUTE_ONLY <- toupper(Sys.getenv("BMP_COMPUTE_ONLY", "FALSE")) %in% c("TRUE", "T", "1")
if (!FULL_SCOPE && !COMPUTE_ONLY) {
  message("BMP_PANELS is set, so this run is compute-only; ",
          "re-run with BMP_SKIP_COMPUTE=TRUE for the figures.")
  COMPUTE_ONLY <- TRUE
}

################################################################################
## 3. re-run: POP + DELTA with W2/M2 dropped
################################################################################

## R/03-analysis.R:543-570, argument for argument.
DELTA_RANK_COLS <- c(
  "phylum", "class", "order", "family", "genus", "species",
  "is_auto", "is_infect", "is_EBV", "is_toxin", "is_PNP", "is_EM",
  "is_MPA", "is_patho", "is_probio", "is_IgA", "is_flagellum", "is_allergens",
  "anno_other", "anno_eucaryotic_pathogens", "anno_animals",
  "anno_fly_worm_bee_cocroach_mite_mosquito", "anno_plant_grass",
  "anno_is_fungi", "anno_fungi_type", "anno_is_food",
  "anno_food_subcategory", "anno_food_item", "anno_bacteria_archaea",
  "anno_is_homo_sapiens", "anno_viruses_bacteriophage", "anno_is_lacto_phage"
)

DELTA_RANK_FEATURE_KEEP <- list(
  phylum = NULL, class = NULL, order = NULL, family = NULL, genus = NULL, species = NULL,
  is_auto = "TRUE", is_infect = "TRUE", is_EBV = "TRUE", is_toxin = "TRUE",
  is_PNP = "TRUE", is_EM = "TRUE", is_MPA = "TRUE", is_patho = "TRUE",
  is_probio = "TRUE", is_IgA = "TRUE", is_flagellum = "TRUE", is_allergens = "TRUE",
  anno_is_fungi = "TRUE", anno_is_food = "TRUE", anno_is_homo_sapiens = "TRUE",
  anno_is_lacto_phage = "TRUE"
)

## R/03-analysis.R:529 -- the character coercion is what makes
## rank_feature_keep = "TRUE" match anything at all
load_peplib <- function() {
  peplib <- readRDS(PEPLIB)
  peplib[] <- lapply(peplib, as.character)
  peplib
}

## Drop the pooled samples, then restore R/03's pairing invariant: a pairing
## unit is kept only while it still has a sample in both arms. Dropping a W2
## milk sample therefore also drops its paired serum sample, which is why
## panel e loses 7 dyads rather than 7 milk samples.
prepare_data <- function(spec) {
  rds <- file.path(BASE_DIR, spec$id, paste0(spec$id, "_data.rds"))
  if (!file.exists(rds)) {
    stop("missing cached comparison input: ", rds,
         "\nrun the corresponding comparison of R/03-analysis.R first", call. = FALSE)
  }
  dat <- readRDS(rds)

  samples <- dat %>%
    dplyr::distinct(sample_id, group_char, !!rlang::sym(spec$paired_col)) %>%
    dplyr::mutate(raw_tp = parse_raw_tp(sample_id),
                  pooled = raw_tp %in% names(POOLED_INTO))

  dropped <- samples %>% dplyr::filter(pooled)

  keep_units <- samples %>%
    dplyr::filter(!pooled) %>%
    dplyr::group_by(!!rlang::sym(spec$paired_col)) %>%
    dplyr::filter(dplyr::n_distinct(group_char) == 2L) %>%
    dplyr::ungroup() %>%
    dplyr::pull(!!rlang::sym(spec$paired_col)) %>%
    unique()

  keep_samples <- samples %>%
    dplyr::filter(!pooled, .data[[spec$paired_col]] %in% keep_units) %>%
    dplyr::pull(sample_id)

  list(
    data = dat %>% dplyr::filter(sample_id %in% keep_samples),
    before = samples,
    dropped = dropped %>% dplyr::mutate(comparison = spec$id, panel = spec$panel,
                                        pooled_into = unname(POOLED_INTO[raw_tp])),
    kept_samples = keep_samples
  )
}

## Same key as delta_stratum_keys() in R/25-utils.R -- sha1 over the sorted
## peptide set behind each stratum -- but with the peptide universe handed in.
## R/25 rebuilds the universe by resolving the group labels as parquet flag
## columns, which cannot describe a subset the parquet does not know about.
## This is the same accommodation R/41-vaccination-delta.R makes.
stratum_keys_from_universe <- function(used_peptides, peplib, rank_cols) {
  lib <- peplib[peplib$peptide_id %in% used_peptides, , drop = FALSE]

  dplyr::bind_rows(lapply(intersect(rank_cols, names(lib)), function(rk) {
    vals <- as.character(lib[[rk]])
    keep <- !is.na(vals) & nzchar(vals)
    if (!any(keep)) return(NULL)
    split_pep <- split(lib$peptide_id[keep], vals[keep])
    tibble::tibble(
      rank = rk,
      feature = names(split_pep),
      n_peptides_rebuilt = lengths(split_pep, use.names = FALSE),
      pep_set_hash = vapply(
        split_pep,
        function(p) digest::digest(sort(unique(as.character(p))), algo = "sha1"),
        character(1), USE.NAMES = FALSE
      )
    )
  }))
}

## Strata whose rebuilt peptide count does not reproduce n_peptides_used are
## left un-collapsed rather than merged on a guess -- as in R/25-utils.R.
attach_keys <- function(delta_df, keys) {
  joined <- dplyr::left_join(delta_df, keys, by = c("rank", "feature"))
  verified <- !is.na(joined$pep_set_hash) &
    !is.na(joined$n_peptides_used) &
    joined$n_peptides_rebuilt == joined$n_peptides_used
  joined$key_verified <- verified
  joined$test_id <- ifelse(
    verified,
    paste(joined$pep_set_hash, joined$group1, joined$group2, sep = "|"),
    paste("unverified", joined$rank, joined$feature,
          joined$group1, joined$group2, sep = "|")
  )
  joined
}

## R/10-fdr.R: BH over p_perm plus an empirical null from locfdr, both computed
## on the deduplicated set and then broadcast back onto every row.
apply_fdr <- function(delta_df, used_peptides, peplib) {
  keys <- stratum_keys_from_universe(used_peptides, peplib, DELTA_RANK_COLS)
  delta_df <- attach_keys(delta_df, keys)

  n_unverified <- sum(!delta_df$key_verified)
  if (n_unverified > 0) {
    warning(n_unverified, " strata could not be verified against n_peptides_used; ",
            "these are left un-collapsed.")
  }

  uniq <- delta_df %>%
    dplyr::distinct(test_id, .keep_all = TRUE) %>%
    dplyr::mutate(p_adj_bh = p.adjust(p_perm, method = "BH"))

  uniq$fdr_emp_null <- NA_real_
  z <- uniq$T_obs_stand
  ok <- is.finite(z)
  if (any(ok)) {
    ef <- tryCatch(locfdr::locfdr(z[ok], plot = 0, df = 7, nulltype = 1),
                   error = function(e) {
                     warning("locfdr failed: ", conditionMessage(e)); NULL
                   })
    if (!is.null(ef) && !is.null(ef$fdr) && length(ef$fdr) == sum(ok)) {
      uniq$fdr_emp_null[ok] <- ef$fdr
    }
  }

  out <- delta_df %>%
    dplyr::left_join(dplyr::select(uniq, test_id, p_adj_bh, fdr_emp_null),
                     by = "test_id")

  message(sprintf("  FDR: rows %d | tests %d | unverified %d | BH q<%.2f: %d",
                  nrow(out), nrow(uniq), n_unverified, BH_CUTOFF,
                  sum(uniq$p_adj_bh < BH_CUTOFF, na.rm = TRUE)))
  out
}

## ph_prevalence_compare() returns a data frame in some builds and a wrapper in
## others; R/03-analysis.R:400-419 handles both, so this does too.
extract_pop_tbl <- function(obj) {
  if (is.data.frame(obj)) return(tibble::as_tibble(obj))
  for (nm in c("data", "table", "tbl", "df", "result", "results")) {
    if (!is.null(obj[[nm]])) return(tibble::as_tibble(obj[[nm]]))
  }
  out <- try(tibble::as_tibble(obj), silent = TRUE)
  if (!inherits(out, "try-error")) return(out)
  tibble::as_tibble(as.data.frame(obj))
}

run_comparison <- function(spec, peplib) {
  message("\n=== panel ", spec$panel, ": ", spec$id, " ===")
  out_cmp   <- file.path(OUT_DIR, spec$id)
  pop_dir   <- file.path(out_cmp, "POP_framework")
  delta_dir <- file.path(out_cmp, "DELTA_framework")
  dir.create(pop_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(delta_dir, recursive = TRUE, showWarnings = FALSE)

  prep <- prepare_data(spec)
  dat  <- prep$data

  n_tbl <- dat %>%
    dplyr::distinct(sample_id, group_char) %>%
    dplyr::count(group_char, name = "n_after")
  message("  kept: ", paste(n_tbl$group_char, n_tbl$n_after, collapse = " | "),
          "  (dropped ", nrow(prep$dropped), " pooled samples)")

  ## ---- POP, peptide level: R/03-analysis.R:439-448 --------------------------
  prev_pep <- phiper::ph_prevalence_compare(
    x                 = dat,
    group_cols        = "group_char",
    rank_cols         = "peptide_id",
    compute_ratios_db = TRUE,
    paired            = spec$paired_col,
    parallel          = TRUE,
    collect           = TRUE
  )
  pep_tbl <- extract_pop_tbl(prev_pep)
  readr::write_csv(pep_tbl, file.path(pop_dir, "single_peptide.csv"))

  ## ---- DELTA: R/03-analysis.R:543-570 --------------------------------------
  res <- phiper::compute_delta(
    x                 = dat,
    exist_col         = "exist",
    rank_cols         = DELTA_RANK_COLS,
    group_cols        = "group_char",
    peptide_library   = peplib,
    B_permutations    = B_PERM,
    weight_mode       = "equal",
    stat_mode         = "srlr_paired",   # all three panels are longitudinal
    winsor_z          = Inf,
    rank_feature_keep = DELTA_RANK_FEATURE_KEEP,
    log               = TRUE,
    log_file          = file.path(delta_dir, "log.txt"),
    paired_by         = spec$paired_col
  )
  res <- as.data.frame(res)
  readr::write_csv(res, file.path(delta_dir, "delta_table.csv"))

  ## ---- FDR ------------------------------------------------------------------
  used_peptides <- dat %>%
    dplyr::filter(exist > 0) %>%
    dplyr::distinct(peptide_id) %>%
    dplyr::pull(peptide_id)

  res_fdr <- apply_fdr(res, used_peptides, peplib)
  readr::write_csv(res_fdr, file.path(delta_dir, "delta_table_fdr.csv"))

  ## written per comparison so an array run leaves no shared file for its
  ## siblings to race on; the aggregate copies are rebuilt from disk below
  readr::write_csv(prep$dropped, file.path(out_cmp, "excluded_samples.csv"))

  list(
    n_tbl = n_tbl %>% dplyr::mutate(panel = spec$panel, comparison = spec$id,
                                    .before = 1),
    dropped = prep$dropped
  )
}

################################################################################
## 4. panel rendering
################################################################################

## the six species carrying the Figure 3d-f legend, R/08-custom-scatters.R:1801
LEGEND_SPECIES <- c(
  "Staphylococcus aureus",
  "Barnesiella intestinihominis",
  "Lactobacillales",
  "Lymphocryptovirus humangamma4",
  "Escherichia coli",
  "Alphainfluenzavirus influenzae"   # last = drawn on top
)

## R/08-custom-scatters.R:58-74 then :1810-1812
PALETTE_MANUAL <- c(
  "#1B9E77", "#B2182B", "#7570B3", "#E7298A", "#c96b6b", "#E6AB02", "#A6761D",
  "#1F78B4", "#B2DF8A", "#FB9A99", "#CAB2D6", "#6A3D9A", "#FF7F00"
)
LEGEND_COLS <- setNames(
  colorRampPalette(PALETTE_MANUAL)(max(3, length(LEGEND_SPECIES)))[seq_along(LEGEND_SPECIES)],
  LEGEND_SPECIES
)
LEGEND_COLS["Staphylococcus aureus"]          <- PALETTE_MANUAL[2]
LEGEND_COLS["Alphainfluenzavirus influenzae"] <- PALETTE_MANUAL[1]

normalize_feature_key <- function(x) tolower(gsub("[^a-z0-9]", "", as.character(x)))

## R/08-custom-scatters.R:805-828
highlight_peptides <- function(peplib_df, labels) {
  target <- tibble::tibble(cat_label = labels,
                           feature_key = normalize_feature_key(labels))
  tax_cols <- intersect(
    c("species", "genus", "family", "order", "class", "phylum",
      "anno_viruses_bacteriophage"),
    names(peplib_df)
  )
  peplib_df %>%
    dplyr::select(peptide_id, dplyr::all_of(tax_cols)) %>%
    tidyr::pivot_longer(-peptide_id, names_to = "rank_source",
                        values_to = "feature_value") %>%
    dplyr::filter(!is.na(feature_value)) %>%
    dplyr::mutate(feature_key = normalize_feature_key(feature_value)) %>%
    dplyr::inner_join(target, by = "feature_key") %>%
    dplyr::select(feature = peptide_id, cat_label) %>%
    dplyr::distinct()
}

## Deduplicated counts, exactly the quantities printed in the Figure 3d-f inset
## boxes (R/09-quick-look.R:288-307). T_obs_stand > 0 means "more in group1";
## verified against the published panels before this script was written.
inset_counts <- function(fdr_tbl) {
  d <- dplyr::distinct(fdr_tbl, test_id, .keep_all = TRUE)
  list(
    n_tests = nrow(d),
    g1 = d$group1[1],
    g2 = d$group2[1],
    raw_g1 = sum(d$p_perm < SIG_CUTOFF & d$T_obs_stand > 0, na.rm = TRUE),
    raw_g2 = sum(d$p_perm < SIG_CUTOFF & d$T_obs_stand < 0, na.rm = TRUE),
    bh_g1  = sum(d$p_adj_bh < BH_CUTOFF & d$T_obs_stand > 0, na.rm = TRUE),
    bh_g2  = sum(d$p_adj_bh < BH_CUTOFF & d$T_obs_stand < 0, na.rm = TRUE)
  )
}

## The inset is hand-drawn in data coordinates rather than composed as a grob,
## so it survives ggsave at any size without a second layout engine.
add_inset <- function(p, cnt, hdr_col, x0 = 1, x1 = 57, y_top = 99.5) {
  row_h <- 4.4
  y <- y_top - row_h * (0:3)
  col2 <- x0 + 0.60 * (x1 - x0)
  col3 <- x0 + 0.82 * (x1 - x0)

  ## milk group first, as printed
  milk_first <- grepl("^mom_milk", cnt$g1)
  rows <- if (milk_first) {
    list(c(cnt$g1, cnt$raw_g1, cnt$bh_g1), c(cnt$g2, cnt$raw_g2, cnt$bh_g2))
  } else {
    list(c(cnt$g2, cnt$raw_g2, cnt$bh_g2), c(cnt$g1, cnt$raw_g1, cnt$bh_g1))
  }

  p +
    annotate("rect", xmin = x0, xmax = x1, ymin = y[4] - row_h, ymax = y_top,
             fill = "white", colour = "grey20", linewidth = 0.35) +
    annotate("rect", xmin = x0, xmax = x1, ymin = y[2], ymax = y_top,
             fill = hdr_col, colour = "grey20", linewidth = 0.35) +
    annotate("text", x = (x0 + x1) / 2, y = y[1] - row_h / 2,
             label = paste0(cnt$n_tests, " independent tests"),
             colour = "white", fontface = "bold", size = 3.1, family = FONT) +
    annotate("text", x = x0 + 1.5, y = y[2] - row_h / 2, label = "Number of:",
             hjust = 0, size = 2.9, family = FONT) +
    annotate("text", x = col2, y = y[2] - row_h / 2, label = "Raw sig.",
             hjust = 0, size = 2.9, family = FONT) +
    annotate("text", x = col3, y = y[2] - row_h / 2, label = "BH sig.",
             hjust = 0, size = 2.9, family = FONT) +
    annotate("segment", x = x0, xend = x1, y = y[3], yend = y[3],
             colour = "grey60", linewidth = 0.25) +
    annotate("text", x = x0 + 1.5, y = y[3] - row_h / 2,
             label = paste0("More in ", GROUP_LBL[rows[[1]][1]]),
             hjust = 0, size = 2.9, family = FONT) +
    annotate("text", x = col2, y = y[3] - row_h / 2, label = rows[[1]][2],
             hjust = 0, size = 2.9, family = FONT) +
    annotate("text", x = col3, y = y[3] - row_h / 2, label = rows[[1]][3],
             hjust = 0, size = 2.9, fontface = "bold", family = FONT) +
    annotate("text", x = x0 + 1.5, y = y[4] - row_h / 2,
             label = paste0("More in ", GROUP_LBL[rows[[2]][1]]),
             hjust = 0, size = 2.9, family = FONT) +
    annotate("text", x = col2, y = y[4] - row_h / 2, label = rows[[2]][2],
             hjust = 0, size = 2.9, family = FONT) +
    annotate("text", x = col3, y = y[4] - row_h / 2, label = rows[[2]][3],
             hjust = 0, size = 2.9, fontface = "bold", family = FONT)
}

## R/08-custom-scatters.R:1860-1900, with the inset of R/09 laid over it
build_panel_def <- function(spec, pep_tbl, fdr_tbl, n_x, n_y, hl_map, subtitle) {
  ## orientation comes from the POP table itself, never from a hardcoded swap
  g1 <- pep_tbl$group1[1]
  if (!identical(g1, spec$x_group) && !identical(g1, spec$y_group)) {
    stop("POP group1 '", g1, "' matches neither axis of panel ", spec$panel)
  }
  swap <- !identical(g1, spec$x_group)

  pts <- pep_tbl %>%
    dplyr::select(feature, percent1, percent2) %>%
    dplyr::filter(!is.na(percent1), !is.na(percent2)) %>%
    dplyr::mutate(
      x_pct = if (swap) percent2 else percent1,
      y_pct = if (swap) percent1 else percent2,
      x_jit = pmin(pmax(jitter(x_pct, amount = 0.5), 0), 100),
      y_jit = pmin(pmax(jitter(y_pct, amount = 0.5), 0), 100)
    )

  hl <- pts %>%
    dplyr::inner_join(hl_map, by = "feature") %>%
    dplyr::mutate(cat_label = factor(cat_label, levels = LEGEND_SPECIES)) %>%
    dplyr::arrange(cat_label) %>%
    tidyr::drop_na(cat_label, x_jit, y_jit)

  cnt <- inset_counts(fdr_tbl)

  p <- ggplot(pts, aes(x = x_jit, y = y_jit)) +
    geom_point(colour = "grey70", alpha = 0.75, size = 1.1) +
    geom_point(data = hl, inherit.aes = FALSE,
               aes(x = x_jit, y = y_jit, colour = cat_label),
               size = 2.4, alpha = 0.85, na.rm = TRUE) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey20") +
    scale_colour_manual(values = LEGEND_COLS, name = "Functional groups",
                        na.value = "grey50", drop = FALSE) +
    coord_cartesian(xlim = c(0, 100), ylim = c(0, 100), expand = FALSE)

  add_inset(p, cnt, spec$hdr_col) +
    labs(
      title    = paste0("Figure 3", spec$panel, " - ", subtitle),
      subtitle = paste0(spec$id, "  |  ", GROUP_LBL[spec$x_group], " n = ", n_x,
                        ", ", GROUP_LBL[spec$y_group], " n = ", n_y),
      x = paste0(spec$x_lab, " (n = ", n_x, ")"),
      y = paste0(spec$y_lab, "\n(n = ", n_y, ")")
    ) +
    ## two columns, not three: "Alphainfluenzavirus influenzae" is wide enough
    ## that a three-column legend clips it at this figure width
    guides(colour = guide_legend(ncol = 2, byrow = TRUE,
                                 override.aes = list(size = 3))) +
    theme_panel() +
    theme(
      legend.position  = "bottom",
      legend.direction = "horizontal",
      legend.text      = element_text(size = 7),
      legend.title     = element_text(size = 8, face = "bold"),
      plot.title       = element_text(size = 12, face = "bold"),
      plot.subtitle    = element_text(size = 8, colour = "grey30"),
      axis.title       = element_text(size = 9),
      panel.grid       = element_blank()
    )
}

## R/24-sankey-fig2.R:30-51 -- one row per feature, the lowest p_perm wins
load_fdr_by_feature <- function(path) {
  d <- readr::read_csv(path, show_col_types = FALSE, name_repair = "unique_quiet")
  d <- dplyr::select(d, -dplyr::any_of("...1"))
  d %>%
    dplyr::mutate(feature = as.character(feature),
                  p_perm = as.numeric(p_perm),
                  T_obs_stand = as.numeric(T_obs_stand)) %>%
    dplyr::group_by(feature) %>%
    dplyr::slice_min(order_by = p_perm, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::select(feature, p_perm, T_obs_stand)
}

## the 26 features labelled on the published panel, R/24-sankey-fig2.R:466-474
G_LABELS <- c(
  "Bubalus bubalis", "milk", "Ovis aries", "Bos taurus", "Capra hircus",
  "Onchocercidae", "Brugia malayi", "Nicotiana tabacum", "Bacteroides nordii",
  "Phocaeicola coprocola", "Pecentumvirus LP0832", "Porcine epidemic diarrhea virus",
  "Pisum sativum", "Lupinus angustifolius", "Euroglyphus maynei", "Nectriaceae",
  "Fusarium", "Aggregatibacter segnis", "Prevotella sp. CAG:873", "ragweed",
  "Arthroderma benhamiae", "Oreochromis niloticus", "Bacteroides acidifaciens",
  "Rangifer tarandus", "Cervidae", "Azospirillum sp. 51_20"
)

QUAD_COLORS <- c(
  "++ (concordant high)" = "#B2182B",
  "-- (concordant low)"  = "#1F78B4",
  "+- (discordant)"      = "#6A3D9A",
  "-+ (discordant)"      = "#E6AB02"
)

## R/24-sankey-fig2.R:296-316 and :396-490
build_panel_g <- function(x_tbl, y_tbl, label_thr = 1.0) {
  all_features <- sort(unique(c(x_tbl$feature, y_tbl$feature)))

  df <- tibble::tibble(feature = all_features) %>%
    dplyr::left_join(dplyr::rename(x_tbl, p_cmp1 = p_perm, z_kid = T_obs_stand),
                     by = "feature") %>%
    dplyr::left_join(dplyr::rename(y_tbl, p_cmp2 = p_perm, z_milk_rev = T_obs_stand),
                     by = "feature") %>%
    dplyr::mutate(z_milk_rev = -z_milk_rev) %>%
    dplyr::filter((!is.na(p_cmp1) & p_cmp1 < SIG_CUTOFF) |
                  (!is.na(p_cmp2) & p_cmp2 < SIG_CUTOFF)) %>%
    dplyr::mutate(
      diff = z_kid - z_milk_rev,
      quadrant = dplyr::case_when(
        z_kid >= 0 & z_milk_rev >= 0 ~ "++ (concordant high)",
        z_kid <  0 & z_milk_rev <  0 ~ "-- (concordant low)",
        z_kid >= 0 & z_milk_rev <  0 ~ "+- (discordant)",
        z_kid <  0 & z_milk_rev >= 0 ~ "-+ (discordant)",
        TRUE ~ NA_character_
      )
    )

  p <- ggplot(df, aes(x = z_kid, y = z_milk_rev)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "black") +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "black") +
    geom_point(data = dplyr::filter(df, quadrant == "++ (concordant high)"),
               aes(colour = quadrant), size = 0.5, alpha = 0.65) +
    geom_point(data = dplyr::filter(df, quadrant == "-- (concordant low)"),
               aes(colour = quadrant), size = 0.5, alpha = 0.65) +
    geom_point(data = dplyr::filter(df, grepl("discordant", quadrant)),
               aes(colour = quadrant), size = 0.8, alpha = 0.90) +
    ggrepel::geom_text_repel(
      data = dplyr::filter(df, feature %in% G_LABELS),
      aes(label = feature, colour = quadrant),
      size = 1.9, max.overlaps = Inf, segment.size = 0.15,
      show.legend = FALSE, family = FONT
    ) +
    scale_colour_manual(values = QUAD_COLORS, name = NULL, drop = FALSE) +
    theme_panel(base_size = 8) +
    theme(legend.position = "top", legend.direction = "horizontal",
          axis.line = element_line(colour = "black", linewidth = 0.3),
          legend.key.size = grid::unit(0.3, "cm"),
          plot.title = element_text(size = 10, face = "bold"),
          plot.subtitle = element_text(size = 7, colour = "grey30"))

  list(plot = p, data = df)
}

save_panel <- function(p, stem, width, height) {
  ggsave(file.path(OUT_DIR, paste0(stem, ".svg")), p,
         width = width, height = height, units = "cm", dpi = 300, bg = "white")
  ggsave(file.path(OUT_DIR, paste0(stem, ".png")), p,
         width = width, height = height, units = "cm", dpi = 300, bg = "white")
}

################################################################################
## 5. driver
################################################################################

verify_recoding()

if (!SKIP_COMPUTE) {
  peplib <- load_peplib()

  Sys.setenv(OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
  options(future.globals.maxSize = MAX_GB * 1024^3, future.scheduling = 1)
  original_plan <- future::plan()
  if (.Platform$OS.type == "windows") {
    future::plan(future::multisession, workers = N_CORES)
  } else if (N_CORES > 1L) {
    future::plan(future::multicore, workers = N_CORES)
  } else {
    future::plan(future::sequential)
  }
  on.exit(future::plan(original_plan), add = TRUE)

  message("B_permutations: ", B_PERM, " | workers: ", N_CORES)

  runs <- lapply(COMPARISONS, run_comparison, peplib = peplib)
  rm(peplib); gc()
}

## rebuilt from the per-comparison files so an array run and a single-process
## run leave the same aggregate on disk
if (FULL_SCOPE) {
  excl_paths <- file.path(OUT_DIR, vapply(COMPARISONS_ALL, `[[`, character(1), "id"),
                          "excluded_samples.csv")
  if (all(file.exists(excl_paths))) {
    ## panel is read as character explicitly: readr parses a column whose only
    ## value is "f" as logical FALSE, which then refuses to bind against the
    ## "d" and "e" files.
    readr::write_csv(
      dplyr::bind_rows(lapply(
        excl_paths, readr::read_csv, show_col_types = FALSE,
        col_types = readr::cols(panel = readr::col_character(),
                                .default = readr::col_guess())
      )),
      file.path(OUT_DIR, "excluded_samples.csv")
    )
  }
}

## ---- sample sizes, rebuilt from disk so SKIP_COMPUTE still produces them -----
sizes <- dplyr::bind_rows(lapply(COMPARISONS, function(spec) {
  prep <- prepare_data(spec)
  prep$before %>%
    dplyr::group_by(group_char) %>%
    dplyr::summarise(
      n_before = dplyr::n(),
      n_after = sum(sample_id %in% prep$kept_samples),
      n_pooled_present = sum(pooled),
      .groups = "drop"
    ) %>%
    dplyr::mutate(panel = spec$panel, comparison = spec$id,
                  group_label = unname(GROUP_LBL[group_char]), .before = 1)
}))
if (FULL_SCOPE) readr::write_csv(sizes, file.path(OUT_DIR, "sample_sizes.csv"))
print(as.data.frame(sizes))

if (COMPUTE_ONLY) {
  message("\ncompute-only: DELTA and POP tables written to ", OUT_DIR,
          "\nrun with BMP_SKIP_COMPUTE=TRUE for the panels and the concordance tables.")
  quit(save = "no")
}

################################################################################
## 6. panels + concordance
################################################################################

if (!requireNamespace("ggrepel", quietly = TRUE)) {
  stop("ggrepel is needed to label panel 3g. Install it, or run the compute ",
       "stage with BMP_COMPUTE_ONLY=TRUE and build the panels elsewhere.",
       call. = FALSE)
}

peplib_plain <- readRDS(PEPLIB)
hl_map <- highlight_peptides(peplib_plain, LEGEND_SPECIES)
rm(peplib_plain); gc()

fdr_path <- function(root, id) file.path(root, id, "DELTA_framework", "delta_table_fdr.csv")
pop_path <- function(root, id) file.path(root, id, "POP_framework", "single_peptide.csv")

panel_counts <- list()
feature_rows <- list()

for (spec in COMPARISONS) {
  n_after <- sizes %>% dplyr::filter(comparison == spec$id)
  n_x <- n_after$n_after[n_after$group_char == spec$x_group]
  n_y <- n_after$n_after[n_after$group_char == spec$y_group]
  b_x <- n_after$n_before[n_after$group_char == spec$x_group]
  b_y <- n_after$n_before[n_after$group_char == spec$y_group]

  subtitle <- paste0(GROUP_LBL[spec$x_group], " vs. ", GROUP_LBL[spec$y_group])

  new_fdr  <- readr::read_csv(fdr_path(OUT_DIR, spec$id), show_col_types = FALSE)
  base_fdr <- readr::read_csv(fdr_path(BASE_DIR, spec$id), show_col_types = FALSE)
  new_pop  <- readr::read_csv(pop_path(OUT_DIR, spec$id), show_col_types = FALSE)
  base_pop <- readr::read_csv(pop_path(BASE_DIR, spec$id), show_col_types = FALSE,
                              name_repair = "unique_quiet")

  save_panel(build_panel_def(spec, new_pop, new_fdr, n_x, n_y, hl_map,
                             paste0(subtitle, ", W2/M2 excluded")),
             paste0("fig3", spec$panel, "_no_pooling"), 19, 20)
  save_panel(build_panel_def(spec, base_pop, base_fdr, b_x, b_y, hl_map,
                             paste0(subtitle, ", published sample set")),
             paste0("fig3", spec$panel, "_baseline"), 19, 20)

  cn <- inset_counts(new_fdr)
  cb <- inset_counts(base_fdr)
  panel_counts[[spec$panel]] <- tibble::tibble(
    panel = spec$panel, comparison = spec$id,
    published_n = spec$published$n, published_tests = spec$published$tests,
    n_before = b_x, n_after = n_x,
    tests_before = cb$n_tests, tests_after = cn$n_tests,
    group1 = cb$g1, group2 = cb$g2,
    raw_sig_g1_before = cb$raw_g1, raw_sig_g1_after = cn$raw_g1,
    raw_sig_g2_before = cb$raw_g2, raw_sig_g2_after = cn$raw_g2,
    bh_sig_g1_before  = cb$bh_g1,  bh_sig_g1_after  = cn$bh_g1,
    bh_sig_g2_before  = cb$bh_g2,  bh_sig_g2_after  = cn$bh_g2
  )

  ## ---- feature-level join ---------------------------------------------------
  ## keyed on (rank, feature), not on test_id: the peptide-set hash depends on
  ## the detected universe, which the exclusion itself changes, so it cannot
  ## carry an identity across the two runs. (rank, feature) is the annotation.
  slim <- function(d) {
    d %>%
      dplyr::distinct(rank, feature, .keep_all = TRUE) %>%
      dplyr::select(rank, feature, n_peptides_used, T_obs_stand, p_perm,
                    p_adj_bh, fdr_emp_null)
  }
  feature_rows[[spec$panel]] <- dplyr::full_join(
    slim(base_fdr) %>% dplyr::rename_with(~ paste0(.x, "_before"),
                                          -c(rank, feature)),
    slim(new_fdr) %>% dplyr::rename_with(~ paste0(.x, "_after"),
                                         -c(rank, feature)),
    by = c("rank", "feature")
  ) %>%
    dplyr::mutate(
      panel = spec$panel, comparison = spec$id, .before = 1,
      raw_before = !is.na(p_perm_before) & p_perm_before < SIG_CUTOFF,
      raw_after  = !is.na(p_perm_after)  & p_perm_after  < SIG_CUTOFF,
      bh_before  = !is.na(p_adj_bh_before) & p_adj_bh_before < BH_CUTOFF,
      bh_after   = !is.na(p_adj_bh_after)  & p_adj_bh_after  < BH_CUTOFF,
      raw_change = dplyr::case_when(
        is.na(p_perm_before) ~ "absent before",
        is.na(p_perm_after)  ~ "dropped from universe",
        raw_before & raw_after   ~ "retained",
        !raw_before & !raw_after ~ "not significant in either",
        raw_before & !raw_after  ~ "lost",
        TRUE                     ~ "gained"
      ),
      bh_change = dplyr::case_when(
        is.na(p_adj_bh_before) ~ "absent before",
        is.na(p_adj_bh_after)  ~ "dropped from universe",
        bh_before & bh_after   ~ "retained",
        !bh_before & !bh_after ~ "not significant in either",
        bh_before & !bh_after  ~ "lost",
        TRUE                   ~ "gained"
      ),
      sign_agrees = sign(T_obs_stand_before) == sign(T_obs_stand_after),
      delta_T = T_obs_stand_after - T_obs_stand_before,
      ## a flip is inside Monte-Carlo reach when either p sits within 3 SE of
      ## the threshold; SE = sqrt(p(1-p)/B) at p = 0.05
      mc_borderline =
        abs(p_perm_before - SIG_CUTOFF) < 3 * sqrt(SIG_CUTOFF * (1 - SIG_CUTOFF) / B_PERM) |
        abs(p_perm_after  - SIG_CUTOFF) < 3 * sqrt(SIG_CUTOFF * (1 - SIG_CUTOFF) / B_PERM)
    )
}

panel_counts <- dplyr::bind_rows(panel_counts)
features <- dplyr::bind_rows(feature_rows)

readr::write_csv(panel_counts, file.path(OUT_DIR, "concordance_panel_counts.csv"))
readr::write_csv(features, file.path(OUT_DIR, "concordance_features.csv"))

changed <- features %>%
  dplyr::filter(raw_change %in% c("gained", "lost") |
                bh_change %in% c("gained", "lost") |
                raw_change == "dropped from universe" |
                raw_change == "absent before") %>%
  dplyr::arrange(panel, raw_change, dplyr::desc(abs(delta_T)))
readr::write_csv(changed, file.path(OUT_DIR, "changed_significance.csv"))

concordance_summary <- features %>%
  dplyr::group_by(panel, comparison) %>%
  dplyr::summarise(
    n_annotations_before = sum(!is.na(p_perm_before)),
    n_annotations_after  = sum(!is.na(p_perm_after)),
    n_common             = sum(!is.na(p_perm_before) & !is.na(p_perm_after)),
    pearson_T  = cor(T_obs_stand_before, T_obs_stand_after,
                     use = "complete.obs", method = "pearson"),
    spearman_T = cor(T_obs_stand_before, T_obs_stand_after,
                     use = "complete.obs", method = "spearman"),
    sign_agreement_pct = 100 * mean(sign_agrees, na.rm = TRUE),
    raw_retained = sum(raw_change == "retained"),
    raw_lost     = sum(raw_change == "lost"),
    raw_gained   = sum(raw_change == "gained"),
    raw_flips_mc_borderline = sum(raw_change %in% c("lost", "gained") &
                                    mc_borderline, na.rm = TRUE),
    bh_retained  = sum(bh_change == "retained"),
    bh_lost      = sum(bh_change == "lost"),
    bh_gained    = sum(bh_change == "gained"),
    dropped_from_universe = sum(raw_change == "dropped from universe"),
    new_in_universe       = sum(raw_change == "absent before"),
    .groups = "drop"
  )
readr::write_csv(concordance_summary, file.path(OUT_DIR, "concordance_summary.csv"))

## ---- the features the figure actually names ---------------------------------
highlighted <- features %>%
  dplyr::filter(feature %in% c(LEGEND_SPECIES, G_LABELS)) %>%
  dplyr::mutate(named_in = dplyr::if_else(feature %in% LEGEND_SPECIES,
                                          "3d-f legend", "3g label")) %>%
  dplyr::select(named_in, panel, comparison, rank, feature,
                T_obs_stand_before, T_obs_stand_after, delta_T,
                p_perm_before, p_perm_after, p_adj_bh_before, p_adj_bh_after,
                raw_change, bh_change, sign_agrees) %>%
  dplyr::arrange(named_in, panel, feature)
readr::write_csv(highlighted, file.path(OUT_DIR, "highlighted_features_check.csv"))

## ---- panel g -----------------------------------------------------------------
g_x <- load_fdr_by_feature(fdr_path(BASE_DIR, G_X_COMPARISON))   # unaffected
g_y_base <- load_fdr_by_feature(fdr_path(BASE_DIR, G_Y_COMPARISON))
g_y_new  <- load_fdr_by_feature(fdr_path(OUT_DIR,  G_Y_COMPARISON))

g_base <- build_panel_g(g_x, g_y_base)
g_new  <- build_panel_g(g_x, g_y_new)

g_lab_x <- "NES for infant at birth (I_B) vs. infant at month 3 (I_M3)"
g_lab_y <- "NES for mother milk at month 3 (BM_M3)\nvs. infant at month 3 (I_M3)"

save_panel(
  g_new$plot + labs(
    title = "Figure 3g - NES concordance, W2/M2 excluded",
    subtitle = paste0("y axis re-run without the pooled milk samples.\nx axis (",
                      G_X_COMPARISON, ") contains no milk sample and is unchanged.\n",
                      nrow(g_new$data), " union-significant features"),
    x = g_lab_x, y = g_lab_y),
  "fig3g_no_pooling", 16, 13
)
save_panel(
  g_base$plot + labs(
    title = "Figure 3g - NES concordance, published sample set",
    subtitle = paste0(nrow(g_base$data), " union-significant features"),
    x = g_lab_x, y = g_lab_y),
  "fig3g_baseline", 16, 13
)

quad_shift <- dplyr::full_join(
  g_base$data %>% dplyr::select(feature, quadrant_before = quadrant,
                                z_kid, z_milk_rev_before = z_milk_rev),
  g_new$data %>% dplyr::select(feature, quadrant_after = quadrant,
                               z_milk_rev_after = z_milk_rev),
  by = "feature"
) %>%
  dplyr::mutate(
    quadrant_before = tidyr::replace_na(quadrant_before, "not union-significant"),
    quadrant_after  = tidyr::replace_na(quadrant_after,  "not union-significant"),
    moved = quadrant_before != quadrant_after
  ) %>%
  dplyr::arrange(dplyr::desc(moved), quadrant_before, feature)
readr::write_csv(quad_shift, file.path(OUT_DIR, "fig3g_quadrant_shift.csv"))

quad_tab <- quad_shift %>%
  dplyr::count(quadrant_before, quadrant_after, name = "n_features")
readr::write_csv(quad_tab, file.path(OUT_DIR, "fig3g_quadrant_crosstab.csv"))

################################################################################
## 7. console report
################################################################################

cat("\n", strrep("=", 78), "\n", sep = "")
cat("PANEL COUNTS: published sample set -> W2/M2 excluded\n")
cat(strrep("=", 78), "\n", sep = "")
print(as.data.frame(panel_counts))

cat("\n", strrep("=", 78), "\n", sep = "")
cat("ANNOTATION-LEVEL CONCORDANCE\n")
cat(strrep("=", 78), "\n", sep = "")
print(as.data.frame(concordance_summary))

cat("\n", strrep("=", 78), "\n", sep = "")
cat("FIGURE 3g QUADRANT MIGRATION\n")
cat(strrep("=", 78), "\n", sep = "")
print(as.data.frame(quad_tab))

cat("\n", strrep("=", 78), "\n", sep = "")
cat("FEATURES NAMED ON THE FIGURE THAT CHANGED SIGNIFICANCE\n")
cat(strrep("=", 78), "\n", sep = "")
hl_changed <- highlighted %>%
  dplyr::filter(raw_change %in% c("gained", "lost") |
                bh_change %in% c("gained", "lost"))
if (nrow(hl_changed) == 0) {
  cat("None. Every legend species and every labelled 3g feature keeps its status.\n")
} else {
  print(as.data.frame(hl_changed))
}

message("\nwrote to ", OUT_DIR)
