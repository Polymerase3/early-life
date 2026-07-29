#!/usr/bin/env Rscript

# FDR computation across all comparisons under a results root:
# - Discover comparison IDs in results/results (or CLI arg)
# - Load DELTA_framework/delta_table.csv for each comparison
# - Compute BH q-values (p_perm) and empirical-null FDR (locfdr on T_obs_stand)
# - Save per-comparison table as DELTA_framework/delta_table_fdr.csv
#
# Multiplicity is controlled per comparison (each comparison is one family).
#
# Redundant hypotheses are collapsed before adjustment, because the annotation
# hierarchy tests the same peptide set more than once (anno_animals/mouse,
# genus/Mus and species/Mus musculus are one hypothesis, not three). The stratum
# is identified by a hash of its peptide set -- see delta_stratum_keys() in
# R/25-utils.R. Earlier versions keyed this on (T_obs, m_eff); that is not an
# identifier, because T_obs depends only on the multiset of per-peptide presence
# patterns and so collides across unrelated annotations. Both arms are reported:
# the peptide-set-deduplicated primary analysis and a no-deduplication
# sensitivity analysis over every (rank, feature, group1, group2) stratum.

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(locfdr)
  library(arrow)
  library(digest)
  library(tibble)
  library(rlang)
})

source("R/25-utils.R")

bh_cutoff <- 0.1
emp_fdr_cutoff <- 0.2

args <- commandArgs(trailingOnly = TRUE)
base_dir_default <- file.path("results", "results")
base_dir <- if (length(args) >= 1 && nzchar(args[[1]])) args[[1]] else base_dir_default

if (!dir.exists(base_dir)) {
  stop("Missing results directory: ", base_dir)
}

all_comparison_ids <- list.dirs(base_dir, recursive = FALSE, full.names = FALSE)
has_delta_table <- file.exists(file.path(base_dir, all_comparison_ids, "DELTA_framework", "delta_table.csv"))
comparison_ids <- sort(all_comparison_ids[has_delta_table])

if (length(comparison_ids) == 0) {
  stop("No DELTA tables found under: ", base_dir)
}

missing_delta <- sort(all_comparison_ids[!has_delta_table])
if (length(missing_delta) > 0) {
  warning(
    "Skipping ", length(missing_delta),
    " comparison directories without DELTA_framework/delta_table.csv"
  )
}

cat("Results directory:", base_dir, "\n")
cat("Comparisons to process:", length(comparison_ids), "\n")

run_one <- function(comparison) {
  delta_dir  <- file.path(base_dir, comparison, "DELTA_framework")
  delta_path <- file.path(delta_dir, "delta_table.csv")
  out_path   <- file.path(delta_dir, "delta_table_fdr.csv")

  if (!file.exists(delta_path)) {
    warning("Missing DELTA table for ", comparison, ": ", delta_path)
    return(NULL)
  }

  delta_df <- readr::read_csv(delta_path, show_col_types = FALSE)
  required_cols <- c(
    "T_obs", "m_eff", "p_perm", "T_obs_stand",
    "rank", "feature", "group1", "group2", "n_peptides_used"
  )
  missing_cols <- setdiff(required_cols, names(delta_df))
  if (length(missing_cols) > 0) {
    warning(
      "Skipping ", comparison, "; missing required columns: ",
      paste(missing_cols, collapse = ", ")
    )
    return(NULL)
  }

  # Identify each stratum by the peptide set it aggregates over. Group columns
  # and the paired/unpaired design are taken from the table itself rather than
  # parsed out of the directory name.
  keys <- tryCatch(
    delta_stratum_keys(
      delta_df,
      cache_path = file.path(delta_dir, "stratum_keys.csv")
    ),
    error = function(e) {
      warning("Could not rebuild peptide-set keys for ", comparison, ": ",
              conditionMessage(e))
      NULL
    }
  )
  if (is.null(keys)) {
    return(NULL)
  }

  delta_df <- delta_attach_keys(delta_df, keys)

  n_unverified <- sum(!delta_df$key_verified)
  if (n_unverified > 0) {
    warning(
      comparison, ": ", n_unverified,
      " strata could not be verified against n_peptides_used; ",
      "these are left un-collapsed."
    )
  }

  # Adjust the empirical null on a set of z-values, returning per-row fdr.
  emp_null_fdr <- function(z_vals, label) {
    out <- rep(NA_real_, length(z_vals))
    keep <- is.finite(z_vals)
    if (sum(keep) == 0) {
      warning("No finite T_obs_stand values for ", comparison, " (", label, ")")
      return(out)
    }
    ef <- tryCatch(
      locfdr::locfdr(z_vals[keep], plot = 0, df = 7, nulltype = 1),
      error = function(e) {
        warning("locfdr failed for ", comparison, " (", label, "): ",
                conditionMessage(e))
        NULL
      }
    )
    if (!is.null(ef) && !is.null(ef$fdr) && length(ef$fdr) == sum(keep)) {
      out[keep] <- ef$fdr
    } else if (!is.null(ef)) {
      warning("locfdr did not return per-observation fdr for ", comparison,
              " (", label, ")")
    }
    out
  }

  # --- primary arm: one test per distinct peptide set ------------------------
  cmp_df_uniq <- delta_df %>%
    dplyr::distinct(test_id, .keep_all = TRUE) %>%
    dplyr::mutate(p_adj_bh = p.adjust(p_perm, method = "BH"))
  cmp_df_uniq$fdr_emp_null <- emp_null_fdr(cmp_df_uniq$T_obs_stand, "primary")

  cmp_df_out <- delta_df %>%
    dplyr::select(-dplyr::any_of(c("p_adj_bh", "fdr_emp_null"))) %>%
    dplyr::left_join(
      dplyr::select(cmp_df_uniq, test_id, p_adj_bh, fdr_emp_null),
      by = "test_id"
    )

  # --- sensitivity arm: every (rank, feature, group1, group2) stratum --------
  cmp_df_out <- cmp_df_out %>%
    dplyr::mutate(
      p_adj_bh_nodedup = p.adjust(p_perm, method = "BH"),
      fdr_emp_null_nodedup = emp_null_fdr(T_obs_stand, "sensitivity")
    )

  readr::write_csv(cmp_df_out, out_path)

  bh_hits <- sum(cmp_df_uniq$p_adj_bh < bh_cutoff, na.rm = TRUE)
  emp_hits <- sum(cmp_df_uniq$fdr_emp_null < emp_fdr_cutoff, na.rm = TRUE)
  sens_hits <- sum(cmp_df_out$p_adj_bh_nodedup < bh_cutoff, na.rm = TRUE)
  cat(
    sprintf(
      paste0("Saved: %s | rows: %d | tests: %d | unverified: %d | ",
             "BH q<%.2f: %d | locfdr<%.2f: %d | BH no-dedup: %d\n"),
      out_path, nrow(cmp_df_out), nrow(cmp_df_uniq), n_unverified,
      bh_cutoff, bh_hits, emp_fdr_cutoff, emp_hits, sens_hits
    )
  )

  invisible(cmp_df_out)
}

results <- lapply(comparison_ids, run_one)
names(results) <- comparison_ids

n_ok <- sum(!vapply(results, is.null, logical(1)))
n_fail <- length(results) - n_ok
cat("\nDone. Processed:", n_ok, " | Failed:", n_fail, "\n")

# Build a joined BH-selection table for metadata comparisons requested by the report workflow.
metadata_pairs <- list(
  c("kid_serum_T2_siblings", "kid_serum_T2_no_siblings"),
  c("kid_serum_T6_siblings", "kid_serum_T6_no_siblings"),
  c("kid_serum_T8_siblings", "kid_serum_T8_no_siblings"),
  c("kid_serum_T2_delmode_VG", "kid_serum_T2_delmode_CS"),
  c("kid_serum_T6_delmode_VG", "kid_serum_T6_delmode_CS"),
  c("kid_serum_T8_delmode_VG", "kid_serum_T8_delmode_CS"),
  c("kid_serum_T2_delplace_home", "kid_serum_T2_delplace_hospital"),
  c("kid_serum_T6_delplace_home", "kid_serum_T6_delplace_hospital"),
  c("kid_serum_T8_delplace_home", "kid_serum_T8_delplace_hospital"),
  c("kid_serum_T2_feeding_BF", "kid_serum_T2_feeding_MF"),
  c("kid_serum_T6_feeding_BF", "kid_serum_T6_feeding_MF"),
  c("kid_serum_T8_feeding_BF", "kid_serum_T8_feeding_MF"),
  c("kid_serum_T2_preterm_yes", "kid_serum_T2_preterm_no"),
  c("kid_serum_T6_preterm_yes", "kid_serum_T6_preterm_no"),
  c("kid_serum_T8_preterm_yes", "kid_serum_T8_preterm_no"),
  c("kid_serum_T2_CDrisk_yes", "kid_serum_T2_CDrisk_no"),
  c("kid_serum_T6_CDrisk_yes", "kid_serum_T6_CDrisk_no"),
  c("kid_serum_T8_CDrisk_yes", "kid_serum_T8_CDrisk_no"),
  c("kid_serum_T2_lockdown_before", "kid_serum_T2_lockdown_after"),
  c("kid_serum_T6_lockdown_before", "kid_serum_T6_lockdown_after"),
  c("kid_serum_T8_lockdown_before", "kid_serum_T8_lockdown_after"),
  c("kid_serum_T2_smoking_yes", "kid_serum_T2_smoking_no"),
  c("kid_serum_T6_smoking_yes", "kid_serum_T6_smoking_no"),
  c("kid_serum_T8_smoking_yes", "kid_serum_T8_smoking_no"),
  c("kid_serum_T2_sex_male", "kid_serum_T2_sex_female"),
  c("kid_serum_T6_sex_male", "kid_serum_T6_sex_female"),
  c("kid_serum_T8_sex_male", "kid_serum_T8_sex_female")
)

build_comparison_id <- function(pair) {
  paste0(pair[[1]], "_vs_", pair[[2]])
}

load_selected_fdr <- function(pair) {
  lhs <- pair[[1]]
  rhs <- pair[[2]]
  cmp_id <- build_comparison_id(pair)
  fdr_path <- file.path(base_dir, cmp_id, "DELTA_framework", "delta_table_fdr.csv")

  if (!file.exists(fdr_path)) {
    warning("Missing delta_table_fdr.csv for selected comparison: ", cmp_id)
    return(NULL)
  }

  cmp_df <- readr::read_csv(fdr_path, show_col_types = FALSE, name_repair = "unique_quiet")
  if (!("p_adj_bh" %in% names(cmp_df))) {
    warning("Missing p_adj_bh in selected comparison: ", cmp_id)
    return(NULL)
  }
  if (!("fdr_emp_null" %in% names(cmp_df))) {
    warning("Missing fdr_emp_null in selected comparison: ", cmp_id)
    return(NULL)
  }
  if (!("p_perm" %in% names(cmp_df))) {
    warning("Missing p_perm in selected comparison: ", cmp_id)
    return(NULL)
  }

  if (!("test_id" %in% names(cmp_df))) {
    warning("Missing test_id in selected comparison: ", cmp_id)
    return(NULL)
  }

  cmp_df %>%
    dplyr::distinct(test_id, .keep_all = TRUE) %>%
    dplyr::mutate(
      comparison_id = cmp_id,
      group_left = lhs,
      group_right = rhs
    )
}

selected_joined <- dplyr::bind_rows(lapply(metadata_pairs, load_selected_fdr))

# metadata_pairs names kid_serum contrasts, so this selection is empty whenever
# base_dir points elsewhere (e.g. results/results_milk). bind_rows() then yields
# a zero-column tibble and the .data$ filters below would abort the script.
if (nrow(selected_joined) == 0) {
  message("No requested metadata comparisons found under ", base_dir,
          "; skipping the metadata selection tables.")
  empty_cols <- c("comparison_id", "group_left", "group_right", "rank",
                  "feature", "p_perm", "p_adj_bh", "fdr_emp_null")
  selected_joined <- tibble::as_tibble(
    stats::setNames(rep(list(logical(0)), length(empty_cols)), empty_cols)
  )
}

selected_bh <- selected_joined %>%
  dplyr::filter(!is.na(.data$p_perm), .data$p_perm < 0.05, !is.na(.data$p_adj_bh), .data$p_adj_bh < bh_cutoff)
selected_fdr20 <- selected_joined %>%
  dplyr::filter(!is.na(.data$p_perm), .data$p_perm < 0.05, !is.na(.data$fdr_emp_null), .data$fdr_emp_null < emp_fdr_cutoff)

# Keep the canonical path for the default results root (R/19-preterm-t2-bh-summary.R
# reads it), but give any other root its own directory so a run over, say,
# results/results_milk cannot overwrite the main selection tables.
bh_out_dir <- if (identical(normalizePath(base_dir, mustWork = FALSE),
                            normalizePath(base_dir_default, mustWork = FALSE))) {
  file.path("results", "BH_selection_metadata")
} else {
  file.path("results", paste0("BH_selection_metadata_", basename(base_dir)))
}
dir.create(bh_out_dir, recursive = TRUE, showWarnings = FALSE)
bh_out_path <- file.path(bh_out_dir, "BH_selection_metadata.csv")
readr::write_csv(selected_bh, bh_out_path)
fdr20_out_path <- file.path(bh_out_dir, "FDR_selection_metadata_fdr_lt_0.2.csv")
readr::write_csv(selected_fdr20, fdr20_out_path)

cat(
  "Saved BH-selected metadata table:", bh_out_path,
  " | rows:", nrow(selected_bh),
  " | comparisons_requested:", length(metadata_pairs),
  " | filter: p_perm<0.05 & p_adj_bh<", bh_cutoff,
  "\n"
)
cat(
  "Saved empirical-FDR-selected metadata table:", fdr20_out_path,
  " | rows:", nrow(selected_fdr20),
  " | filter: p_perm<0.05 & fdr_emp_null<", emp_fdr_cutoff,
  "\n"
)

# Build one global DELTA table by stacking all per-comparison delta_table_fdr.csv files.
fdr_paths <- file.path(base_dir, comparison_ids, "DELTA_framework", "delta_table_fdr.csv")
has_fdr <- file.exists(fdr_paths)

if (any(!has_fdr)) {
  warning(
    "Skipping ", sum(!has_fdr),
    " comparison directories without DELTA_framework/delta_table_fdr.csv"
  )
}

global_fdr_list <- lapply(which(has_fdr), function(i) {
  cmp_id <- comparison_ids[[i]]
  fdr_path <- fdr_paths[[i]]

  cmp_df <- readr::read_csv(fdr_path, show_col_types = FALSE, name_repair = "unique_quiet")
  cmp_df %>%
    dplyr::mutate(source_folder = file.path(base_dir, cmp_id), .before = 1)
})

global_fdr <- dplyr::bind_rows(global_fdr_list)
global_out_path <- file.path(base_dir, "delta_table.csv")
readr::write_csv(global_fdr, global_out_path)

cat(
  "Saved global stacked DELTA table:", global_out_path,
  " | rows:", nrow(global_fdr),
  " | source_folders:", sum(has_fdr),
  "\n"
)


# ------------------------------------------------------------------------------
# Reviewer-facing report: what changed when the deduplication key was corrected
# from (T_obs, m_eff) to the peptide-set identity of each stratum.
# ------------------------------------------------------------------------------

key_change_rows <- lapply(which(has_fdr), function(i) {
  cmp_id <- comparison_ids[[i]]
  fdr_path <- fdr_paths[[i]]

  cmp_df <- readr::read_csv(fdr_path, show_col_types = FALSE,
                            name_repair = "unique_quiet")
  needed <- c("T_obs", "m_eff", "p_perm", "p_adj_bh", "rank", "feature",
              "group1", "group2")
  if (!all(needed %in% names(cmp_df))) {
    return(NULL)
  }

  # LEGACY-KEY-BEGIN
  # Reproduce the superseded behaviour: BH over distinct(T_obs, m_eff), keeping
  # the first row of each group, then propagated back by that same key. This is
  # the only place the old key may appear; tools/check_scripts.R enforces that.
  old_reps <- cmp_df %>%
    dplyr::distinct(T_obs, m_eff, .keep_all = TRUE) %>%
    dplyr::mutate(p_adj_bh_old = p.adjust(p_perm, method = "BH")) %>%
    dplyr::select(T_obs, m_eff, p_adj_bh_old,
                  rep_rank = rank, rep_feature = feature,
                  rep_p_perm = p_perm)

  cmp_df %>%
    dplyr::left_join(old_reps, by = c("T_obs", "m_eff")) %>%
    # LEGACY-KEY-END
    dplyr::transmute(
      comparison_id = cmp_id,
      rank, feature, group1, group2,
      p_perm,
      p_adj_bh_old,
      p_adj_bh_new = p_adj_bh,
      p_adj_bh_nodedup,
      # the annotation whose p_perm the old key borrowed this q-value from
      borrowed_from_rank = rep_rank,
      borrowed_from_feature = rep_feature,
      borrowed_from_p_perm = rep_p_perm,
      # TRUE  -> the old key stamped this annotation with another annotation's
      #          q-value (the collision error itself)
      # FALSE -> same annotation, but the old key under-counted the tests
      #          entering BH, so the denominator was wrong
      borrowed_from_other = rank != rep_rank | feature != rep_feature,
      sig_old = !is.na(p_adj_bh_old) & p_adj_bh_old < bh_cutoff,
      sig_new = !is.na(p_adj_bh) & p_adj_bh < bh_cutoff
    ) %>%
    dplyr::filter(sig_old != sig_new)
})

key_change_report <- dplyr::bind_rows(key_change_rows)
change_out_path <- file.path(bh_out_dir, "fdr_key_change_report.csv")
readr::write_csv(key_change_report, change_out_path)

cat(
  "\nSaved dedup-key change report:", change_out_path,
  "\n  annotations whose q<", bh_cutoff, " call changes:", nrow(key_change_report),
  "\n    gained significance:", sum(key_change_report$sig_new, na.rm = TRUE),
  "| lost significance:", sum(key_change_report$sig_old, na.rm = TRUE),
  "\n    q had been borrowed from another annotation:",
  sum(key_change_report$borrowed_from_other, na.rm = TRUE),
  "\n    same annotation, corrected test count:",
  sum(!key_change_report$borrowed_from_other, na.rm = TRUE),
  "\n  comparisons affected:", dplyr::n_distinct(key_change_report$comparison_id),
  "\n"
)
