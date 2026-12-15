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
  library(writexl)
})

source("R/25-utils.R")

bh_cutoff <- 0.1
emp_fdr_cutoff <- 0.2

args <- commandArgs(trailingOnly = TRUE)

# ------------------------------------------------------------------------------
# Study-wide and hierarchical multiplicity (round-2 reviewer comment).
#
# Within-comparison BH above stays the primary analysis. This section adds the
# secondary corrections the reviewer asked for.
#
# Scope. The Methods declare 185 association tests: 93 predefined pairwise
# comparisons (21 longitudinal/paired, 72 cross-sectional) plus 92 anti-flagellin
# vs microbiome-carriage tests. Both halves are carried here. The pairwise half
# contributes ~1,500 annotation-level tests per comparison; the flagellin half
# contributes one test per species-timepoint, which is why the two cannot simply
# be multiplied by a common annotation count.
#
# Pooling the exposure tests together with the longitudinal ones is
# anti-conservative, not conservative: BH rejects at p <= R*q/m, and the ~6,900
# genuine longitudinal signals lift the global threshold to ~5e-3, far more
# permissive than any single exposure comparison earns on its own. That arm is
# still reported, labelled, so the effect is visible rather than hidden.
#
# Reached only via:  Rscript R/10-fdr.R --study-wide [root1 root2 ...]
# It reads the stacked <root>/delta_table.csv that the main path writes, so run
# the per-root passes first. No permutations are recomputed.
# ------------------------------------------------------------------------------
if (length(args) >= 1 && identical(args[[1]], "--study-wide")) {
  B_perm <- 150000
  study_q <- 0.10
  fam_q1 <- 0.10

  roots <- if (length(args) >= 2) args[-1] else
    c(file.path("results", "results"), file.path("results", "results_milk"))
  flagellin_path <- file.path("results", "alex_flags", "summary",
                              "delta_table_all_microbiome_recoded.csv")

  exposure_keys <- c("siblings", "delmode", "delplace", "feeding", "preterm",
                     "CDrisk", "lockdown", "smoking", "sex")
  key_pat <- paste0("^.*_(", paste(exposure_keys, collapse = "|"), ")_.*$")

  # Simes and Bonferroni family-level p-values. Simes is valid under positive
  # regression dependence, which is the regime here (nested annotations), but
  # not under arbitrary dependence -- hence both are reported.
  simes_p <- function(p) {
    p <- sort(p[is.finite(p)])
    if (length(p) == 0) return(NA_real_)
    min(length(p) * p / seq_along(p))
  }
  bonf_p <- function(p) {
    p <- p[is.finite(p)]
    if (length(p) == 0) return(NA_real_)
    min(1, min(p) * length(p))
  }
  bh_threshold <- function(p, q) {
    p <- sort(p[is.finite(p)])
    k <- which(p <= seq_along(p) * q / length(p))
    if (length(k) == 0) 0 else p[max(k)]
  }

  stacked <- dplyr::bind_rows(lapply(roots, function(r) {
    path <- file.path(r, "delta_table.csv")
    if (!file.exists(path)) {
      stop("Missing stacked DELTA table: ", path,
           " -- run R/10-fdr.R on that root first.")
    }
    readr::read_csv(path, show_col_types = FALSE,
                    name_repair = "unique_quiet") %>%
      dplyr::mutate(root = r)
  }))

  # Primary arm: one test per distinct peptide set within each comparison.
  tests <- stacked %>%
    dplyr::mutate(comparison_id = basename(.data$source_folder)) %>%
    dplyr::distinct(.data$root, .data$comparison_id, .data$test_id,
                    .keep_all = TRUE) %>%
    dplyr::mutate(
      exposure_var = ifelse(grepl(key_pat, .data$comparison_id),
                            sub(key_pat, "\\1", .data$comparison_id),
                            NA_character_),
      family_class = ifelse(is.na(.data$exposure_var),
                            "longitudinal", "exposure")
    )

  # All reported p-values are add-one permutation p-values at B = 150,000. The
  # FWER claim in the response letter depends on this, so it is checked here
  # rather than asserted in prose.
  stopifnot(all(abs(tests$p_perm - (1 + tests$b) / (B_perm + 1)) < 1e-9))
  p_floor <- 1 / (B_perm + 1)

  # Flagellin / microbiome-carriage screen: one test per species-timepoint. The
  # manuscript's BH for this screen was computed over every test run (101
  # species x 4 strata), not over the 92 involving the 26 flagellin-producing
  # species that Figure 5 reports, so p_adj_bh is read as stored.
  if (!file.exists(flagellin_path)) stop("Missing flagellin table: ", flagellin_path)
  flag <- readr::read_csv(flagellin_path, show_col_types = FALSE,
                          name_repair = "unique_quiet") %>%
    dplyr::transmute(
      comparison_id = paste0("flagellin_", .data$timepoint),
      family        = "flagellin_linkage",
      group1        = as.character(.data$group1),
      group2        = as.character(.data$group2),
      rank          = .data$rank,
      feature       = .data$microbiome_tested,
      n_peptides_used = .data$n_peptides_used,
      T_obs_stand   = .data$D_standardized,
      p_perm        = .data$p_perm,
      p_adj_bh      = .data$p_adj_bh
    )

  # ---- blocks and families -------------------------------------------------
  # Three blocks of the declared study, each with its own family structure:
  #
  #   exposure      9 families, one per exposure variable -- the scientific
  #                 question -- each spanning its 7-8 timepoint comparisons.
  #   flagellin     1 family, the carriage screen.
  #   longitudinal  6 families, one per compartment pair being compared.
  #
  # The longitudinal families are derived from the compartment pair rather than
  # read off the folder name. mom_kid_serum_T2 is not a compartment: it is a
  # dyad flag marking 66 kid_serum T2 plus 34 mom_serum T2 samples, maternal
  # serum standing in where infant serum was missing, so the two comparisons
  # that use it belong with maternal -> infant serum. That matches the
  # within-dyad label in R/35-anchor-technical-correction.R.
  long_family <- function(comparison_id) {
    vapply(strsplit(comparison_id, "_vs_", fixed = TRUE), function(p) {
      if (length(p) != 2) return(NA_character_)
      key <- paste(sort(sub("_T[0-9]+$", "", p)), collapse = "|")
      switch(key,
        "mom_serum|mom_serum"     = "maternal serum over time",
        "kid_serum|kid_serum"     = "infant serum over time",
        "mom_milk|mom_milk"       = "breast milk over lactation",
        "kid_serum|mom_serum"     = "maternal -> infant serum",
        "kid_serum|mom_kid_serum" = "maternal -> infant serum",
        "mom_milk|mom_serum"      = "maternal serum vs breast milk",
        "kid_serum|mom_milk"      = "breast milk vs infant serum",
        NA_character_)
    }, character(1))
  }

  block_cols <- function(d) {
    dplyr::transmute(
      d,
      block = .data$block, family = .data$family,
      comparison_id = .data$comparison_id,
      group1 = as.character(.data$group1), group2 = as.character(.data$group2),
      rank = .data$rank, feature = .data$feature,
      n_peptides_used = .data$n_peptides_used,
      T_obs_stand = .data$T_obs_stand, p_perm = .data$p_perm,
      p_adj_bh = .data$p_adj_bh
    )
  }

  alltests <- dplyr::bind_rows(
    tests %>%
      dplyr::filter(.data$family_class == "exposure") %>%
      dplyr::mutate(block = "exposure", family = .data$exposure_var) %>%
      block_cols(),
    flag %>%
      dplyr::mutate(block = "flagellin", family = "flagellin_linkage") %>%
      block_cols(),
    tests %>%
      dplyr::filter(.data$family_class == "longitudinal") %>%
      dplyr::mutate(block = "longitudinal",
                    family = long_family(.data$comparison_id)) %>%
      block_cols()
  ) %>%
    dplyr::mutate(uid = dplyr::row_number())

  # A renamed or added comparison folder has to fail here rather than land in
  # the wrong family or be dropped silently.
  stopifnot(!any(is.na(alltests$family)))
  long_check <- alltests %>%
    dplyr::filter(.data$block == "longitudinal") %>%
    dplyr::group_by(.data$family) %>%
    dplyr::summarise(n = dplyr::n_distinct(.data$comparison_id), .groups = "drop")
  stopifnot(nrow(long_check) == 6, sum(long_check$n) == 21,
            all(sort(long_check$n) == c(3, 3, 3, 3, 3, 6)))

  # The association screen of the earlier round -- the cross-sectional exposure
  # comparisons plus the flagellin linkage -- is no longer one of the blocks,
  # but it is kept as a view so its q-values stay on the per-test CSV.
  assoc <- dplyr::filter(alltests, .data$block %in% c("exposure", "flagellin"))

  cat("\n== study-wide multiplicity ==\n")
  cat("roots:", paste(roots, collapse = ", "), "\n")
  cat("pairwise comparisons:", dplyr::n_distinct(tests$comparison_id),
      "| annotation-level tests:", nrow(tests), "\n")
  cat("flagellin tests:", nrow(flag), "\n")
  cat("association screen:", nrow(assoc), "tests in",
      dplyr::n_distinct(assoc$family), "families\n")
  print(table(tests$design, tests$family_class))

  # ---- within-block corrections ---------------------------------------------
  # Every block is corrected in its own pot, with three corrections each:
  #
  #   BH  classic Benjamini-Hochberg over the block's tests.
  #   BB  two-stage Benjamini-Bogomolov. Stage 1 screens the block's families
  #       on their Simes p-value at q1; stage 2 runs BH inside each selected
  #       family at the selection-adjusted level q2 = q1 * |selected| / n_fam.
  #       With a single family -- the flagellin screen -- stage 1 is vacuous
  #       and BB reduces to BH, so that cell is not an independent result.
  #   BY  Benjamini-Yekutieli, valid under arbitrary dependence, which is where
  #       the harmonic factor sum(1/i) comes from.
  #
  # Pooling the exposure tests with the longitudinal ones is anti-conservative,
  # not conservative (see the header comment). The "everything" row is reported
  # anyway, labelled, so that effect is visible rather than hidden.
  by_threshold <- function(p, q) {
    p <- sort(p[is.finite(p)])
    m <- length(p)
    if (m == 0) return(0)
    k <- which(p <= seq_along(p) * q / (m * sum(1 / seq_len(m))))
    if (length(k) == 0) 0 else p[max(k)]
  }

  block_fit <- function(d, label) {
    fam_tab <- d %>%
      dplyr::group_by(.data$family) %>%
      dplyr::summarise(
        n_comparisons = dplyr::n_distinct(.data$comparison_id),
        n_tests       = dplyr::n(),
        p_simes       = simes_p(.data$p_perm),
        p_bonf_family = bonf_p(.data$p_perm),
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        q_family_simes = stats::p.adjust(.data$p_simes, method = "BH"),
        q_family_bonf  = stats::p.adjust(.data$p_bonf_family, method = "BH"),
        selected       = .data$q_family_simes < fam_q1
      ) %>%
      dplyr::arrange(.data$p_simes)

    n_fam <- nrow(fam_tab)
    sel   <- fam_tab$family[fam_tab$selected]
    q2    <- fam_q1 * length(sel) / n_fam
    fam_tab <- fam_tab %>%
      dplyr::mutate(block = label, q2_block = q2) %>%
      dplyr::select("block", dplyr::everything())

    d <- d %>%
      dplyr::mutate(
        q_bh = stats::p.adjust(.data$p_perm, method = "BH"),
        q_by = stats::p.adjust(.data$p_perm, method = "BY")
      ) %>%
      dplyr::group_by(.data$family) %>%
      dplyr::mutate(q_bb = stats::p.adjust(.data$p_perm, method = "BH")) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(
        q_bb   = ifelse(.data$family %in% sel, .data$q_bb, NA_real_),
        sig_bb = !is.na(.data$q_bb) & .data$q_bb < q2
      )

    list(
      label = label, tests = d, families = fam_tab,
      n_tests = nrow(d), n_families = n_fam, n_selected = length(sel), q2 = q2,
      n_bh = sum(d$q_bh < study_q), n_bb = sum(d$sig_bb),
      n_by = sum(d$q_by < study_q),
      thr_bh = bh_threshold(d$p_perm, study_q),
      thr_by = by_threshold(d$p_perm, study_q)
    )
  }

  ord <- c("exposure", "flagellin", "longitudinal", "everything")
  blocks <- list(
    exposure     = block_fit(dplyr::filter(alltests, .data$block == "exposure"),
                             "exposure"),
    flagellin    = block_fit(dplyr::filter(alltests, .data$block == "flagellin"),
                             "flagellin"),
    longitudinal = block_fit(dplyr::filter(alltests, .data$block == "longitudinal"),
                             "longitudinal"),
    everything   = block_fit(alltests, "everything")
  )
  pick <- function(f) {
    unname(vapply(ord, function(b) as.numeric(blocks[[b]][[f]]), numeric(1)))
  }
  fmt_each <- function(v) vapply(v, function(x) format(x, digits = 4), character(1))

  for (b in ord) {
    cat("\n", b, ": ", blocks[[b]]$n_tests, " tests | ",
        blocks[[b]]$n_selected, "/", blocks[[b]]$n_families,
        " families selected at q1=", fam_q1,
        " -> q2=", signif(blocks[[b]]$q2, 4),
        " | BH ", blocks[[b]]$n_bh,
        " BB ", blocks[[b]]$n_bb,
        " BY ", blocks[[b]]$n_by, "\n", sep = "")
    print(as.data.frame(blocks[[b]]$families))
  }

  # ---- pooled association-screen arm (kept on the per-test CSV only) --------
  assoc <- assoc %>%
    dplyr::mutate(
      q_assoc_wide = stats::p.adjust(.data$p_perm, method = "BH"),
      q_assoc_by   = stats::p.adjust(.data$p_perm, method = "BY")
    )
  expo_idx <- assoc$block == "exposure"
  assoc$q_exposure_wide <- NA_real_
  assoc$q_exposure_wide[expo_idx] <-
    stats::p.adjust(assoc$p_perm[expo_idx], method = "BH")

  # Attach each test's own-block and study-wide verdicts.
  own_block <- dplyr::bind_rows(blocks$exposure$tests, blocks$flagellin$tests) %>%
    dplyr::select(uid, q_block_bh = q_bh, q_block_bb = q_bb,
                  q_block_by = q_by, sig_block_bb = sig_bb)
  study_block <- blocks$everything$tests %>%
    dplyr::select(uid, q_study_bh = q_bh, q_study_bb = q_bb,
                  q_study_by = q_by, sig_study_bb = sig_bb)
  fam_simes <- dplyr::bind_rows(blocks$exposure$families,
                                blocks$flagellin$families) %>%
    dplyr::select(family, q_family_simes)
  assoc <- assoc %>%
    dplyr::left_join(own_block, by = "uid") %>%
    dplyr::left_join(study_block, by = "uid") %>%
    dplyr::left_join(fam_simes, by = "family")

  # ---- Sheet C: every association the manuscript reports as BH-significant --
  published <- assoc %>%
    dplyr::filter(.data$p_perm < 0.05, !is.na(.data$p_adj_bh),
                  .data$p_adj_bh < bh_cutoff) %>%
    dplyr::transmute(
      block              = .data$block,
      family             = .data$family,
      comparison         = .data$comparison_id,
      group_1            = .data$group1,
      group_2            = .data$group2,
      annotation_rank    = .data$rank,
      # Boolean annotation ranks carry feature == "TRUE"/"FALSE", which reads as
      # nothing on its own; name the rank instead.
      annotation         = ifelse(.data$feature %in% c("TRUE", "FALSE"),
                                  paste0(.data$rank, " = ", .data$feature),
                                  .data$feature),
      n_peptides         = .data$n_peptides_used,
      T_obs_standardised = .data$T_obs_stand,
      p_permutation      = .data$p_perm,
      q_as_reported      = .data$p_adj_bh,
      q_family_simes     = .data$q_family_simes,
      q_block_bh         = .data$q_block_bh,
      q_block_bb         = .data$q_block_bb,
      q_block_by         = .data$q_block_by,
      q_study_bh         = .data$q_study_bh,
      q_study_bb         = .data$q_study_bb,
      q_study_by         = .data$q_study_by,
      survives_block_bh  = .data$q_block_bh < study_q,
      survives_block_bb  = .data$sig_block_bb,
      survives_block_by  = .data$q_block_by < study_q,
      survives_study_bh  = .data$q_study_bh < study_q,
      survives_study_bb  = .data$sig_study_bb,
      survives_study_by  = .data$q_study_by < study_q
    ) %>%
    dplyr::arrange(.data$block, .data$family, .data$comparison,
                   .data$p_permutation)

  # ---- Main supplementary table: blocks x corrections -----------------------
  # One row per block of the study. Each correction is computed inside that
  # block's own pot, so the rows are not nested inside one another: the
  # "everything" row is its own pooled correction, not a tally of the three
  # above it.
  n_fmt <- function(x) formatC(x, format = "d", big.mark = ",")
  expo_t <- dplyr::filter(alltests, .data$block == "exposure")
  flag_t <- dplyr::filter(alltests, .data$block == "flagellin")
  long_t <- dplyr::filter(alltests, .data$block == "longitudinal")
  reported <- function(d) sum(d$p_perm < 0.05 & d$p_adj_bh < bh_cutoff, na.rm = TRUE)
  stopifnot(blocks$exposure$n_tests == nrow(expo_t),
            blocks$flagellin$n_tests == nrow(flag_t),
            blocks$longitudinal$n_tests == nrow(long_t),
            blocks$everything$n_tests == nrow(alltests))

  main_table <- tibble::tibble(
    Block = c("Exposure (cross-sectional)", "Flagellin carriage",
              "Longitudinal / paired", "Everything (the 185)"),
    Comparisons = c("70 evaluable of 72", "92 declared", "21", "185 declared"),
    Tests = c(n_fmt(nrow(expo_t)), paste(n_fmt(nrow(flag_t)), "run"),
              n_fmt(nrow(long_t)), n_fmt(nrow(alltests))),
    `Nominal (p < 0.05)` = n_fmt(c(
      sum(expo_t$p_perm < 0.05), sum(flag_t$p_perm < 0.05),
      sum(long_t$p_perm < 0.05), sum(alltests$p_perm < 0.05))),
    `As reported (BH within comparison, q < 0.10)` = n_fmt(c(
      reported(expo_t), reported(flag_t), reported(long_t), reported(alltests))),
    `BH within block (q < 0.10)` = n_fmt(pick("n_bh")),
    Families = n_fmt(pick("n_families")),
    `Hierarchical BB within block (q1 = 0.10)` = n_fmt(pick("n_bb")),
    `BY within block (q < 0.10)` = n_fmt(pick("n_by"))
  )
  print(as.data.frame(main_table))
  summary_tab <- main_table

  # ---- Sheet B: stage-1 family screen, one section per block ----------------
  fam <- dplyr::bind_rows(lapply(ord, function(b) blocks[[b]]$families))

  thresholds <- tibble::tibble(
    quantity = c(
      "permutation replicates B",
      "smallest attainable p-value, (1+0)/(B+1)",
      "tests at the permutation floor, pairwise half",
      "annotation-level tests, 70 evaluable exposure comparisons",
      "annotation-level tests, 21 longitudinal comparisons",
      "flagellin species-timepoint tests",
      "tests in the entire declared study",
      paste0("BH rejection threshold, ", ord, " block, q=0.10"),
      paste0("BY rejection threshold, ", ord, " block, q=0.10"),
      paste0("families in stage 1, ", ord, " block"),
      paste0("families selected at q1=0.10, ", ord, " block"),
      paste0("BB second-stage level q2, ", ord, " block"),
      "Bonferroni threshold, entire study, alpha=0.05",
      "FWER attainable at all",
      "BB with a single family"
    ),
    value = c(
      format(B_perm), format(p_floor, digits = 4), format(sum(tests$b == 0)),
      format(nrow(expo_t)), format(nrow(long_t)), format(nrow(flag_t)),
      format(nrow(alltests)),
      fmt_each(pick("thr_bh")),
      fmt_each(pick("thr_by")),
      as.character(pick("n_families")),
      as.character(pick("n_selected")),
      fmt_each(pick("q2")),
      format(0.05 / nrow(alltests), digits = 4),
      ifelse(0.05 / nrow(alltests) >= p_floor, "yes", "no"),
      "reduces to BH; the flagellin block has one family, so its BB equals its BH"
    )
  )

  out_dir <- file.path("results", "study_wide_multiplicity")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(assoc, file.path(out_dir, "association_screen_tests.csv"))
  readr::write_csv(fam, file.path(out_dir, "block_families.csv"))
  readr::write_csv(published, file.path(out_dir, "reported_associations_fate.csv"))
  readr::write_csv(main_table, file.path(out_dir, "main_table.csv"))
  readr::write_csv(thresholds, file.path(out_dir, "thresholds.csv"))
  writexl::write_xlsx(
    list(
      `Main_table` = main_table,
      `B_families` = fam,
      `C_reported_associations` = published,
      `D_thresholds` = thresholds
    ),
    path = file.path(out_dir, "Supplementary_Table_multiplicity.xlsx")
  )
  cat("\nWrote", out_dir, "\n")
  quit(save = "no", status = 0)
}

# ------------------------------------------------------------------------------
# Supplementary Table S13 (round-3 editor checklist, point 14): exact DELTA
# statistics for
#   A. every association reported as BH-significant in Fig. 6a and Extended
#      Data Table 1 (read from --study-wide's reported_associations_fate.csv);
#   B. every annotation drawn in a DELTA panel: Figs 2d-f, 3d-g, 4e and 6b-h;
#   C. the 21 bootstrap comparisons of Extended Data Fig. 9 (read from
#      results/stability_meta/ED_fig9_stats.csv, written by R/30).
#
# Nothing is recomputed. Rows are read from DELTA_framework/delta_table_fdr.csv
# and from the flagellin summary table, so P and q are the published values.
# The panel specs below mirror the plotting code: Fig 2d-f = R/08
# highlight_points, Fig 3d-f = R/08 breastmilk_cmp_species, Fig 3g = R/24 label
# list (one row per feature, lowest p, as R/24 does), Fig 4e = R/22
# preferred_row_levels (lowest p per microbe and timepoint, as R/22 does),
# Fig 6b = R/17 custom_feature_spec_top3_filtered (per feature, the row with the
# largest |T_obs_stand| across annotation levels, as R/17
# load_max_delta_by_feature does), Fig 6c-h = R/08
# metadata_group_labels / feeding_feature_map.
#
# Sign of T_obs_stand depends on the design: paired tables, T > 0 = higher in
# group1; unpaired tables (and flagellin carriage), T > 0 = higher in group2.
#
# Reached only via:  Rscript R/10-fdr.R --supp-s13
# ------------------------------------------------------------------------------
if (length(args) >= 1 && identical(args[[1]], "--supp-s13")) {
  roots <- file.path("results", c("results", "results_milk"))
  flagellin_path <- file.path("results", "alex_flags", "summary",
                              "delta_table_all_microbiome_recoded.csv")
  reported_path <- file.path("results", "study_wide_multiplicity",
                             "reported_associations_fate.csv")
  out_dir <- file.path("results", "study_wide_multiplicity")
  bh_q <- 0.10

  cmp_dir <- function(cmp) {
    d <- file.path(roots, cmp)
    d <- d[file.exists(file.path(d, "DELTA_framework", "delta_table_fdr.csv"))]
    if (length(d) == 0) stop("No delta_table_fdr.csv for ", cmp)
    d[[1]]
  }
  delta_cache <- list()
  read_delta <- function(cmp) {
    if (is.null(delta_cache[[cmp]])) {
      delta_cache[[cmp]] <<- readr::read_csv(
        file.path(cmp_dir(cmp), "DELTA_framework", "delta_table_fdr.csv"),
        col_types = readr::cols(rank = "c", feature = "c", group1 = "c",
                                group2 = "c", design = "c",
                                .default = readr::col_guess()),
        name_repair = "unique_quiet"
      )
    }
    delta_cache[[cmp]]
  }
  # Unpaired group sizes come from the frame R/03 fed to compute_delta.
  n_cache <- list()
  n_text <- function(cmp, design, g1, g2, n_paired) {
    if (identical(design, "paired")) return(paste(n_paired, "pairs"))
    if (is.null(n_cache[[cmp]])) {
      d <- readRDS(file.path(cmp_dir(cmp), paste0(cmp, "_data.rds")))
      n_cache[[cmp]] <<- d %>%
        dplyr::distinct(group_char, sample_id) %>%
        dplyr::count(group_char)
      rm(d)
    }
    n <- n_cache[[cmp]]
    paste(n$n[match(g1, n$group_char)], "vs", n$n[match(g2, n$group_char)])
  }

  tp_label <- c(
    kid_serum_T2 = "I_B", kid_serum_T6 = "I_M3", kid_serum_T8 = "I_M12",
    mom_serum_T2 = "M_B", mom_kid_serum_T2 = "B dyad serum",
    mom_milk_T4 = "BM_M1", mom_milk_T6 = "BM_M3", mom_milk_T7 = "BM_M6",
    mom_milk_T8 = "BM_M12"
  )
  lvl_label <- c(
    feeding_BF = "breastfed", feeding_MF = "mixed-fed",
    delmode_VG = "vaginal birth", delmode_CS = "caesarean section",
    siblings = "siblings", no_siblings = "no siblings",
    smoking_yes = "maternal smoking", smoking_no = "no maternal smoking",
    preterm_yes = "preterm", preterm_no = "term",
    delplace_home = "home birth", delplace_hospital = "hospital birth",
    sex_male = "male", sex_female = "female"
  )
  split_group <- function(g) {
    hit <- names(tp_label)[g == names(tp_label) |
                             startsWith(g, paste0(names(tp_label), "_"))]
    tp <- hit[which.max(nchar(hit))]
    lvl <- sub(paste0("^", tp, "_?"), "", g)
    list(tp = unname(tp_label[[tp]]),
         lvl = if (nzchar(lvl)) unname(lvl_label[[lvl]]) else "")
  }
  cmp_label <- function(g1, g2) {
    a <- split_group(g1)
    b <- split_group(g2)
    if (nzchar(a$lvl) && identical(a$tp, b$tp)) {
      paste0(a$tp, ": ", a$lvl, " vs ", b$lvl)
    } else {
      paste(trimws(paste(a$tp, a$lvl)), "vs", trimws(paste(b$tp, b$lvl)))
    }
  }
  mark_of <- function(p, q) {
    stars <- dplyr::case_when(p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "")
    m <- paste0(stars, ifelse(!is.na(q) & q < bh_q, "‡", ""))
    ifelse(m == "", "ns", m)
  }

  # One output row per spec row. pick_min = TRUE keeps the lowest-p row of a
  # feature across annotation levels (R/24 behaviour for Fig 3g).
  delta_rows <- function(section, figure, cmp, spec, pick_min = FALSE,
                         pick_max_t = FALSE) {
    d <- read_delta(cmp)
    hits <- if (pick_min) {
      d %>%
        dplyr::filter(.data$feature %in% spec$feature) %>%
        dplyr::group_by(.data$feature) %>%
        dplyr::slice_min(order_by = .data$p_perm, n = 1, with_ties = FALSE) %>%
        dplyr::ungroup() %>%
        dplyr::right_join(spec %>% dplyr::select(-dplyr::any_of("rank")),
                          by = "feature") %>%
        dplyr::arrange(match(.data$feature, spec$feature))
    } else if (pick_max_t) {
      d %>%
        dplyr::filter(.data$feature %in% spec$feature) %>%
        dplyr::group_by(.data$feature) %>%
        dplyr::slice_max(order_by = abs(.data$T_obs_stand), n = 1,
                         with_ties = FALSE) %>%
        dplyr::ungroup() %>%
        dplyr::right_join(spec %>% dplyr::select(-dplyr::any_of("rank")),
                          by = "feature") %>%
        dplyr::arrange(match(.data$feature, spec$feature))
    } else {
      dplyr::left_join(spec, d, by = c("rank", "feature"))
    }
    miss <- hits$label[is.na(hits$p_perm)]
    if (length(miss) > 0) {
      message("  ", figure, " (", cmp, "): no DELTA row for ",
              paste(miss, collapse = ", "))
    }
    hits <- dplyr::filter(hits, !is.na(.data$p_perm))
    tibble::tibble(
      Section = section,
      Figure = figure,
      `Label in figure` = hits$label,
      Comparison = mapply(cmp_label, hits$group1, hits$group2),
      `Comparison ID` = cmp,
      Design = hits$design,
      n = mapply(n_text, cmp, hits$design, hits$group1, hits$group2,
                 hits$n_subjects_paired),
      `Annotation level` = hits$rank,
      Annotation = ifelse(hits$feature == "TRUE",
                          paste(hits$rank, "= TRUE"), hits$feature),
      Peptides = hits$n_peptides_used,
      `T (standardised; NES in figures)` = round(hits$T_obs_stand, 3),
      `Max. delta prevalence (%)` = round(100 * hits$max_delta, 1),
      `Higher in` = ifelse(
        hits$T_obs_stand == 0, "neither",
        ifelse(
        (hits$design == "paired") == (hits$T_obs_stand > 0),
        mapply(function(g) paste(unlist(split_group(g)), collapse = " "),
               hits$group1),
        mapply(function(g) paste(unlist(split_group(g)), collapse = " "),
               hits$group2)
      )) %>% trimws(),
      P = signif(hits$p_perm, 3),
      q = signif(hits$p_adj_bh, 3),
      Significance = mark_of(hits$p_perm, hits$p_adj_bh)
    )
  }
  sp <- function(...) {
    x <- c(...)
    tibble::tibble(rank = x[c(TRUE, FALSE, FALSE)],
                   feature = x[c(FALSE, TRUE, FALSE)],
                   label = x[c(FALSE, FALSE, TRUE)])
  }

  # --- Part B specs -----------------------------------------------------------
  spec_fig2 <- sp(
    "anno_viruses_bacteriophage", "EnterovirusA", "Enterovirus A",
    "anno_viruses_bacteriophage", "HHV4", "EBV",
    "anno_viruses_bacteriophage", "HHV-3", "VZV",
    "anno_viruses_bacteriophage", "RhinovirusA", "Rhinovirus A",
    "anno_viruses_bacteriophage", "RhinovirusB", "Rhinovirus B",
    "genus", "Streptococcus", "Streptococcus",
    "species", "Parabacteroides distasonis", "Parabacteroides distasonis",
    "species", "Barnesiella intestinihominis", "Barnesiella intestinihominis",
    "genus", "Prevotella", "Prevotella",
    "is_flagellum", "TRUE", "Flagellins",
    "genus", "Lactobacillus", "Lactobacillus",
    "anno_food_item", "milk", "Milk",
    "anno_food_item", "wheat", "Wheat"
  )
  spec_fig3 <- sp(
    "species", "Lymphocryptovirus humangamma4", "Lymphocryptovirus humangamma4",
    "species", "Alphainfluenzavirus influenzae", "Alphainfluenzavirus influenzae",
    "species", "Staphylococcus aureus", "Staphylococcus aureus",
    "species", "Escherichia coli", "Escherichia coli",
    "species", "Barnesiella intestinihominis", "Barnesiella intestinihominis",
    "order", "Lactobacillales", "Lactobacillales"
  )
  spec_fig3g <- sp(
    NA, "Pisum sativum", "Pea", NA, "Nectriaceae", "Nectriaceae",
    NA, "ragweed", "Ragweed", NA, "Oreochromis niloticus", "Nile tilapia",
    NA, "Arthroderma benhamiae", "Arthroderma benhamiae",
    NA, "Pecentumvirus LP0832", "Pecentumvirus LP0832",
    NA, "Phocaeicola coprocola", "Phocaeicola coprocola",
    NA, "Onchocercidae", "Onchocercidae",
    NA, "Nicotiana tabacum", "Nicotiana tabacum",
    NA, "Brugia malayi", "Brugia malayi", NA, "Bos taurus", "Cattle",
    NA, "milk", "Milk", NA, "Bubalus bubalis", "Water buffalo",
    NA, "Capra hircus", "Goat", NA, "Ovis aries", "Sheep",
    NA, "Euroglyphus maynei", "Euroglyphus maynei",
    NA, "Lupinus angustifolius", "Lupinus angustifolius",
    NA, "Porcine epidemic diarrhea virus", "Porcine epidemic diarrhea virus",
    NA, "Bacteroides nordii", "Bacteroides nordii",
    NA, "Prevotella sp. CAG:873", "Prevotella sp. CAG:873",
    NA, "Bacteroides acidifaciens", "Bacteroides acidifaciens",
    NA, "Aggregatibacter segnis", "Aggregatibacter segnis",
    NA, "Cervidae", "Deers", NA, "Rangifer tarandus", "Reindeer",
    NA, "Azospirillum sp. 51_20", "Azospirillum sp. 51_20"
  )
  spec_fig6b <- list(
    feeding = sp(
      "anno_food_item", "milk", "Annotation milk",
      "anno_food_item", "pig", "Annotation pig",
      "phylum", "Cossaviricota", "Cossaviricota",
      "species", "Listeria innocua", "Listeria innocua",
      "family", "Orthoherpesviridae", "Orthoherpesviridae",
      "species", "Lactiplantibacillus plantarum", "Lactiplantibacillus plantarum"
    ),
    delmode = sp(
      "species", "Human coronavirus NL63", "Human coronavirus NL63",
      "genus", "Triticum", "Triticum (wheat)",
      "genus", "Aegilops", "Aegilops (goatgrass)",
      "species", "Bacteroides heparinolyticus", "Bacteroides heparinolyticus",
      "species", "Bacteroides sp. HF-5092", "Bacteroides sp. HF-5092",
      "species", "Simplexvirus humanalpha2", "Simplexvirus humanalpha2"
    ),
    siblings = sp(
      "species", "Streptococcus pneumoniae", "Streptococcus pneumoniae",
      "species", "Rhinovirus A", "Rhinovirus A",
      "species", "Bacteroides eggerthii", "Bacteroides eggerthii",
      "species", "Staphylococcus aureus", "Staphylococcus aureus",
      "species", "Ovis aries", "Ovis aries (sheep)",
      "order", "Galliformes", "Galliformes (chicken-like birds)"
    ),
    smoking = sp(
      "species", "Bifidobacterium breve", "Bifidobacterium breve",
      "species", "Coprococcus comes", "Coprococcus comes",
      "species", "Orthopneumovirus hominis", "Orthopneumovirus hominis",
      "species", "Betainfluenzavirus influenzae", "Betainfluenzavirus influenzae",
      "genus", "Bacillus", "Bacillus"
    ),
    preterm = sp(
      "family", "Erysipelotrichaceae", "Erysipelotrichaceae",
      "species", "Holdemanella biformis", "Holdemanella biformis",
      "species", "Lactobacillus kitasatonis", "Lactobacillus kitasatonis",
      "species", "Blautia wexlerae", "Blautia wexlerae",
      "genus", "Vibrio", "Vibrio",
      "order", "Campylobacterales", "Campylobacterales"
    ),
    delplace = sp(
      "species", "Simplexvirus humanalpha1", "Simplexvirus humanalpha1",
      "genus", "Bordetella", "Bordetella",
      "species", "Enterovirus C", "Enterovirus C",
      "species", "Gelderlandvirus s16", "Gelderlandvirus s16",
      "anno_viruses_bacteriophage", "mastadenovirusA", "Mastadenovirus A",
      "species", "Cytomegalovirus humanbeta5", "Cytomegalovirus humanbeta5"
    ),
    sex = sp(
      "species", "Haemophilus influenzae", "Haemophilus influenzae",
      "species", "Actinidia deliciosa", "Actinidia deliciosa"
    )
  )
  var_cmp <- c(
    feeding = "kid_serum_%s_feeding_BF_vs_kid_serum_%s_feeding_MF",
    delmode = "kid_serum_%s_delmode_VG_vs_kid_serum_%s_delmode_CS",
    siblings = "kid_serum_%s_siblings_vs_kid_serum_%s_no_siblings",
    smoking = "kid_serum_%s_smoking_yes_vs_kid_serum_%s_smoking_no",
    preterm = "kid_serum_%s_preterm_yes_vs_kid_serum_%s_preterm_no",
    delplace = "kid_serum_%s_delplace_home_vs_kid_serum_%s_delplace_hospital",
    sex = "kid_serum_%s_sex_male_vs_kid_serum_%s_sex_female"
  )
  milk_species <- sp(
    "species", "Bos taurus", "Milk proteins (Bos taurus)",
    "species", "Bubalus bubalis", "Milk proteins (Bubalus bubalis)",
    "species", "Capra hircus", "Milk proteins (Capra hircus)",
    "species", "Ovis aries", "Milk proteins (Ovis aries)",
    "species", "Rangifer tarandus", "Milk proteins (Rangifer tarandus)",
    "species", "Sus scrofa", "Milk proteins (Sus scrofa)"
  )
  feeding_rest <- sp(
    "family", "Orthoherpesviridae", "Orthoherpesviridae",
    "species", "Mycoplasmoides pneumoniae", "Mycoplasmoides pneumoniae",
    "genus", "Simplexvirus", "Simplexvirus",
    "species", "Pseudomonas aeruginosa", "Pseudomonas aeruginosa"
  )
  delmode_set <- sp(
    "species", "Streptococcus pneumoniae", "Streptococcus pneumoniae",
    "species", "Varicellovirus humanalpha3", "Varicellovirus humanalpha3",
    "species", "Rhinovirus B", "Rhinovirus B",
    "species", "Simplexvirus humanalpha2", "Simplexvirus humanalpha2",
    "order", "Poales", "Poales (grass)"
  )
  spec_fig6ch <- list(
    list("Fig. 6c", sprintf(var_cmp[["feeding"]], "T6", "T6"),
         dplyr::bind_rows(milk_species, feeding_rest)),
    list("Fig. 6d", sprintf(var_cmp[["feeding"]], "T8", "T8"),
         dplyr::bind_rows(milk_species, feeding_rest)),
    list("Fig. 6e", sprintf(var_cmp[["siblings"]], "T8", "T8"), sp(
      "species", "Staphylococcus aureus", "Staphylococcus aureus",
      "species", "Streptococcus pneumoniae", "Streptococcus pneumoniae",
      "species", "Clostridium perfringens", "Clostridium perfringens",
      "species", "Rhinovirus A", "Rhinovirus A",
      "species", "Pisum sativum", "Pisum sativum (pea)"
    )),
    list("Fig. 6f", sprintf(var_cmp[["sex"]], "T8", "T8"), sp(
      "species", "Haemophilus influenzae", "Haemophilus influenzae",
      "species", "Barnesiella intestinihominis", "Barnesiella intestinihominis",
      "species", "Phocaeicola dorei", "Phocaeicola dorei",
      "species", "Simplexvirus humanalpha1", "Simplexvirus humanalpha1",
      "species", "Blautia sp. KLE 1732", "Blautia sp. KLE 1732"
    )),
    list("Fig. 6g", sprintf(var_cmp[["delmode"]], "T6", "T6"), delmode_set),
    list("Fig. 6h", sprintf(var_cmp[["delmode"]], "T8", "T8"), delmode_set)
  )

  sec_b <- "B. Annotations shown in figures"
  part_b <- list()
  for (pn in list(c("Fig. 2d", "mom_serum_T2_vs_kid_serum_T2"),
                  c("Fig. 2e", "kid_serum_T2_vs_kid_serum_T6"),
                  c("Fig. 2f", "kid_serum_T2_vs_kid_serum_T8"))) {
    part_b[[length(part_b) + 1]] <- delta_rows(sec_b, pn[[1]], pn[[2]], spec_fig2)
  }
  for (pn in list(c("Fig. 3d", "mom_milk_T4_vs_mom_milk_T7"),
                  c("Fig. 3e", "mom_serum_T2_vs_mom_milk_T4"),
                  c("Fig. 3f", "kid_serum_T6_vs_mom_milk_T6"))) {
    part_b[[length(part_b) + 1]] <- delta_rows(sec_b, pn[[1]], pn[[2]], spec_fig3)
  }
  part_b[[length(part_b) + 1]] <- delta_rows(
    sec_b, "Fig. 3g, x axis", "kid_serum_T2_vs_kid_serum_T6",
    spec_fig3g, pick_min = TRUE)
  part_b[[length(part_b) + 1]] <- delta_rows(
    sec_b, "Fig. 3g, y axis (plotted as -T)", "kid_serum_T6_vs_mom_milk_T6",
    spec_fig3g, pick_min = TRUE)

  # Fig 4e: anti-flagellin IgG at M12 vs carriage of each species (R/22).
  flag_order <- c(
    "Blautia_faecis.t__SGB4820", "Eubacterium_rectale.t__SGB4933_group",
    "Lacrimispora_amygdalina.t__SGB4716", "Roseburia_faecis.t__SGB4925",
    "Anaerostipes_hadrus.t__SGB4540_group", "Enterocloster_aldensis.t__SGB4762",
    "Blautia_wexlerae.t__SGB4837_group",
    "Fusicatenibacter_saccharivorans.t__SGB4874",
    "Clostridiaceae_bacterium.t__SGB4269", "Clostridium_sp_AF34_10BH.t__SGB4914",
    "Clostridium_symbiosum.t__SGB4699", "Clostridium_neonatale.t__SGB6169",
    "Agathobaculum_butyriciproducens.t__SGB14993_group",
    "Faecalibacterium_prausnitzii.t__SGB15316_group",
    "Faecalibacterium_prausnitzii.t__SGB15342",
    "Bifidobacterium_longum.t__SGB17248", "Bifidobacterium_bifidum.t__SGB17256",
    "Erysipelatoclostridium_ramosum.t__SGB6744", "Eggerthella_lenta.t__SGB14809",
    "Veillonella_atypica.t__SGB6936", "Veillonella_dispar.t__SGB6952",
    "Klebsiella_oxytoca.t__SGB10118", "Phocaeicola_dorei.t__SGB1815",
    "Bacteroides_ovatus.t__SGB1871", "Lacticaseibacillus_rhamnosus.t__SGB7144",
    "Lacticaseibacillus_paracasei.t__SGB7142"
  )
  flag_tp <- c(m6 = "M6", m9 = "M9", m12 = "M12", combined = "M6, M9, M12 combined")
  flag <- readr::read_csv(flagellin_path, show_col_types = FALSE,
                          col_types = readr::cols(group1 = "c", group2 = "c",
                                                  .default = readr::col_guess())) %>%
    dplyr::filter(.data$microbiome_tested %in% flag_order,
                  .data$timepoint %in% names(flag_tp)) %>%
    dplyr::group_by(.data$microbiome_tested, .data$timepoint) %>%
    dplyr::arrange(.data$p_perm, dplyr::desc(abs(.data$D_standardized)),
                   .by_group = TRUE) %>%
    dplyr::slice_head(n = 1) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      ord = match(.data$microbiome_tested, flag_order) * 10 +
        match(.data$timepoint, names(flag_tp))
    ) %>%
    dplyr::arrange(.data$ord)
  flag_species <- function(x) {
    s <- gsub("_", " ", sub("\\.t__.*$", "", x))
    dup <- s %in% c("Faecalibacterium prausnitzii")
    ifelse(dup, paste0(s, " (", sub("^.*\\.t__", "", x), ")"), s)
  }
  flag_rows <- function(f, section, figure) {
    tibble::tibble(
      Section = section,
      Figure = figure,
      `Label in figure` = flag_species(f$microbiome_tested),
      Comparison = paste0("Anti-flagellin IgG at I_M12; carriage at ",
                          flag_tp[f$timepoint], ": carriers vs non-carriers"),
      `Comparison ID` = f$comparison_id,
      Design = f$design,
      n = NA_character_,
      `Annotation level` = f$rank,
      Annotation = f$microbiome_tested,
      Peptides = f$n_peptides_used,
      `T (standardised; NES in figures)` = round(f$D_standardized, 3),
      `Max. delta prevalence (%)` = round(100 * f$max_delta, 1),
      `Higher in` = dplyr::case_when(f$D_standardized > 0 ~ "carriers",
                                     f$D_standardized < 0 ~ "non-carriers",
                                     TRUE ~ "neither"),
      P = signif(f$p_perm, 3),
      q = signif(f$p_adj_bh, 3),
      Significance = mark_of(f$p_perm, f$p_adj_bh)
    )
  }
  part_b[[length(part_b) + 1]] <- flag_rows(flag, sec_b, "Fig. 4e")
  message("  Fig. 4e: ", nrow(flag), " of ", 4 * length(flag_order),
          " cells tested")

  for (tp in c("T2", "T6", "T8")) {
    for (v in names(spec_fig6b)) {
      part_b[[length(part_b) + 1]] <- delta_rows(
        sec_b, paste0("Fig. 6b, ", c(T2 = "I_B", T6 = "I_M3", T8 = "I_M12")[[tp]]),
        sprintf(var_cmp[[v]], tp, tp), spec_fig6b[[v]], pick_max_t = TRUE)
    }
  }
  for (pn in spec_fig6ch) {
    part_b[[length(part_b) + 1]] <- delta_rows(sec_b, pn[[1]], pn[[2]], pn[[3]])
  }
  part_b <- dplyr::bind_rows(part_b)

  # --- Part A: reported associations (Fig 6a ‡ counts, Extended Data Table 1)
  sec_a <- "A. Reported associations (BH q < 0.10)"
  rep <- readr::read_csv(reported_path, show_col_types = FALSE,
                         col_types = readr::cols(annotation = "c",
                                                 annotation_rank = "c",
                                                 .default = readr::col_guess()))
  fig6a_cmp <- grepl("^kid_serum_T[268]_", rep$comparison)
  part_a <- list()
  for (i in seq_len(nrow(rep))) {
    r <- rep[i, ]
    if (r$comparison == "flagellin_combined") {
      f <- flag %>% dplyr::filter(.data$microbiome_tested == r$annotation,
                                  .data$timepoint == "combined")
      if (nrow(f) != 1) stop("Reported flagellin row not found: ", r$annotation)
      part_a[[i]] <- flag_rows(f, sec_a, "Fig. 4d, e; Extended Data Table 1")
    } else {
      part_a[[i]] <- delta_rows(
        sec_a,
        if (fig6a_cmp[[i]]) "Fig. 6a; Extended Data Table 1" else "Extended Data Table 1",
        r$comparison,
        # flag annotations are stored as "<rank> = TRUE" in that file
        tibble::tibble(rank = r$annotation_rank,
                       feature = sub("^.* = ", "", r$annotation),
                       label = r$annotation)
      )
      # The published row must be the one we read back.
      stopifnot(isTRUE(all.equal(part_a[[i]]$P, signif(r$p_permutation, 3))),
                isTRUE(all.equal(part_a[[i]]$q, signif(r$q_as_reported, 3))))
    }
  }
  part_a <- dplyr::bind_rows(part_a) %>% dplyr::select(-"Label in figure")

  # --- Part C: Extended Data Fig. 9 (bootstrap difference in mean stability)
  ed9 <- readr::read_csv(file.path("results", "stability_meta", "ED_fig9_stats.csv"),
                         show_col_types = FALSE)
  ed9_panel <- c(siblings = "a", delmode = "b", delplace = "c",
                 feeding = "d", smoking = "e", sex = "f",
                 preterm = " (preterm birth; in the BH family, not plotted)")
  ed9_name <- c(siblings = "siblings", delmode = "delivery mode",
                delplace = "delivery place", feeding = "feeding",
                smoking = "maternal smoking", sex = "infant sex",
                preterm = "preterm birth")
  part_c <- ed9 %>%
    dplyr::mutate(ord = match(.data$variable, names(ed9_panel)) * 10 +
                    match(.data$contrast, c("M0 vs M3", "M0 vs M12", "M3 vs M12"))) %>%
    dplyr::arrange(.data$ord) %>%
    dplyr::transmute(
      Section = "C. Repertoire stability by metadata (Extended Data Fig. 9)",
      Figure = paste0("Extended Data Fig. 9", ed9_panel[.data$variable]),
      `Label in figure` = .data$contrast,
      Comparison = paste0(ed9_name[.data$variable], ": ", .data$level_a,
                          " vs ", .data$level_b, " (stability ",
                          .data$contrast, ")"),
      `Comparison ID` = .data$variable,
      Design = "unpaired",
      n = paste(.data$n_a, "vs", .data$n_b),
      `Higher in` = ifelse(.data$diff > 0, .data$level_b, .data$level_a),
      `Mean difference` = signif(.data$diff, 3),
      `95% CI` = paste0(signif(.data$ci_low, 3), " to ", signif(.data$ci_high, 3)),
      P = signif(.data$p, 3),
      q = signif(.data$p_adj, 3),
      Significance = ifelse(.data$p_adj < 0.05, "*", "ns")
    )

  s13 <- dplyr::bind_rows(part_a, part_b, part_c) %>%
    dplyr::relocate("Label in figure", .after = "Figure")

  notes <- tibble::tibble(
    Column = c(
      "Section", "Figure", "Label in figure", "Comparison", "Comparison ID",
      "Design", "n", "Annotation level", "Annotation", "Peptides",
      "T (standardised; NES in figures)", "Max. delta prevalence (%)",
      "Higher in", "P", "q", "Significance", "Mean difference", "95% CI"
    ),
    Meaning = c(
      "A: every association reported as BH-significant (Fig. 6a, Extended Data Table 1). B: every annotation drawn in a DELTA panel. C: Extended Data Fig. 9 stability comparisons (bootstrap).",
      "Figure panel in which the annotation is shown.",
      "Name used in the figure (key, axis label or point label).",
      "Groups compared. B dyad serum: infant serum at birth, maternal serum at birth where the infant sample was missing. Fig. 4e: anti-flagellin IgG in infant serum at M12, carriers vs non-carriers of the species at the stated microbiome time point.",
      "Results folder of the comparison.",
      "paired: label flipping within subject or dyad; unpaired: subject-label permutation.",
      "Samples per group (unpaired, group order as in Comparison) or number of pairs (paired).",
      "Annotation level of the test (taxonomic rank or curated annotation).",
      "Annotation tested.",
      "Peptides in the annotation set.",
      "Standardised DELTA statistic, (T_obs - mean of null) / SD of null; shown as NES in the figures.",
      "Largest per-peptide difference in seroprevalence between the two groups.",
      "Group with the higher seroprevalence across the annotation.",
      "A, B: two-sided permutation P (B = 150,000; add-one, minimum attainable P = 6.67 x 10^-6). C: two-sided bootstrap P (5,000 resamples within each group; twice the smaller fraction of bootstrap differences >= 0 or <= 0).",
      "Benjamini-Hochberg q within the comparison (identical peptide sets counted once); Fig. 4e: across all 348 anti-flagellin carriage tests; C: across the seven variables within each time interval.",
      "A, B: * P < 0.05, ** P < 0.01, ‡ q < 0.10, ns P >= 0.05. C: as in the figure, from adjusted P (ns, q >= 0.05).",
      "C: difference in mean stability (Kulczynski similarity between an infant's two time points), second group minus first.",
      "C: bootstrap percentile interval (2.5th to 97.5th percentile)."
    )
  )

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  writexl::write_xlsx(list(S13 = s13, S13_columns = notes),
                      path = file.path(out_dir, "Supplementary_Table_S13_DELTA.xlsx"))
  readr::write_csv(s13, file.path(out_dir, "Supplementary_Table_S13_DELTA.csv"))
  print(dplyr::count(s13, .data$Section, .data$Figure), n = Inf)
  cat("\nWrote", file.path(out_dir, "Supplementary_Table_S13_DELTA.xlsx"), "\n")
  quit(save = "no", status = 0)
}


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
