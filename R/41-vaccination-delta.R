################################################################################
################ VACCINATION-STRATIFIED ANALYSIS OF THE INFANT REPERTOIRE ######
################################################################################
# Question: does the routine infant vaccination schedule leave a mark on the
# antibody repertoire measured at M3 and M12? The two doses given at 6-9 weeks
# precede both sampling points, so infants are split by whether they received
# them and the two strata are compared within each timepoint.
#
# DATA AND MAPPING
#   data/vaccination_LLNEXT_phipseq.txt carries one row per infant.
#   next_id_infant maps onto subject_id of the parquet by dropping the LLNEXT
#   prefix ("LLNEXTnnnnnn" -> "nnnnnn"); all 128 infants match.
#   Only the two 6-9 week columns are used:
#     DKTP_Hib_HepB_6_9_weeks, Pneumokok_6_9_weeks
#   Infants with a missing status are dropped from the arm (~50 per timepoint).
#
#   Timepoints are the study's own flag columns:
#     M3  = kid_serum_T6  (timepoint_recoded T6, median 3.05 months)
#     M12 = kid_serum_T8  (timepoint_recoded T8, median 12.3 months)
#   One sample per subject per timepoint, so every arm is an UNPAIRED
#   two-group comparison: stat_mode = "srlr", paired_by = NULL.
#
#   Four arms, group sizes (vaccinated vs unvaccinated):
#     M3_DKTP        49 vs 22        M12_DKTP        50 vs 22
#     M3_Pneumokok   55 vs 15        M12_Pneumokok   56 vs 15
#   The Pneumokok arms lean on 15 unvaccinated infants and are correspondingly
#   underpowered; read them next to the DKTP arms, not on their own.
#
# WHAT IT RUNS - the R/03-analysis.R pipeline, per arm:
#   alpha diversity   compute_alpha() + compute_alpha_significance()
#   beta diversity    kulczynski on hellinger-normalised presence, PCoA,
#                     capscale, PERMANOVA, dispersion, 2D/3D t-SNE
#   POP               compute_pop() at peptide level and at the taxonomic ranks
#   DELTA             compute_delta() with the paper's settings, taken from
#                     R/37-delta-validation-common.R rather than re-copied
#   FDR               per-arm BH and empirical null, as in R/10-fdr.R
#   per-feature       scatter / deltaplot / ECDF for every nominally
#                     significant DELTA feature
#
# Multiplicity is controlled PER ARM: each arm is one family, exactly as R/10
# treats each comparison. Redundant hypotheses are collapsed on the identity of
# the peptide set behind each stratum before adjustment; see arm_stratum_keys().
#
# REQUIRES phiper 0.4.2 (R/33 onwards). The 0.2.6 calls of R/03 do not exist
# here: phip_convert()/ph_prevalence_compare()/compute_alpha_diversity() are
# replaced by plain data frames plus compute_pop()/compute_alpha(), and
# forestplot() now returns list(data, plot) instead of a bare ggplot.
# plot_enrichment_counts() is not reproduced: 0.4.2 restricts it to <phip_data>
# objects, which cannot be built from the parquet without a phiperio import.
#
# Cost: B = 150000 permutations over ~2600 annotations, four times. This is a
# cluster-sized job. Override for a pilot:
#   VACC_PERM=2000 VACC_CORES=8 Rscript R/41-vaccination-delta.R
#
# Output: results/vaccination/
#   sample_sizes.csv                       - n per group, per arm
#   delta_all_arms.csv                     - the four FDR tables, stacked
#   BH_selection_vaccination.csv           - p_perm < 0.05 & q_BH < 0.1
#   FDR_selection_vaccination_fdr_lt_0.2.csv
#   <arm>/alpha_diversity/                 - table, significance, plots
#   <arm>/beta_diversity/                  - distances, PCoA/capscale/PERMANOVA/
#                                            dispersion/t-SNE objects and plots
#   <arm>/POP_framework/                   - prevalence tables and scatters
#   <arm>/DELTA_framework/                 - delta tables, FDR table, forestplots
#   <arm>/DELTA_framework/interesting_features/ - per-feature plots
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(arrow)
  library(readr)
  library(tibble)
  library(rlang)
  library(digest)
  library(locfdr)
  library(openxlsx)
  library(ggplot2)
  library(Cairo)
})

# the paper's DELTA configuration, run_delta(), load_study_peplib() and
# setup_parallel(); sourcing it keeps this script from re-copying settings that
# R/37 already pins to R/03-analysis.R
source("R/37-delta-validation-common.R")

SEED <- 41202607
set.seed(SEED)

PARQUET   <- "data/phiper_validated_babies_full.parquet"
VACC_FILE <- "data/vaccination_LLNEXT_phipseq.txt"
OUT_ROOT  <- file.path("results", "vaccination")

B_PERM  <- as.integer(Sys.getenv("VACC_PERM", as.character(STUDY_B_PERMUTATIONS)))
N_CORES <- as.integer(Sys.getenv("VACC_CORES", "30"))
MAX_GB  <- as.numeric(Sys.getenv("VACC_MAXGB", "40"))

dir.create(OUT_ROOT, recursive = TRUE, showWarnings = FALSE)

TAX_RANKS <- c("phylum", "class", "order", "family", "genus", "species")

# ------------------------------------------------------------------------------
# arms
# ------------------------------------------------------------------------------

TIMEPOINTS <- list(
  M3  = "kid_serum_T6",
  M12 = "kid_serum_T8"
)

VACCINES <- list(
  DKTP      = "DKTP_Hib_HepB_6_9_weeks",
  Pneumokok = "Pneumokok_6_9_weeks"
)

ARMS <- unlist(
  lapply(names(TIMEPOINTS), function(tp) {
    lapply(names(VACCINES), function(vac) {
      list(
        id      = paste(tp, vac, sep = "_"),
        tp      = tp,
        flag    = TIMEPOINTS[[tp]],
        vaccine = vac,
        column  = VACCINES[[vac]],
        group1  = paste(vac, tp, "unvaccinated", sep = "_"),
        group2  = paste(vac, tp, "vaccinated", sep = "_")
      )
    })
  }),
  recursive = FALSE
)
names(ARMS) <- vapply(ARMS, function(a) a$id, character(1))
ARMS_ALL <- ARMS

# VACC_ARMS restricts the run to named arms, for pilots and for one-arm-per-task
# cluster jobs; the same role CMP_KEY plays in R/03-analysis.R
arms_env <- Sys.getenv("VACC_ARMS", "")
if (nzchar(arms_env)) {
  wanted <- trimws(strsplit(arms_env, ",")[[1]])
  unknown <- setdiff(wanted, names(ARMS))
  if (length(unknown)) {
    stop("Unknown arm(s) in VACC_ARMS: ", paste(unknown, collapse = ", "),
         ". Available: ", paste(names(ARMS), collapse = ", "))
  }
  ARMS <- ARMS[wanted]
}

# ------------------------------------------------------------------------------
# vaccination table
# ------------------------------------------------------------------------------

vacc <- read.delim(VACC_FILE, stringsAsFactors = FALSE) %>%
  transmute(
    subject_id = sub("^LLNEXT", "", .data$next_id_infant),
    !!VACCINES$DKTP      := .data[[VACCINES$DKTP]],
    !!VACCINES$Pneumokok := .data[[VACCINES$Pneumokok]]
  )

peplib <- load_study_peplib()

# ------------------------------------------------------------------------------
# per-arm FDR
# ------------------------------------------------------------------------------
# Same procedure as R/10-fdr.R: BH over p_perm plus an empirical-null fdr from
# locfdr on T_obs_stand, after collapsing strata that test the identical peptide
# set (anno_animals/mouse, genus/Mus and species/Mus musculus are one hypothesis,
# not three). R/10 rebuilds that peptide universe by resolving the group labels
# as flag columns of the parquet, which cannot work here - these groups come from
# the vaccination table, not from the parquet - so the universe is handed in
# instead. The hash itself is identical: sha1 over the sorted peptide_id set.

arm_stratum_keys <- function(used_peptides, peplib, rank_cols) {
  lib <- peplib[peplib$peptide_id %in% used_peptides, , drop = FALSE]

  keys <- lapply(intersect(rank_cols, names(lib)), function(rk) {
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
  })

  dplyr::bind_rows(keys)
}

# Strata whose rebuilt peptide count does not reproduce n_peptides_used are left
# un-collapsed rather than merged on a guess.
arm_attach_keys <- function(delta_df, keys) {
  joined <- delta_df %>%
    dplyr::left_join(keys, by = c("rank", "feature"))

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

BH_CUTOFF      <- 0.1
EMP_FDR_CUTOFF <- 0.2

emp_null_fdr <- function(z_vals, label) {
  out <- rep(NA_real_, length(z_vals))
  keep <- is.finite(z_vals)
  if (sum(keep) == 0) {
    warning("No finite T_obs_stand values (", label, ")")
    return(out)
  }
  ef <- tryCatch(
    locfdr::locfdr(z_vals[keep], plot = 0, df = 7, nulltype = 1),
    error = function(e) {
      warning("locfdr failed (", label, "): ", conditionMessage(e))
      NULL
    }
  )
  if (!is.null(ef) && !is.null(ef$fdr) && length(ef$fdr) == sum(keep)) {
    out[keep] <- ef$fdr
  }
  out
}

arm_fdr <- function(delta_df, used_peptides) {
  keys <- arm_stratum_keys(used_peptides, peplib, STUDY_RANK_COLS)
  delta_df <- arm_attach_keys(delta_df, keys)

  n_unverified <- sum(!delta_df$key_verified)
  if (n_unverified > 0) {
    warning(n_unverified, " strata could not be verified against ",
            "n_peptides_used; these are left un-collapsed.")
  }

  # primary arm: one test per distinct peptide set
  uniq <- delta_df %>%
    dplyr::distinct(test_id, .keep_all = TRUE) %>%
    dplyr::mutate(p_adj_bh = p.adjust(p_perm, method = "BH"))
  uniq$fdr_emp_null <- emp_null_fdr(uniq$T_obs_stand, "primary")

  out <- delta_df %>%
    dplyr::left_join(
      dplyr::select(uniq, test_id, p_adj_bh, fdr_emp_null),
      by = "test_id"
    ) %>%
    # sensitivity arm: every (rank, feature) stratum, no collapsing
    dplyr::mutate(
      p_adj_bh_nodedup = p.adjust(p_perm, method = "BH"),
      fdr_emp_null_nodedup = emp_null_fdr(T_obs_stand, "sensitivity")
    )

  message(sprintf(
    "  FDR: rows %d | tests %d | unverified %d | BH q<%.2f: %d | locfdr<%.2f: %d",
    nrow(out), nrow(uniq), n_unverified,
    BH_CUTOFF, sum(uniq$p_adj_bh < BH_CUTOFF, na.rm = TRUE),
    EMP_FDR_CUTOFF, sum(uniq$fdr_emp_null < EMP_FDR_CUTOFF, na.rm = TRUE)
  ))

  out
}

# ------------------------------------------------------------------------------
# per-feature plots, as in R/03-analysis.R
# ------------------------------------------------------------------------------

SPECIAL_FEATURES <- c(
  "is_IEDB_or_cntrl", "is_auto", "is_infect", "is_EBV",
  "is_toxin", "is_PNP", "is_EM", "is_MPA", "is_patho",
  "is_probio", "is_IgA", "is_flagellum", "signalp6_slow",
  "is_topgraph_new", "is_allergens",
  "anno_is_fungi", "anno_is_food", "anno_is_homo_sapiens", "anno_is_lacto_phage"
)

# peptides carrying a DELTA feature: the is_*/anno_is_* flags are matched in
# their TRUE state, everything else by value across the taxonomic columns
feature_peptides <- function(feature, peplib, tax_cols) {
  if (feature %in% SPECIAL_FEATURES) {
    vals <- peplib[[feature]]
    present <- !is.na(vals) & as.logical(vals)
  } else if (feature %in% names(peplib)) {
    vals <- peplib[[feature]]
    present <- as.logical(vals)
    present[is.na(present)] <- FALSE
  } else {
    matches <- lapply(tax_cols, function(col) {
      vals <- peplib[[col]]
      !is.na(vals) & vals == feature
    })
    present <- Reduce(`|`, matches)
  }
  unique(as.character(peplib$peptide_id[present]))
}

add_background_static <- function(p, bg, size = 1, alpha = 0.35,
                                  color = "#808080") {
  if (is.null(bg) || !nrow(bg)) {
    return(p)
  }
  bg_layer <- ggplot2::geom_point(
    data = bg,
    mapping = ggplot2::aes(x = percent1, y = percent2),
    inherit.aes = FALSE,
    color = color, size = size, alpha = alpha, show.legend = FALSE
  )
  p$layers <- c(list(bg_layer), p$layers)
  p
}

CAT_COLORS <- c(
  "significant (wBH, per rank)" = "#FF1744",
  "nominal only"                = "#00E676",
  "not significant"             = "#2979FF",
  "all peptides"                = "#7A7A7A"
)

plot_feature_all <- function(feature_name, group1, group2, feature_data,
                             pep_tbl, out_dir) {
  if (is.null(feature_data) || nrow(feature_data) == 0L) {
    message("  skipping ", feature_name, " (no peptide data)")
    return(invisible(NULL))
  }
  safe_name <- gsub("[^A-Za-z0-9_-]+", "_", as.character(feature_name))
  base_dir <- file.path(out_dir, "DELTA_framework", "interesting_features")
  scatter_dir <- file.path(base_dir, "scatter")
  dir.create(scatter_dir, recursive = TRUE, showWarnings = FALSE)
  file_prefix <- file.path(base_dir, safe_name)
  scatter_prefix <- file.path(scatter_dir, safe_name)

  # background: every other peptide, thinned to unique (percent1, percent2)
  bg_df <- pep_tbl %>%
    dplyr::filter(!(feature %in% feature_data$feature)) %>%
    dplyr::slice_sample(prop = 1) %>%
    dplyr::distinct(percent1, percent2, .keep_all = TRUE)

  ## ---------------- SCATTER STATIC ----------------
  CairoSVG(paste0(scatter_prefix, "_scatter_static.svg"),
    dpi = 300, height = 30, width = 30, unit = "cm", bg = "white"
  )
  p_scatter <- phiper::scatter_static(
    df = feature_data,
    pair = c(group1, group2),
    xlab = group1,
    ylab = group2,
    point_size = 2,
    point_alpha = 0.85,
    jitter_width_pp = 0.15,
    jitter_height_pp = 0.15,
    font_family = "Montserrat",
    font_size = 12
  ) +
    ggplot2::coord_cartesian(xlim = c(-2, 102), ylim = c(-2, 102), expand = TRUE) +
    ggplot2::theme(
      plot.margin = grid::unit(c(12, 12, 12, 12), "pt"),
      text        = ggplot2::element_text(family = "Montserrat")
    ) +
    ggplot2::ggtitle(feature_name)
  print(add_background_static(p_scatter, bg = bg_df))
  dev.off()

  ## ---------------- SCATTER INTERACTIVE ----------------
  bg_inter <- bg_df %>%
    dplyr::select(-dplyr::any_of("category")) %>%
    dplyr::mutate(category = "all peptides")

  p_inter <- phiper::scatter_interactive(
    df = feature_data,
    pair = c(group1, group2),
    xlab = group1,
    ylab = group2,
    peplib = peplib,
    background_df = bg_inter,
    background_name = "all peptides",
    background_color = "#808080",
    background_alpha = 0.40,
    background_size = 7,
    category_colors = CAT_COLORS,
    point_size = 16,
    point_alpha = 0.95,
    jitter_width_pp = 0.05,
    jitter_height_pp = 0.05,
    font_size = 12
  )
  p_inter <- plotly::layout(
    p_inter,
    autosize = TRUE,
    margin   = list(l = 70, r = 30, t = 10, b = 70),
    xaxis    = list(range = c(-2, 102), automargin = TRUE),
    yaxis    = list(range = c(-2, 102), automargin = TRUE)
  )
  htmlwidgets::saveWidget(
    p_inter,
    file = paste0(file_prefix, "_scatter_interactive.html"),
    selfcontained = FALSE
  )

  ## ---------------- DELTA PLOT ----------------
  use_smooth <- nrow(feature_data) >= 7
  smooth_k <- if (use_smooth) 3L else 1L

  CairoSVG(paste0(file_prefix, "_deltaplot_static.svg"),
    dpi = 300, height = 30, width = 30, unit = "cm", bg = "white"
  )
  print(
    phiper::deltaplot(
      prev_tbl             = feature_data,
      group_pair_values    = c(group1, group2),
      group_labels         = c(group1, group2),
      point_jitter_width   = 0.01,
      point_jitter_height  = 0.01,
      point_alpha          = 0.6,
      point_size           = 6,
      add_smooth           = use_smooth,
      smooth_k             = smooth_k,
      arrow_head_length_mm = 4,
      plot_title           = feature_name
    ) +
      ggplot2::theme(text = ggplot2::element_text(family = "Montserrat", size = 12))
  )
  dev.off()

  ## ---------------- ECDF ----------------
  CairoSVG(paste0(file_prefix, "_ecdfplot_static.svg"),
    dpi = 300, height = 30, width = 30, unit = "cm", bg = "white"
  )
  print(
    phiper::ecdf_plot(
      prev_tbl          = feature_data,
      group_pair_values = c(group1, group2),
      group_labels      = c(group1, group2),
      line_width_pt     = 1,
      line_alpha        = 1,
      show_median_lines = TRUE,
      show_ks_test      = TRUE,
      plot_title        = feature_name
    ) +
      ggplot2::theme(text = ggplot2::element_text(family = "Montserrat", size = 12))
  )
  dev.off()

  invisible(NULL)
}

# ------------------------------------------------------------------------------
# one arm
# ------------------------------------------------------------------------------

run_arm <- function(arm, dat_tp) {
  message("\n=== arm: ", arm$id, " (", arm$column, ") ===")
  out_dir <- file.path(OUT_ROOT, arm$id)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  status <- vacc %>%
    dplyr::select(subject_id, status = dplyr::all_of(arm$column)) %>%
    dplyr::filter(!is.na(status)) %>%
    dplyr::mutate(
      group_char = ifelse(status == "Yes", arm$group2, arm$group1)
    ) %>%
    dplyr::select(subject_id, group_char)

  dat <- dat_tp %>%
    dplyr::inner_join(status, by = "subject_id")

  n_tbl <- dat %>%
    dplyr::distinct(sample_id, group_char) %>%
    dplyr::count(group_char, name = "n_samples")
  message("  ", paste(n_tbl$group_char, n_tbl$n_samples, collapse = " | "))

  # ------------------ alpha diversity --------------------
  alpha_dir <- file.path(out_dir, "alpha_diversity")
  dir.create(alpha_dir, recursive = TRUE, showWarnings = FALSE)

  alpha_div <- phiper::compute_alpha(
    x = dat, group_cols = "group_char", ranks = "peptide_id", mode = "binary"
  )
  saveRDS(alpha_div, file.path(alpha_dir, "alpha_diversity.rds"))
  openxlsx::write.xlsx(
    as.data.frame(alpha_div$group_char),
    file.path(alpha_dir, "table.xlsx")
  )

  alpha_sig <- phiper::compute_alpha_significance(
    alpha_div, group_col = "group_char", metric = "richness"
  )
  saveRDS(alpha_sig, file.path(alpha_dir, "alpha_significance.rds"))

  CairoSVG(file.path(alpha_dir, "plot.svg"),
    dpi = 300, height = 30, width = 40, unit = "cm", bg = "white"
  )
  print(phiper::plot_alpha(
    alpha_div, metric = "richness", group_col = "group_char",
    significance = alpha_sig, show_significance = TRUE
  ))
  dev.off()

  CairoSVG(file.path(alpha_dir, "significance.svg"),
    dpi = 300, height = 20, width = 30, unit = "cm", bg = "white"
  )
  print(phiper::plot_alpha_significance(alpha_sig, metric = "richness", type = "table"))
  dev.off()

  # ------------------ beta diversity ---------------------
  beta_dir <- file.path(out_dir, "beta_diversity")
  dir.create(beta_dir, recursive = TRUE, showWarnings = FALSE)

  dist_bc <- phiper::compute_distance(
    dat,
    value_col = "exist",
    method_normalization = "hellinger",
    distance = "kulczynski",
    n_threads = 10
  )
  dist_mat <- as.matrix(dist_bc)
  openxlsx::write.xlsx(dist_mat,
    file = file.path(beta_dir, "distance_matrix.xlsx"), rowNames = TRUE
  )
  n_samples <- nrow(dist_mat)

  pcoa_res <- phiper::compute_pcoa(dist_bc, neg_correction = "none",
                                   n_axes = n_samples - 1L)
  saveRDS(pcoa_res, file.path(beta_dir, "pcoa_results.rds"))

  cap_res <- phiper::compute_capscale(dist_bc, ps = dat, formula = ~group_char)
  saveRDS(cap_res, file.path(beta_dir, "capscale_results.rds"))

  permanova_res <- phiper::compute_permanova(dist_bc, ps = dat, group_col = "group_char")
  saveRDS(permanova_res, file.path(beta_dir, "permanova_results.rds"))

  disp_res <- phiper::compute_dispersion(dist_bc, ps = dat, group_col = "group_char")
  saveRDS(disp_res, file.path(beta_dir, "dispersion_results.rds"))

  tsne_res2d <- phiper::compute_tsne(
    ps = dat, dist_obj = dist_bc, dims = 2L,
    perplexity = 15L, meta_cols = "group_char", seed = SEED
  )
  openxlsx::write.xlsx(tsne_res2d,
    file = file.path(beta_dir, "tsne2d_results.xlsx"), rowNames = TRUE
  )
  CairoSVG(file.path(beta_dir, "tsne2d_plot.svg"),
    dpi = 300, height = 30, width = 30, unit = "cm", bg = "white"
  )
  print(phiper::plot_tsne(tsne_res2d, view = "2d", colour = "group_char",
                          palette = c("blue", "green")))
  dev.off()

  tsne_res3d <- phiper::compute_tsne(
    ps = dat, dist_obj = dist_bc, dims = 3L,
    perplexity = 20L, meta_cols = "group_char", seed = SEED
  )
  openxlsx::write.xlsx(tsne_res3d,
    file = file.path(beta_dir, "tsne3d_results.xlsx"), rowNames = TRUE
  )
  htmlwidgets::saveWidget(
    phiper::plot_tsne(tsne_res3d, view = "3d", colour = "group_char",
                      palette = c("blue", "green")),
    file = file.path(beta_dir, "tsne3d_plot.html"), selfcontained = FALSE
  )

  pcoa_res$sample_coords <- pcoa_res$sample_coords %>%
    dplyr::left_join(
      dat %>% dplyr::select(sample_id, group_char) %>% dplyr::distinct(),
      by = "sample_id"
    )

  CairoSVG(file.path(beta_dir, "pcoa_plot.svg"),
    dpi = 300, height = 30, width = 30, unit = "cm", bg = "white"
  )
  print(phiper::plot_pcoa(pcoa_res, axes = c(1, 2), group_col = "group_char",
                          ellipse_by = "group", show_centroids = TRUE))
  dev.off()

  # no plot_cap(): a two-level constraint yields a single CAP axis, so the
  # ordination plot has nothing to put on its second axis. The capscale object
  # is saved above; R/03-analysis.R likewise only stores it.

  CairoSVG(file.path(beta_dir, "scree_plot.svg"),
    dpi = 300, height = 30, width = 30, unit = "cm", bg = "white"
  )
  print(phiper::plot_scree(pcoa_res, n_axes = 15, type = "line"))
  dev.off()

  available_contrasts <- unique(disp_res$distances$contrast)
  pair_contrast <- paste(arm$group1, "vs", arm$group2)
  contrast_to_use <- if (pair_contrast %in% available_contrasts) {
    pair_contrast
  } else if ("<global>" %in% available_contrasts) {
    "<global>"
  } else {
    available_contrasts[1]
  }

  CairoSVG(file.path(beta_dir, "dispersion_plot.svg"),
    dpi = 300, height = 30, width = 30, unit = "cm", bg = "white"
  )
  print(phiper::plot_dispersion(disp_res, scope = "group",
                                contrast = contrast_to_use,
                                show_violin = TRUE, show_box = TRUE,
                                show_points = TRUE))
  dev.off()

  # ------------------ POP framework ----------------------
  pop_dir <- file.path(out_dir, "POP_framework")
  plots_dir <- file.path(pop_dir, "plots")
  dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)

  pep_tbl <- as_tibble(phiper::compute_pop(
    x = dat, rank_cols = "peptide_id", group_cols = "group_char",
    exist_col = "exist", paired = FALSE
  ))
  readr::write_csv(pep_tbl, file.path(pop_dir, "single_peptide.csv"))

  rank_tbl <- as_tibble(phiper::compute_pop(
    x = dat, rank_cols = TAX_RANKS, group_cols = "group_char",
    exist_col = "exist", paired = FALSE, peptide_library = peplib
  ))
  readr::write_csv(rank_tbl, file.path(pop_dir, "taxa_ranks.csv"))

  # group1/group2 are ordered by compute_pop, not by the arm definition
  group1 <- pep_tbl$group1[1]
  group2 <- pep_tbl$group2[1]

  for (rank_chr in c(TAX_RANKS, "peptide_id")) {
    out_name <- file.path(plots_dir, rank_chr)
    df_rank <- if (rank_chr == "peptide_id") {
      pep_tbl
    } else {
      rank_tbl %>% dplyr::filter(rank == rank_chr)
    }

    CairoSVG(paste0(out_name, "_static.svg"),
      dpi = 300, height = 30, width = 30, unit = "cm", bg = "white"
    )
    print(
      phiper::scatter_static(
        df = df_rank, rank = rank_chr, pair = c(group1, group2),
        xlab = group1, ylab = group2,
        point_size = 2, jitter_width_pp = 0.15, jitter_height_pp = 0.15,
        point_alpha = 0.85, font_size = 12
      ) +
        ggplot2::coord_cartesian(xlim = c(-2, 102), ylim = c(-2, 102), expand = TRUE) +
        ggplot2::theme(
          plot.margin = grid::unit(c(12, 12, 12, 12), "pt"),
          text        = ggplot2::element_text(family = "Montserrat")
        )
    )
    dev.off()

    p_inter <- phiper::scatter_interactive(
      df = df_rank, rank = rank_chr, pair = c(group1, group2),
      xlab = group1, ylab = group2, peplib = peplib,
      point_size = 10, jitter_width_pp = 0.25, jitter_height_pp = 0.25,
      point_alpha = 0.85, font_size = 12
    )
    p_inter <- plotly::layout(
      p_inter,
      autosize = TRUE,
      margin   = list(l = 70, r = 30, t = 10, b = 70),
      xaxis    = list(range = c(-2, 102), automargin = TRUE),
      yaxis    = list(range = c(-2, 102), automargin = TRUE)
    )
    htmlwidgets::saveWidget(
      p_inter, file = paste0(out_name, "_interactive.html"), selfcontained = FALSE
    )
  }

  # ------------------ DELTA framework ---------------------
  delta_dir <- file.path(out_dir, "DELTA_framework")
  dir.create(delta_dir, recursive = TRUE, showWarnings = FALSE)

  res <- run_delta(
    x               = as.data.frame(dat),
    group_col       = "group_char",
    peptide_library = peplib,
    stat_mode       = "srlr",
    paired_by       = NULL,
    B_permutations  = B_PERM,
    log             = TRUE,
    log_file        = file.path(delta_dir, "log.txt")
  )
  readr::write_csv(res, file.path(delta_dir, "delta_table.csv"))

  # ------------------ FDR, this arm as one family ---------
  used_peptides <- dat %>%
    dplyr::filter(exist > 0) %>%
    dplyr::distinct(peptide_id) %>%
    dplyr::pull(peptide_id)

  res_fdr <- arm_fdr(res, used_peptides)
  readr::write_csv(res_fdr, file.path(delta_dir, "delta_table_fdr.csv"))

  # ------------------ forestplots -------------------------
  # the non-taxonomic ranks carry a single feature each, so they are folded into
  # one pseudo-rank to get them onto the same forestplot, exactly as R/03 does
  res_plot <- res_fdr
  std_idx <- res_plot$rank %in% c("domain", "kingdom", TAX_RANKS)
  res_plot$feature[!std_idx] <- as.character(res_plot$rank[!std_idx])
  res_plot$rank <- "all"

  CairoSVG(file.path(delta_dir, "uncorrected_significant_static_forestplot.svg"),
    dpi = 300, height = 30, width = 30, unit = "cm", bg = "white"
  )
  print(phiper::forestplot(
    results_tbl = res_plot,
    rank_of_interest = "all",
    use_diverging_colors = TRUE,
    filter_significant = "p_perm",
    left_label = paste0("More in ", group1),
    right_label = paste0("More in ", group2),
    label_vjust = -0.9,
    y_pad = 0.3,
    label_x_gap_frac = -0.3,
    statistic_to_plot = "T_stand"
  )$plot)
  dev.off()

  htmlwidgets::saveWidget(
    phiper::forestplot_interactive(
      results_tbl = res_plot,
      rank_of_interest = "all",
      statistic_to_plot = "T_stand",
      use_diverging_colors = TRUE,
      filter_significant = "p_perm",
      left_label = paste0("More in ", group1),
      right_label = paste0("More in ", group2),
      arrow_length_frac = 0.35,
      label_x_gap_frac = -0.3,
      label_y_offset = -0.9
    )$plot,
    file = file.path(delta_dir, "uncorrected_significant_interactive_forestplot.html"),
    selfcontained = FALSE
  )

  # ------------------ interesting features ----------------
  res_interesting <- res_fdr %>%
    dplyr::filter(p_perm < 0.05) %>%
    dplyr::arrange(dplyr::desc(T_obs_stand))
  readr::write_csv(res_interesting,
                   file.path(delta_dir, "delta_table_interesting.csv"))

  tax_cols <- intersect(c("domain", "kingdom", TAX_RANKS), names(peplib))
  n_features <- nrow(res_interesting)

  for (i in seq_len(n_features)) {
    feature_name <- res_interesting$feature[i]
    pep_ids <- feature_peptides(feature_name, peplib, tax_cols)
    feature_data <- pep_tbl %>% dplyr::filter(feature %in% pep_ids)
    message("  plotting [", i, "/", n_features, "]: ", feature_name)
    plot_feature_all(feature_name, group1, group2, feature_data, pep_tbl, out_dir)
  }

  # pulled out of mutate() first: a column named `arm` would otherwise mask the
  # arm list itself for the columns that follow
  arm_id <- arm$id
  arm_tp <- arm$tp
  arm_vaccine <- arm$vaccine

  # written per arm so the aggregation pass can rebuild the cross-arm tables
  # from disk, without every array task holding all four arms
  readr::write_csv(
    n_tbl %>% dplyr::mutate(arm = arm_id, timepoint = arm_tp,
                            vaccine = arm_vaccine, .before = 1),
    file.path(out_dir, "sample_sizes.csv")
  )

  invisible(NULL)
}

# ------------------------------------------------------------------------------
# cross-arm aggregation, rebuilt from what is on disk
# ------------------------------------------------------------------------------
# Separate from the arm loop because arms are deployed one per SLURM task; four
# tasks each writing the shared summaries would race. Same split as
# power.sbatch / power_aggregate.sbatch. Also gives an interim read while the
# array is still running.

write_summaries <- function() {
  arm_dirs <- list.dirs(OUT_ROOT, recursive = FALSE, full.names = FALSE)
  arm_dirs <- intersect(arm_dirs, names(ARMS_ALL))

  fdr_paths <- file.path(OUT_ROOT, arm_dirs, "DELTA_framework", "delta_table_fdr.csv")
  have <- file.exists(fdr_paths)
  if (!any(have)) {
    stop("No delta_table_fdr.csv found under ", OUT_ROOT)
  }
  if (any(!have)) {
    message("Aggregating over ", sum(have), " of ", length(ARMS_ALL),
            " arms; missing: ", paste(arm_dirs[!have], collapse = ", "))
  }

  sizes <- dplyr::bind_rows(lapply(
    file.path(OUT_ROOT, arm_dirs[have], "sample_sizes.csv"),
    readr::read_csv, show_col_types = FALSE
  ))
  readr::write_csv(sizes, file.path(OUT_ROOT, "sample_sizes.csv"))

  all_fdr <- dplyr::bind_rows(lapply(which(have), function(i) {
    # unpacked before mutate(): the new `arm` column would otherwise mask the
    # arm list for the columns after it
    a <- ARMS_ALL[[arm_dirs[i]]]
    arm_id <- a$id
    arm_tp <- a$tp
    arm_vaccine <- a$vaccine
    readr::read_csv(fdr_paths[i], show_col_types = FALSE) %>%
      dplyr::mutate(arm = arm_id, timepoint = arm_tp, vaccine = arm_vaccine,
                    .before = 1)
  }))
  readr::write_csv(all_fdr, file.path(OUT_ROOT, "delta_all_arms.csv"))

  selected <- all_fdr %>% dplyr::distinct(arm, test_id, .keep_all = TRUE)

  bh_sel <- selected %>%
    dplyr::filter(!is.na(p_perm), p_perm < 0.05,
                  !is.na(p_adj_bh), p_adj_bh < BH_CUTOFF)
  readr::write_csv(bh_sel, file.path(OUT_ROOT, "BH_selection_vaccination.csv"))

  emp_sel <- selected %>%
    dplyr::filter(!is.na(p_perm), p_perm < 0.05,
                  !is.na(fdr_emp_null), fdr_emp_null < EMP_FDR_CUTOFF)
  readr::write_csv(emp_sel,
                   file.path(OUT_ROOT, "FDR_selection_vaccination_fdr_lt_0.2.csv"))

  cat("\nAggregated arms:", sum(have),
      "| BH q<", BH_CUTOFF, ":", nrow(bh_sel),
      "| locfdr<", EMP_FDR_CUTOFF, ":", nrow(emp_sel),
      "\nOutput:", OUT_ROOT, "\n")
}

# ------------------------------------------------------------------------------
# driver: one parquet read per timepoint, both vaccines run off it
# ------------------------------------------------------------------------------

# VACC_AGGREGATE=TRUE skips the arms and only rebuilds the cross-arm tables
if (toupper(Sys.getenv("VACC_AGGREGATE", "FALSE")) %in% c("TRUE", "T", "1")) {
  write_summaries()
  quit(save = "no")
}

original_plan <- setup_parallel(N_CORES, MAX_GB)
on.exit(future::plan(original_plan), add = TRUE)

message("B_permutations: ", B_PERM, " | workers: ", N_CORES)

for (tp in unique(vapply(ARMS, function(a) a$tp, character(1)))) {
  message("\n### loading ", tp, " (", TIMEPOINTS[[tp]], ") ###")
  dat_tp <- arrow::open_dataset(PARQUET) %>%
    dplyr::filter(!!rlang::sym(TIMEPOINTS[[tp]])) %>%
    dplyr::select(sample_id, subject_id, peptide_id, exist, fold_change) %>%
    dplyr::collect() %>%
    dplyr::mutate(
      sample_id = as.character(sample_id),
      exist = as.integer(exist)
    )

  for (arm in ARMS[vapply(ARMS, function(a) a$tp == tp, logical(1))]) {
    run_arm(arm, dat_tp)
  }

  rm(dat_tp)
  gc()
}

# a full local run aggregates straight away; array tasks leave it to the
# dependent aggregation job so the four of them cannot race on these files
if (identical(names(ARMS), names(ARMS_ALL))) {
  write_summaries()
} else {
  cat("\nDone. arms:", paste(names(ARMS), collapse = ", "),
      "\nRun with VACC_AGGREGATE=TRUE to rebuild the cross-arm tables.\n")
}
