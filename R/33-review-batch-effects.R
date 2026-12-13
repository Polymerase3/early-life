################################################################################
###################### REVIEW: BATCH EFFECTS ON PLATE CONTROLS #################
################################################################################
# Reviewer concern: compartment (milk vs serum) is nearly confounded with
# sequencing run, so the cross-compartment selectivity result cannot be cleanly
# separated from batch / IP efficiency. Our response rests on the anchor
# samples: the same serum sample run in quadruplicate on every IP plate.
# This script pulls those controls and mirrors the run/plate diagnostics of
# R/06-run-plate.R on them.
#
# Part 1 downloads the plate controls for the R25/R26/R27 plates; part 2
# imports the ZIGP-normalised data with phiperio; part 3 runs the diagnostics.
#
# SCOPE: anchors only - the batch-effect argument rests entirely on the anchors,
# which are the same serum sample on every plate. Richness is the only alpha
# metric reported (Shannon makes no diff for binary 0/1).
#
# Run/plate are parsed from the file name (^R<run>P<plate>_).
#
# REQUIRES phiper >= 0.4.2. This is the first script of the review generation:
# R/01-32 were written against phiper 0.2.6 and R/33 onwards against 0.4.2. The
# two are not co-installable -- 0.4.2 removed exports R/01-32 depend on, and
# added compute_alpha() and compute_pop(), which this script calls. So the
# diagnostics here mirror those of R/06-run-plate.R without being able to reuse
# it: R/06 calls phip_convert(), compute_alpha_diversity(),
# ph_prevalence_compare() and phip_use_montserrat(), none of which exist in
# 0.4.2. tools/check_scripts.R resolves each script against its own version;
# see README.md for how to keep both installed.
#
# Output:
#   data/review_batch/{counts,zigp_norm}/          - downloaded payloads
#   data/review_batch/control_manifest.csv         - run/plate per sample
#   review/batch_effects/                          - diagnostics
################################################################################

library(dplyr)
library(readr)
library(tidyr)
library(tibble)
library(ggplot2)
library(ggpubr)
library(rstatix)
library(phiper)
library(phiperio)

NOXDB_VENV   <- "~/Documents/tools/lab/phiper-db/.venv"
DATA_DIR     <- "data/review_batch"
OUT_DIR      <- "review/batch_effects"
STORAGE_ROOT <- "/lisc/data/work/ccr/mariaDB"

# plates to pull, as they appear in the sample name
PLATES <- c("R25P01", "R25P02", "R25P03", "R25P04",
            "R26P01", "R26P02", "R26P03",
            "R27P01", "R27P02", "R27P03", "R27P04")

# expected with mocks and NCs
CONTROLS_PER_PLATE <- 16L

# all 16 controls per plate are downloaded, but only the anchors are analysed.
ANALYSIS_TYPE <- "Anchor"

dir.create(file.path(DATA_DIR, "counts"),    recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(DATA_DIR, "zigp_norm"), recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# parse run / plate / control type out of a control sample name
parse_controls <- function(sample_name) {
  tibble(sample_name = sample_name) %>%
    mutate(
      run_id       = sub("^(R[0-9]+)P[0-9]+_.*$", "\\1", sample_name),
      plate_id     = sub("^R[0-9]+(P[0-9]+)_.*$", "\\1", sample_name),
      well         = as.integer(sub("^R[0-9]+P[0-9]+_([0-9]+)_.*$", "\\1", sample_name)),
      control_type = sub("^R[0-9]+P[0-9]+_[0-9]+_(Anchor|Mock|NC)_.*$", "\\1", sample_name),
      replicate    = as.integer(sub("^.*_(Anchor|Mock|NC)_([0-9]+)_.*$", "\\2", sample_name))
    )
}

# =============================================================================
# 1) download the plate controls
# =============================================================================
# The expected payload is fully determined by the plate list, so the manifest
# can be rebuilt from disk alone. Only reach for the network when something is
# actually missing - no listing, no SSH connection, no SFTP session otherwise.
local_counts <- list.files(file.path(DATA_DIR, "counts"), pattern = "\\.count\\.gz$")
local_zigp   <- list.files(file.path(DATA_DIR, "zigp_norm"), pattern = "\\.csv$")

have_all <- length(local_counts) == length(PLATES) * CONTROLS_PER_PLATE &&
  setequal(sub("\\.count\\.gz$", "", local_counts), sub("\\.csv$", "", local_zigp))

if (have_all) {
  message(sprintf("all %d control files already on disk - skipping download",
                  length(local_counts) + length(local_zigp)))
  controls <- parse_controls(sort(sub("\\.count\\.gz$", "", local_counts)))
} else {
  library(reticulate)
  use_virtualenv(NOXDB_VENV, required = TRUE)
  noxdb   <- import("noxdb")
  fetch   <- import("noxdb.fetch")
  pathlib <- import("pathlib")

  # _Transport resolves to SFTP through the SSH gateway when ~/.my.cnf defines
  # [noxdb-ssh], and to a plain file copy when running on LiSC itself.
  creds     <- fetch$`_ssh_credentials`()
  transport <- fetch$`_Transport`(creds)
  transport$`__enter__`()
  on.exit(transport$close(), add = TRUE)

  control_re <- sprintf("^(%s)_[0-9]+_(Anchor|Mock|NC)_[0-9]+_",
                        paste(PLATES, collapse = "|"))

  count_files <- unlist(transport$`_sftp`$listdir(file.path(STORAGE_ROOT, "counts")))
  samples <- sub("\\.count\\.gz$", "", count_files)
  samples <- sort(samples[grepl(control_re, samples)])

  controls <- parse_controls(samples)
  stopifnot(nrow(controls) == length(PLATES) * CONTROLS_PER_PLATE)

  transfers <- bind_rows(
    controls %>% mutate(file_type = "counts",
                        src  = file.path(STORAGE_ROOT, "counts", paste0(sample_name, ".count.gz")),
                        dest = file.path(DATA_DIR, "counts", paste0(sample_name, ".count.gz"))),
    controls %>% mutate(file_type = "zigp_norm",
                        src  = file.path(STORAGE_ROOT, "zigp", paste0(sample_name, ".csv")),
                        dest = file.path(DATA_DIR, "zigp_norm", paste0(sample_name, ".csv")))
  )

  todo <- transfers %>% filter(!file.exists(dest))
  message(sprintf("%d/%d files missing - downloading", nrow(todo), nrow(transfers)))

  for (i in seq_len(nrow(todo))) {
    transport$fetch(todo$src[i], pathlib$Path(todo$dest[i]))
    if (i %% 50L == 0L) message(sprintf("  %d/%d", i, nrow(todo)))
  }

  stopifnot(all(file.exists(transfers$dest)))
  transport$close()
}

message(sprintf("%d controls across %d plates", nrow(controls), n_distinct(controls$run_id, controls$plate_id)))
print(controls %>% count(run_id, plate_id, control_type) %>%
        pivot_wider(names_from = control_type, values_from = n, values_fill = 0L))

write_csv(controls, file.path(DATA_DIR, "control_manifest.csv"))

# =============================================================================
# 2) data import
# =============================================================================
# the ZIGP files hold only the enriched peptides, so `exist` comes from the
# expansion to the full sample x peptide grid - same construction as the main
# pipeline in R/01-data-prepare.R.
#
# only the anchors are imported
zigp_files <- list.files(file.path(DATA_DIR, "zigp_norm"), full.names = TRUE)
zigp_files <- zigp_files[grepl("_Anchor_[0-9]+_", basename(zigp_files))]

import_dir <- file.path(DATA_DIR, "zigp_norm_import")
unlink(import_dir, recursive = TRUE)
dir.create(import_dir, showWarnings = FALSE)
file.symlink(normalizePath(zigp_files),
             file.path(import_dir, basename(zigp_files)))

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

ps <- phiperio::expand_data(ps, add_exist = TRUE, exist_col = "exist")

# attach run / plate / control type
ps <- dplyr::left_join(ps, controls %>% select(-well),
                       by = c("sample_id" = "sample_name"), copy = "temp-table")

# read the library the repo already maintains
peplib <- arrow::read_parquet("data/peplib.parquet") %>% as.data.frame()

# =============================================================================
# 3) case table
# =============================================================================
cases_wide <- controls %>%
  filter(control_type == ANALYSIS_TYPE) %>%
  count(run_id, plate_id, name = "n_anchors") %>%
  arrange(run_id, plate_id)

write.csv(cases_wide, file.path(OUT_DIR, "run_plate_crosstable.csv"), row.names = FALSE)

# =============================================================================
# 4) alpha diversity
# =============================================================================
alpha_div <- phiper::compute_alpha(
  ps,
  group_cols        = c("run_id", "plate_id"),
  ranks             = "peptide_id",
  mode              = "binary",
  carry_cols        = c("run_id", "plate_id"),
  group_interaction = TRUE,
  interaction_only  = TRUE
)

alpha_tbl <- (if (is.data.frame(alpha_div)) alpha_div else alpha_div[[1]]) %>%
  filter(.data$rank == "peptide_id") %>%
  select(any_of(c("rank", "run_id", "plate_id", "richness")))

richness_dist <- alpha_tbl %>%
  summarise(
    n      = n(),
    min    = min(richness),
    median = median(richness),
    max    = max(richness)
  )
write.csv(richness_dist, file.path(OUT_DIR, "richness_distribution.csv"), row.names = FALSE)
print(richness_dist)

# -----------------------------------------------------------------------------
# 4a) marginal run analysis (most general)
# -----------------------------------------------------------------------------
# an anchor value only means something next to the study samples that shared
# its plate, so every panel draws all study samples sequenced on the same
# runs/plates as a grey background cloud and puts the anchors on top in red
STUDY_GREY <- "grey62"
ANCHOR_RED <- "#D7263D"

alpha_box <- function(df, y, xvar, fillvar, ylab, xlab, stats = NULL,
                      dodge = FALSE, bg = NULL, ylim = NULL) {
  p <- ggplot(df, aes(x = .data[[xvar]], y = .data[[y]], fill = .data[[fillvar]]))

  if (!is.null(bg)) {
    p <- p + geom_jitter(
      data = bg, inherit.aes = FALSE,
      aes(x = .data[[xvar]], y = .data[[y]], group = .data[[fillvar]]),
      colour = STUDY_GREY, alpha = 0.30, size = 1.9, shape = 16,
      position = if (dodge)
        position_jitterdodge(jitter.width = 0.18, dodge.width = 0.8)
      else position_jitter(width = 0.34, height = 0)
    )
  }

  # boxes summarise the anchors only!!!
  if (dodge) {
    p <- p +
      geom_boxplot(width = 0.6, outlier.shape = NA, alpha = 0.55, color = "black",
                   linewidth = 0.9, staplewidth = 0.4,
                   position = position_dodge(width = 0.8)) +
      # group = fillvar is required: setting `fill` to a constant drops the fill
      # mapping, and position_jitterdodge would then have nothing to dodge by,
      # collapsing every plate's anchors onto the middle of the run
      geom_jitter(aes(group = .data[[fillvar]]),
                  alpha = 0.95, size = 5, colour = "white", fill = ANCHOR_RED,
                  shape = 21, stroke = 1.1,
                  position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8))
  } else {
    p <- p +
      geom_boxplot(width = 0.6, outlier.shape = NA, alpha = 0.55, color = "black",
                   linewidth = 0.9, staplewidth = 0.4) +
      geom_violin(fill = NA, linewidth = 0.6, alpha = 1, color = "black") +
      geom_jitter(width = 0.15, alpha = 0.95, size = 5, colour = "white",
                  fill = ANCHOR_RED, shape = 21, stroke = 1.1)
  }
  if (!is.null(stats) && nrow(stats) > 0) {
    p <- p + ggpubr::stat_pvalue_manual(stats, label = "p.adj.signif",
                                        hide.ns = FALSE, tip.length = 0.01, size = 18)
  }
  p +
    phiper::scale_fill_phip() +
    coord_cartesian(ylim = ylim) +
    labs(x = xlab, y = ylab, fill = fillvar) +
    phiper::theme_phip() +
    theme(text = element_text(size = 60), legend.key.size = grid::unit(1.2, "cm"))
}

# two panels per metric: marginal by run, and by run * plate;
# all pairwise testing is Holm-adjusted Wilcoxon
metric_report <- function(df, metric, slug, ylab, bg = NULL) {
  # With a background cloud the anchor-derived bracket positions from
  # add_xy_position sit inside it, so brackets are restacked above the visible
  # window. The window itself is clipped at the 99th percentile of the study
  # samples: richness has a single 14.6k outlier that would otherwise squash
  # every box into the bottom of the panel!!!
  #
  # Returns the restacked stats plus the y window they imply, so the panel is
  # sized to whatever bracket stack it actually carries (3 for runs, 6 per run
  # for plates) instead of a fixed headroom that over- or under-shoots.
  restack <- function(st, by_run = FALSE) {
    if (is.null(bg) || nrow(st) == 0) return(list(stats = st, ylim = NULL))
    hi <- max(stats::quantile(bg[[metric]], 0.99), max(df[[metric]]))
    lo <- min(min(bg[[metric]]), min(df[[metric]]))
    r  <- if (by_run) stats::ave(st$y.position, st$run_id, FUN = rank) else rank(st$y.position)
    st$y.position <- hi * (1.03 + 0.055 * (r - 1))
    list(stats = st, ylim = c(lo, max(st$y.position) * 1.05))
  }

  st_run <- df %>%
    rstatix::pairwise_wilcox_test(stats::as.formula(paste(metric, "~ run_id")),
                                  p.adjust.method = "holm", exact = FALSE) %>%
    rstatix::add_significance("p.adj") %>%
    rstatix::add_xy_position(x = "run_id")

  rs_run <- restack(st_run)
  p_run <- alpha_box(df, metric, "run_id", "run_id",
                     ylab = ylab, xlab = "Run", stats = rs_run$stats,
                     bg = bg, ylim = rs_run$ylim)
  ggsave(
    filename = file.path(OUT_DIR, sprintf("%s_%s_by_run.png", slug, metric)),
    plot = p_run,
    width = 10, height = 10, dpi = 300, bg = "white"
  )
  write.csv(st_run %>% select(-any_of(c("xmin", "xmax", "y.position", "groups"))),
            file.path(OUT_DIR, sprintf("%s_%s_by_run_stats.csv", slug, metric)),
            row.names = FALSE)

  st_plate <- df %>%
    group_by(run_id) %>%
    rstatix::pairwise_wilcox_test(stats::as.formula(paste(metric, "~ plate_id")),
                                  p.adjust.method = "holm", exact = FALSE) %>%
    rstatix::add_significance("p.adj") %>%
    rstatix::add_xy_position(x = "run_id", group = "plate_id", dodge = 0.8)

  rs_plate <- restack(st_plate, by_run = TRUE)
  p_plate <- alpha_box(df, metric, "run_id", "plate_id",
                       ylab = ylab, xlab = "Run", stats = rs_plate$stats,
                       dodge = TRUE, bg = bg, ylim = rs_plate$ylim)
  ggsave(
    filename = file.path(OUT_DIR, sprintf("%s_%s_by_run_plate.png", slug, metric)),
    plot = p_plate,
    width = 10, height = 10, dpi = 300, bg = "white"
  )
  write.csv(st_plate %>% select(-any_of(c("xmin", "xmax", "y.position", "groups"))),
            file.path(OUT_DIR, sprintf("%s_%s_by_run_plate_stats.csv", slug, metric)),
            row.names = FALSE)

  # returned for the Extended Data Fig. 3 export at the end of section 5
  invisible(list(run = p_run, plate = p_plate))
}

# -----------------------------------------------------------------------------
# 4b) study samples sharing the same plates, for the background layer
# -----------------------------------------------------------------------------
# The study parquet covers exactly the eleven plates the anchors sit on, so the
# same richness definition (peptides with exist = 1) gives a directly
# comparable per-sample value. Drawn grey behind the anchors: richness from all
# samples, just like on the plot from Lovro that Thomas sent to me
study_con <- DBI::dbConnect(duckdb::duckdb())
study_rich <- DBI::dbGetQuery(study_con, "
  SELECT sample_id,
         ANY_VALUE(run_id)           AS run_id,
         ANY_VALUE(plate_id)         AS plate_id,
         SUM(CAST(exist AS INTEGER)) AS richness
  FROM read_parquet('data/phiper_validated_babies_full.parquet')
  GROUP BY sample_id")
DBI::dbDisconnect(study_con, shutdown = TRUE)

# the anchors carry the batch-effect argument: the same serum sample on every
# plate, so any variation here is technical by construction!!!
rich_plots <- metric_report(
  df     = alpha_tbl,
  metric = "richness",
  slug   = tolower(ANALYSIS_TYPE),
  ylab   = "Richness",
  bg     = study_rich
)

# -----------------------------------------------------------------------------
# 4c) richness summary table (median)
# -----------------------------------------------------------------------------
richness_wide <- alpha_tbl %>%
  group_by(run_id, plate_id) %>%
  summarise(med_richness = round(median(richness, na.rm = TRUE), 1),
            .groups = "drop") %>%
  arrange(run_id, plate_id)

write.csv(richness_wide, file.path(OUT_DIR, "richness_median_crosstable.csv"),
          row.names = FALSE)

# =============================================================================
# 5) sequencing depth (anchors only)
# =============================================================================
# addresses the reviewers request to confirm sequencing depth is comparable
# across plates.
anchor_names <- controls %>% filter(control_type == ANALYSIS_TYPE) %>% pull(sample_name)

depth_con <- DBI::dbConnect(duckdb::duckdb())
depth_total <- DBI::dbGetQuery(depth_con, sprintf("
  SELECT regexp_extract(filename, '([^/]+)\\.count\\.gz$', 1) AS sample_name,
         SUM(count) AS depth_total
  FROM read_csv_auto('%s/counts/*.count.gz', HEADER=TRUE, filename=TRUE)
  GROUP BY 1", DATA_DIR)) %>%
  filter(sample_name %in% anchor_names)
DBI::dbDisconnect(depth_con, shutdown = TRUE)

depth_tbl <- parse_controls(anchor_names) %>%
  left_join(depth_total, by = "sample_name")

stopifnot(nrow(depth_tbl) == length(anchor_names), !anyNA(depth_tbl$depth_total))

write_csv(depth_tbl, file.path(OUT_DIR, "anchor_depth.csv"))

# depth of every study sample on the same plates, for the background layer
# same definition as the anchors above - counts summed over the w hole library
study_depth <- read_csv(file.path(DATA_DIR, "study_depth.csv"), show_col_types = FALSE) %>%
  mutate(run_id   = sub("^(R[0-9]+)P[0-9]+_.*$", "\\1", sample_id),
         plate_id = sub("^R[0-9]+(P[0-9]+)_.*$", "\\1", sample_id))

depth_plots <- metric_report(depth_tbl, "depth_total", "anchor", "Sequencing depth (reads)",
                             bg = study_depth)

depth_summary <- depth_tbl %>%
  group_by(run_id, plate_id) %>%
  summarise(
    n         = n(),
    med_depth = median(depth_total),
    .groups = "drop"
  ) %>%
  arrange(run_id, plate_id)
write.csv(depth_summary, file.path(OUT_DIR, "anchor_depth_crosstable.csv"), row.names = FALSE)
print(depth_summary)

# Extended Data Fig. 3f-g at final print size (Nature: Arial 5-7 pt, strokes
# 0.25-1 pt): anchor richness by run and anchor depth by run * plate, the two
# panels above with layer sizes and theme scaled down. Same helper as R/06.
ED_DIR <- "review_round2/final_artwork/extended_data/panels"
dir.create(ED_DIR, recursive = TRUE, showWarnings = FALSE)
showtext::showtext_auto(FALSE)

ed_restyle <- function(p, point_k = 0.2, bracket_k = 2.2) {
  ylim <- p$coordinates$limits$y
  for (l in p$layers) {
    g <- class(l$geom)[1]
    if (g == "GeomPoint") {
      l$aes_params$size   <- (l$aes_params$size %||% 1.5) * point_k
      l$aes_params$stroke <- if (is.null(l$aes_params$stroke)) 0 else 0.25
    }
    if (g == "GeomBoxplot") {
      l$aes_params$linewidth <- 0.22
      if (!is.null(l$geom_params$outlier.size)) l$geom_params$outlier.size <- 0.3
    }
    if (g == "GeomViolin") l$aes_params$linewidth <- 0.3
    if (g == "GeomBracket") { # ggpubr keeps both sizes in aes_params
      l$aes_params$label.size <- 6 / .pt
      l$aes_params$size       <- 0.25
      # stacks were spaced for the 18-size labels; at 6 pt a label would sit on
      # the next bracket, so each stack is spread from its lowest bracket up
      key <- intersect(c("big_group", "timepoint_label", "run_id"), names(l$data))
      # and the widest bracket goes on top, so no label sits under the end of
      # a shorter bracket above it (panel f: "ns" under the R26-R27 tip)
      l$data <- l$data %>%
        dplyr::group_by(dplyr::across(dplyr::all_of(key))) %>%
        dplyr::mutate(
          y.position = sort(.data$y.position)[rank(.data$xmax - .data$xmin, ties.method = "first")],
          y.position = min(.data$y.position) +
            (.data$y.position - min(.data$y.position)) * bracket_k
        ) %>%
        dplyr::ungroup()
      if (!is.null(ylim)) ylim[2] <- max(ylim[2], max(l$data$y.position) * 1.05)
    }
  }
  if (!is.null(ylim)) p$coordinates$limits$y <- ylim
  # key titles: column names are not words a reader should have to decode
  fill_lab <- p$labels$fill
  if (!is.null(fill_lab) && fill_lab %in% c("run_id", "plate_id")) {
    p <- p + labs(fill = c(run_id = "Run", plate_id = "Plate")[[fill_lab]])
  }
  p + phiper::theme_phip(base_size = 6, base_family = "Arial") +
    theme(
      axis.text        = element_text(size = 6, colour = "black"),
      axis.title       = element_text(size = 7, face = "bold"),
      legend.text      = element_text(size = 6),
      legend.title     = element_text(size = 6, face = "italic"),
      legend.key.size  = grid::unit(2.5, "mm"),
      legend.margin    = margin(0, 0, 0, 0),
      axis.line        = element_line(colour = "black", linewidth = 0.25),
      axis.ticks       = element_line(colour = "black", linewidth = 0.25),
      plot.margin      = margin(1.5, 1.5, 1.5, 1.5, "mm")
    )
}

ggsave(file.path(ED_DIR, "ED3f.svg"), ed_restyle(rich_plots$run),
       width = 89, height = 44, units = "mm", bg = "white", device = svglite::svglite)
ggsave(file.path(ED_DIR, "ED3g.svg"), ed_restyle(depth_plots$plate),
       width = 89, height = 71.5, units = "mm", bg = "white", device = svglite::svglite)

# ---- Source Data (Nature Medicine): ED Fig 3f-g -----------------------------
# anchors (red) and study samples of the same plates (grey background); the
# brackets are the same Holm-adjusted Wilcoxon tests metric_report() draws
sd_dir <- "review_round2/source_data/panels"
dir.create(sd_dir, recursive = TRUE, showWarnings = FALSE)
sd_rp <- function(d, v, nm) {
  out <- d %>% transmute(run = run_id, plate = plate_id, value = .data[[v]]) %>% arrange(run, plate, value)
  names(out)[3] <- nm
  out
}
sd_st <- function(st) as.data.frame(st)[, intersect(c("run_id", "group1", "group2", "n1", "n2", "p", "p.adj", "p.adj.signif"), names(st))]
write.csv(sd_rp(alpha_tbl, "richness", "n_bound_peptides"), file.path(sd_dir, "ED3f_anchors.csv"), row.names = FALSE)
write.csv(sd_rp(study_rich, "richness", "n_bound_peptides"), file.path(sd_dir, "ED3f_study_samples.csv"), row.names = FALSE)
write.csv(sd_st(rstatix::pairwise_wilcox_test(alpha_tbl, richness ~ run_id, p.adjust.method = "holm", exact = FALSE) %>%
                  rstatix::add_significance("p.adj")), file.path(sd_dir, "ED3f_stats.csv"), row.names = FALSE)
write.csv(sd_rp(depth_tbl, "depth_total", "sequencing_depth_reads"), file.path(sd_dir, "ED3g_anchors.csv"), row.names = FALSE)
write.csv(sd_rp(study_depth, "depth_total", "sequencing_depth_reads"), file.path(sd_dir, "ED3g_study_samples.csv"), row.names = FALSE)
write.csv(sd_st(depth_tbl %>% group_by(run_id) %>%
                  rstatix::pairwise_wilcox_test(depth_total ~ plate_id, p.adjust.method = "holm", exact = FALSE) %>%
                  rstatix::add_significance("p.adj")), file.path(sd_dir, "ED3g_stats.csv"), row.names = FALSE)

# =============================================================================
# 6) POP run comparisons (anchors only)
# =============================================================================
# just to generate the scatters
pop_dir <- file.path(OUT_DIR, "POP_run_compare")
dir.create(pop_dir, recursive = TRUE, showWarnings = FALSE)

run_pairs <- list(c("R25", "R26"), c("R25", "R27"), c("R26", "R27"))

for (pair in run_pairs) {
  pair_label <- paste(pair, collapse = "_vs_")

  ps_pair <- dplyr::filter(ps, run_id %in% pair)

  pop_tbl <- phiper::compute_pop(
    ps_pair,
    rank_cols  = "peptide_id",
    group_cols = "run_id",
    exist_col  = "exist"
  ) %>%
    as_tibble()

  write_csv(pop_tbl, file.path(pop_dir, paste0(pair_label, "_pop.csv")))

  p_static <- phiper::scatter_static(
    df    = pop_tbl,
    rank  = "peptide_id",
    xlab  = pop_tbl$group1[1],
    ylab  = pop_tbl$group2[1],
    point_size = 3,
    jitter_width_pp = 0.15,
    jitter_height_pp = 0.15,
    point_alpha = 0.85,
    font_size = 23
  ) +
    ggplot2::coord_cartesian(xlim = c(-2, 102), ylim = c(-2, 102), expand = TRUE) +
    phiper::theme_phip() +
    ggplot2::theme(
      plot.margin     = grid::unit(c(12, 12, 12, 12), "pt"),
      text            = ggplot2::element_text(size = 23),
      legend.key.size = grid::unit(1.2, "cm")
    )

  ggsave(
    filename = file.path(pop_dir, paste0(pair_label, "_static.svg")),
    plot = p_static, dpi = 300, height = 30, width = 30, units = "cm", bg = "white"
  )

  p_inter <- phiper::scatter_interactive(
    df    = pop_tbl,
    rank  = "peptide_id",
    xlab  = pop_tbl$group1[1],
    ylab  = pop_tbl$group2[1],
    peplib = peplib,
    point_size = 10,
    jitter_width_pp = 0.25,
    jitter_height_pp = 0.25,
    point_alpha = 0.85,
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
    file = file.path(pop_dir, paste0(pair_label, "_interactive.html")),
    selfcontained = TRUE
  )

  rm(ps_pair, pop_tbl, p_static, p_inter)
  gc()
}

message("done -> ", OUT_DIR)
