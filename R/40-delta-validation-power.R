#!/usr/bin/env Rscript
################################################################################
############### REVIEW: DELTA VALIDATION - POWER, DELTA AGAINST GSEA ###########
################################################################################
# adapted from anchors_DELTA_calibration/R/power-simulation.R. The simulation
# itself is unchanged: subjects are drawn independently per peptide from the
# per-peptide prevalences prop1 / prop2 of a real POP comparison (the effect
# templates built by R/38), over a grid of subjects per group and annotation
# sizes.
#
# THE ONE STRUCTURAL DIFFERENCE BETWEEN THE TWO METHODS' INPUTS
# DELTA aggregates within an annotation, so a dataset containing only the
# target annotation's peptides is a complete input for it - that is what the
# template simulated, and it is what DELTA is given here, unchanged. GSEA
# cannot work that way: its enrichment score measures where a set sits inside a
# ranked list of everything else, and if the set is the whole list the score is
# degenerate. The GSEA arm therefore receives the identical target-peptide
# draws plus a null background padded out to N_UNIVERSE peptides, drawn from
# the empirical prevalence spectrum of the anchors with prop1 == prop2 so it
# carries no signal. Both methods see exactly the same effect; only GSEA sees
# the background it structurally requires.
#
# And actually this is a best-case scenario for GSEA when i think about it. Here
# it gets background from a set of anchors, where no real differences between the
# peptides should be present. In a real-data scenario, there will be some signal
# present, for sure. So GSEA ranking method will compete against other signals,
# which will probably make power even smaller!
#
# DELTA runs on phiper 0.2.6 inside the container that produced the reported
# results, GSEA keeps its first-round output: it does not touch phiper and the
# seeds reproduce the same data. See review_round2/DELTA_validation/slurm/DEPLOY.md
#
# output: review_round2/DELTA_validation/power/
################################################################################

suppressPackageStartupMessages({
  library(phiper)
  library(dplyr)
  library(purrr)
  library(readr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(scales)
  library(Matrix)
})

source("R/37-delta-validation-common.R")

set.seed(749321)

# -- 0. Configuration ---------------------------------------------------------
N_CORES        <- 30
MAX_GB         <- 40
N_SIM          <- 300L
LOG            <- FALSE
RUN_SIMULATION <- TRUE
AGGREGATE      <- TRUE
METHODS        <- c("DELTA", "GSEA")

ALPHA      <- 0.05
N_UNIVERSE <- 20000L   # ranked-list length seen by GSEA (target + background)
                       # in the final simulations on LiSC I did ~9k

DATA_DIR     <- "data/review_validation"
TEMPLATE_DIR <- "review/DELTA_validation/effect_templates/processed"
OUT_DIR      <- "review_round2/DELTA_validation/power"
RAW_DIR      <- file.path(OUT_DIR, "raw")

# subjects per group: 15-400 is the template's grid; 5 and 10 are added for the
# small-sample question (happens rarely in practice)
n_subjects_grid <- c(5, 10, 15, 30, 60, 100, 200, 400)

# peptide subsample sizes - capped at the actual template size below
n_peptides_grid <- c(5, 15, 50, 100, 250, 500, 1000, 2500)

# which rows of the grid this process runs, so a SLURM array can take one cell
# per task. Unlike R/39 there is no seeding subtlety here: seed_base is built
# from match() on the template name and the two grid values, never from the row
# index, so subsetting the grid cannot shift a seed
CELL      <- NA_integer_   # NA -> every cell (or the CELL_FROM/CELL_TO range)
CELL_FROM <- NA_integer_
CELL_TO   <- NA_integer_

args <- commandArgs(trailingOnly = TRUE)
for (arg in args) {
  if (!grepl("=", arg)) next
  parts <- strsplit(arg, "=")[[1]]
  key <- parts[1]; value <- parts[2]
  if (key == "N_CORES") {
    v <- suppressWarnings(as.integer(value)); if (!is.na(v)) N_CORES <- v
  } else if (key == "MAX_GB") {
    v <- suppressWarnings(as.numeric(value)); if (!is.na(v)) MAX_GB <- v
  } else if (key == "N_SIM") {
    v <- suppressWarnings(as.integer(value)); if (!is.na(v)) N_SIM <- v
  } else if (key == "N_UNIVERSE") {
    v <- suppressWarnings(as.integer(value)); if (!is.na(v)) N_UNIVERSE <- v
  } else if (key == "LOG") {
    LOG <- tolower(value) %in% c("true", "t", "1")
  } else if (key == "RUN_SIMULATION") {
    RUN_SIMULATION <- tolower(value) %in% c("true", "t", "1")
  } else if (key == "AGGREGATE") {
    AGGREGATE <- tolower(value) %in% c("true", "t", "1")
  } else if (key == "METHODS") {
    METHODS <- strsplit(value, ",")[[1]]
  } else if (key == "CELL") {
    v <- suppressWarnings(as.integer(value)); if (!is.na(v)) CELL <- v
  } else if (key == "CELL_FROM") {
    v <- suppressWarnings(as.integer(value)); if (!is.na(v)) CELL_FROM <- v
  } else if (key == "CELL_TO") {
    v <- suppressWarnings(as.integer(value)); if (!is.na(v)) CELL_TO <- v
  }
}

dir.create(RAW_DIR, recursive = TRUE, showWarnings = FALSE)

cat(sprintf("Config: N_SIM=%d  B_DELTA=%d  B_GSEA=%d  N_CORES=%d  ALPHA=%.2f  N_UNIVERSE=%d\n",
            N_SIM, STUDY_B_PERMUTATIONS, GSEA_B_PERMUTATIONS, N_CORES, ALPHA, N_UNIVERSE)) #logs

# -- 1. effect templates ------------------------------------------------------
template_files <- sort(list.files(TEMPLATE_DIR, pattern = "^effect_.*\\.csv$", full.names = TRUE))
stopifnot("no effect templates - run R/38 first" = length(template_files) > 0)
templates <- map(template_files, ~ read_csv(.x, show_col_types = FALSE))
names(templates) <- tools::file_path_sans_ext(basename(template_files))

cat(sprintf("Loaded %d effect templates: %s\n", length(templates),
            paste(names(templates), sprintf("(%d pep)", map_int(templates, nrow)), collapse = ", ")))

# -- 2. background prevalence spectrum ----------------------------------------
# the GSEA background has to look like real data or the ranked list it produces
# is not comparable to a real one; prevalences are drawn from the anchors, the
# same source as the null in R/39
exist_mat <- readRDS(file.path(DATA_DIR, "anchors_exist.rds"))
prev_pool <- as.numeric(Matrix::colMeans(exist_mat))
prev_pool <- prev_pool[prev_pool > 0]
rm(exist_mat); gc()

cat(sprintf("Background prevalence pool: %d peptides, median %.4f, IQR %.4f-%.4f\n",
            length(prev_pool), median(prev_pool),
            quantile(prev_pool, 0.25), quantile(prev_pool, 0.75)))

# -- 3. simulate one dataset --------------------------------------------------
# draws are made in the templates order - loop over subjects, one rbinom call
# per subject across the peptide vector - so a given seed reproduces exactly the
# dataset power-simulation.R from old project would have produced. Only the assembly differs:
# a matrix instead of a list of one-row lists, which the GSEA arm needs anyway
simulate_one <- function(template_df, n_per_group, n_peptides, seed) {
  set.seed(seed)

  n_pep_actual <- min(n_peptides, nrow(template_df))
  tmpl <- if (n_pep_actual < nrow(template_df)) {
    template_df[sample.int(nrow(template_df), n_pep_actual), ]
  } else {
    template_df
  }

  pep_ids <- tmpl$peptide_id
  p1_vec  <- tmpl$prop1
  p2_vec  <- tmpl$prop2

  n_total     <- 2L * n_per_group
  subject_ids <- paste0("subj_", seq_len(n_total))
  groups      <- rep(c("A", "B"), each = n_per_group)

  hits <- matrix(0L, nrow = n_total, ncol = n_pep_actual,
                 dimnames = list(subject_ids, pep_ids))
  for (s in seq_len(n_total)) {
    probs <- if (groups[s] == "A") p1_vec else p2_vec
    hits[s, ] <- rbinom(n_pep_actual, size = 1L, prob = probs)
  }

  list(hits = hits, groups = groups, subject_ids = subject_ids, tmpl = tmpl)
}

# long-format target data, the shape compute_delta consumes
as_delta_input <- function(sim) {
  n_s <- nrow(sim$hits); n_p <- ncol(sim$hits)
  data.frame(
    sample_id  = rep(rownames(sim$hits), times = n_p),
    subject_id = rep(rownames(sim$hits), times = n_p),
    peptide_id = rep(colnames(sim$hits), each  = n_s),
    group_sim  = rep(sim$groups, times = n_p),
    exist      = as.integer(sim$hits),
    stringsAsFactors = FALSE
  )
}

#' Target hits padded with a signal-free background, the shape GSEA needs
as_gsea_input <- function(sim, n_universe, prev_pool) {
  n_total <- nrow(sim$hits)
  n_tgt   <- ncol(sim$hits)
  n_bg    <- max(0L, n_universe - n_tgt)

  # The result is stored as double; makes gsea somehow faster
  if (n_bg == 0L) {
    out <- sim$hits
    storage.mode(out) <- "double"
    return(out)
  }

  bg_prev <- sample(prev_pool, n_bg, replace = TRUE)
  bg <- matrix(rbinom(n_total * n_bg, size = 1L, prob = rep(bg_prev, each = n_total)),
               nrow = n_total, ncol = n_bg,
               dimnames = list(rownames(sim$hits), paste0("bg_", seq_len(n_bg))))

  out <- cbind(sim$hits, bg)
  storage.mode(out) <- "double"
  out
}

# -- 4. one simulation, one method --------------------------------------------
run_one_delta <- function(sim) {
  df <- as_delta_input(sim)

  rank_val    <- sim$tmpl$rank[1]
  feature_val <- sim$tmpl$feature[1]

  # minimal library so compute_delta can map peptides onto the annotation
  sim_peplib <- data.frame(peptide_id = colnames(sim$hits), stringsAsFactors = FALSE)
  sim_peplib[[rank_val]] <- feature_val

  res <- tryCatch(
    run_delta(
      x               = df,
      group_col       = "group_sim",
      peptide_library = sim_peplib,
      rank_cols       = rank_val,
      log             = LOG
    ),
    error = function(e) NULL
  )
  if (is.null(res)) return(NULL)
  res$method <- "DELTA"
  res
}

run_one_gsea <- function(sim, n_universe, prev_pool) {
  mat <- as_gsea_input(sim, n_universe, prev_pool)

  rank_val    <- sim$tmpl$rank[1]
  feature_val <- sim$tmpl$feature[1]
  set_id      <- paste(rank_val, feature_val, sep = "||")

  gene_sets <- list(
    sets = setNames(list(seq_len(ncol(sim$hits))), set_id),
    meta = data.frame(set_id = set_id, rank = rank_val, feature = feature_val,
                      size = ncol(sim$hits), stringsAsFactors = FALSE)
  )

  res <- tryCatch(
    run_gsea(mat = mat, group = sim$groups, gene_sets = gene_sets),
    error = function(e) NULL
  )
  if (is.null(res) || nrow(res) == 0) return(NULL)
  res$method <- "GSEA"
  res
}

# -- 5. simulation grid -------------------------------------------------------
grid <- expand.grid(
  template    = names(templates),
  n_per_group = n_subjects_grid,
  n_peptides  = n_peptides_grid,
  method      = METHODS,
  stringsAsFactors = FALSE
)

grid$template_size <- map_int(templates[grid$template], nrow)
grid <- grid %>% filter(n_peptides <= template_size) %>% select(-template_size)

cat(sprintf("Grid: %d combinations x %d sims = %d runs\n",
            nrow(grid), N_SIM, nrow(grid) * N_SIM))

# written out so an array task index can be mapped back to a configuration when
# something fails
write_csv(tibble::rowid_to_column(as_tibble(grid), "cell"),
          file.path(OUT_DIR, "grid.csv"))

cells_to_run <- if (!is.na(CELL)) {
  CELL
} else if (!is.na(CELL_FROM) || !is.na(CELL_TO)) {
  seq.int(if (is.na(CELL_FROM)) 1L else CELL_FROM,
          if (is.na(CELL_TO)) nrow(grid) else CELL_TO)
} else {
  seq_len(nrow(grid))
}
if (any(cells_to_run < 1L | cells_to_run > nrow(grid))) {
  stop(sprintf("cell selection outside the grid (1-%d)", nrow(grid)))
}
if (length(cells_to_run) < nrow(grid)) {
  cat(sprintf("This process runs %d of %d cells: %s\n",
              length(cells_to_run), nrow(grid),
              paste(range(cells_to_run), collapse = "-")))
}

# -- 6. simulation loop -------------------------------------------------------
if (RUN_SIMULATION) {
  if ("DELTA" %in% METHODS) {
    stopifnot("DELTA must run on the phiper version behind the reported results" =
                as.character(packageVersion("phiper")) == "0.2.6")
  }

  original_plan <- setup_parallel(N_CORES, MAX_GB)
  on.exit(future::plan(original_plan), add = TRUE)

  for (g in cells_to_run) {
    cfg <- grid[g, ]
    out_csv <- file.path(RAW_DIR, sprintf("power_%s_n%d_p%d_%s.csv",
                                          cfg$template, cfg$n_per_group,
                                          cfg$n_peptides, cfg$method))
    if (file.exists(out_csv)) {
      cat(sprintf("  [%d/%d] %s - exists, skipping\n", g, nrow(grid), basename(out_csv)))
      next
    }

    cat(sprintf("  [%d/%d] %s | n=%d | pep=%d | %s  (%d sims)\n",
                g, nrow(grid), cfg$template, cfg$n_per_group, cfg$n_peptides,
                cfg$method, N_SIM))

    tmpl_df <- templates[[cfg$template]]

    # the seed depends on the configuration but not on the method, so DELTA and
    # GSEA are scored on bit-identical target data
    seed_base <- 749321L +
      match(cfg$template, names(templates)) * 1000000L +
      match(cfg$n_per_group, n_subjects_grid) * 10000L +
      match(cfg$n_peptides, n_peptides_grid) * 100L

    results_list <- furrr::future_map(seq_len(N_SIM), function(sim_i) {
      sim <- simulate_one(tmpl_df, cfg$n_per_group, cfg$n_peptides, seed_base + sim_i)
      out <- if (cfg$method == "DELTA") {
        run_one_delta(sim)
      } else {
        run_one_gsea(sim, N_UNIVERSE, prev_pool)
      }
      if (!is.null(out)) out$sim_id <- sim_i
      out
    }, .options = furrr::furrr_options(seed = NULL))

    results_df <- bind_rows(results_list)

    if (nrow(results_df) > 0) {
      results_df$template       <- cfg$template
      results_df$n_per_group    <- cfg$n_per_group
      results_df$n_peptides_cfg <- cfg$n_peptides
      write_csv(results_df, out_csv)
    }
  }

  cat("\n Power simulation complete.\n")
  future::plan(original_plan)
}

# ==============================================================================
# -- 7. Collect and summarise -------------------------------------------------
# ==============================================================================

if (!AGGREGATE) {
  cat("\nAGGREGATE=FALSE - raw output written, collection left to the aggregate job.\n")
  quit(save = "no", status = 0L)
}

csv_files <- list.files(RAW_DIR, pattern = "^power_.*\\.csv$", full.names = TRUE)
stopifnot("no result CSVs - run the simulation first" = length(csv_files) > 0)

power_all <- map_dfr(csv_files, function(f) {
  suppressMessages(read_csv(f, show_col_types = FALSE)) %>%
    select(any_of(c("method", "template", "n_per_group", "n_peptides_cfg",
                    "sim_id", "p_perm", "rank", "feature")))
})
cat(sprintf("Collected %d rows from %d files\n", nrow(power_all), length(csv_files)))

power_summary <- power_all %>%
  filter(!is.na(p_perm)) %>%
  group_by(method, template, n_per_group, n_peptides_cfg) %>%
  summarise(
    n_sims   = n(),
    n_reject = sum(p_perm <= ALPHA),
    power    = mean(p_perm <= ALPHA),
    power_se = sqrt(power * (1 - power) / n_sims),
    power_lo = pmax(0, power - 1.96 * power_se),
    power_hi = pmin(1, power + 1.96 * power_se),
    .groups  = "drop"
  )

write_csv(power_summary, file.path(OUT_DIR, "power_summary.csv"))

# -- template-level effect summaries ------------------------------------------
template_effects <- map_dfr(names(templates), function(tn) {
  tmpl <- templates[[tn]]
  tibble(
    template         = tn,
    n_peptides_total = nrow(tmpl),
    rank             = tmpl$rank[1],
    feature          = tmpl$feature[1],
    mean_delta       = mean(tmpl$prop2 - tmpl$prop1),
    median_delta     = median(tmpl$prop2 - tmpl$prop1),
    max_abs_delta    = max(abs(tmpl$prop2 - tmpl$prop1)),
    mean_prop1       = mean(tmpl$prop1),
    mean_prop2       = mean(tmpl$prop2),
    frac_diff_sign   = mean(sign(tmpl$prop2 - tmpl$prop1) != 0)
  )
})
write_csv(template_effects, file.path(OUT_DIR, "template_effects.csv"))

power_summary <- power_summary %>%
  left_join(template_effects %>% select(template, feature, n_peptides_total, mean_delta),
            by = "template") %>%
  mutate(template_label = sprintf("%s\n(%s, %d pep, mean d=%.3f)",
                                  template, feature, n_peptides_total, mean_delta))

# -- head-to-head: power difference at matched configurations -----------------
power_wide <- power_summary %>%
  select(template, template_label, n_per_group, n_peptides_cfg, method, power) %>%
  pivot_wider(names_from = method, values_from = power)

if (all(c("DELTA", "GSEA") %in% names(power_wide))) {
  power_wide <- power_wide %>% mutate(power_diff = DELTA - GSEA)
  write_csv(power_wide, file.path(OUT_DIR, "power_delta_vs_gsea.csv"))
}

# -- minimum n for 80% power --------------------------------------------------
n80_summary <- power_summary %>%
  group_by(method, template, template_label, n_peptides_cfg) %>%
  summarise(
    n_for_80  = { idx <- which(power >= 0.80); if (length(idx)) min(n_per_group[idx]) else NA_real_ },
    max_power = max(power),
    .groups   = "drop"
  )
write_csv(n80_summary, file.path(OUT_DIR, "n_for_80pct_power.csv"))

# ==============================================================================
# -- 8. Figures ---------------------------------------------------------------
# ==============================================================================

theme_set(theme_bw(base_size = 11))
method_cols <- c(DELTA = "#2C6FA6", GSEA = "#C0504D")

sv <- function(name, plot, w, h) {
  ggsave(file.path(OUT_DIR, name), plot, width = w, height = h, dpi = 150, bg = "white")
}

# (a) effect templates: what is actually being detected
effect_plot_df <- map_dfr(names(templates), function(tn) {
  t <- templates[[tn]]; t$template <- tn; t$delta <- t$prop2 - t$prop1; t
}) %>%
  mutate(template_label = sprintf("%s (%s)", template, feature))

p_effect <- ggplot(effect_plot_df, aes(x = prop1, y = prop2, colour = delta)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(size = 1.2, alpha = 0.7) +
  scale_colour_gradient2(low = "blue", mid = "grey80", high = "red", midpoint = 0,
                         name = "prop2 - prop1") +
  facet_wrap(~ template_label) +
  coord_equal() +
  labs(title = "Effect templates: peptide-level prevalence",
       x = "prevalence in group 1", y = "prevalence in group 2") +
  theme(legend.position = "bottom")
sv("effect_scatterplots.png", p_effect, 14, 10)

# (b) power against sample size, both methods, all peptides
power_main <- power_summary %>%
  group_by(method, template) %>%
  filter(n_peptides_cfg == max(n_peptides_cfg)) %>%
  ungroup()

p_power_n <- ggplot(power_main, aes(x = n_per_group, y = power, colour = method)) +
  geom_hline(yintercept = 0.80, linetype = "dashed", colour = "grey40") +
  geom_hline(yintercept = ALPHA, linetype = "dotted", colour = "red", alpha = 0.5) +
  geom_errorbar(aes(ymin = power_lo, ymax = power_hi), width = 0, alpha = 0.5) +
  geom_line(linewidth = 0.8) + geom_point(size = 2) +
  facet_wrap(~ template_label) +
  scale_x_log10(breaks = n_subjects_grid) +
  scale_y_continuous(limits = c(0, 1), labels = percent) +
  scale_colour_manual(values = method_cols) +
  labs(title = "Power against subjects per group (full annotation)",
       subtitle = sprintf("alpha = %.2f, %d simulations per point", ALPHA, N_SIM),
       x = "subjects per group", y = "power") +
  theme(legend.position = "bottom")
sv("power_vs_n_by_method.png", p_power_n, 14, 10)

# (c) power against annotation size at a mid sample size
n_mid <- n_subjects_grid[which.min(abs(n_subjects_grid - 60))]
power_pep <- power_summary %>% filter(n_per_group == n_mid)

if (nrow(power_pep) > 0) {
  p_power_pep <- ggplot(power_pep, aes(x = n_peptides_cfg, y = power, colour = method)) +
    geom_hline(yintercept = 0.80, linetype = "dashed", colour = "grey40") +
    geom_errorbar(aes(ymin = power_lo, ymax = power_hi), width = 0, alpha = 0.5) +
    geom_line(linewidth = 0.8) + geom_point(size = 2) +
    facet_wrap(~ template_label) +
    scale_x_log10() +
    scale_y_continuous(limits = c(0, 1), labels = percent) +
    scale_colour_manual(values = method_cols) +
    labs(title = sprintf("Power against annotation size (n = %d per group)", n_mid),
         subtitle = sprintf("alpha = %.2f, %d simulations per point", ALPHA, N_SIM),
         x = "peptides in annotation", y = "power") +
    theme(legend.position = "bottom")
  sv("power_vs_npep_by_method.png", p_power_pep, 14, 10)
}

# (d) power heatmaps, one per method
for (m in unique(power_summary$method)) {
  heat_df <- power_summary %>% filter(method == m)
  if (nrow(heat_df) == 0) next
  p_heat <- ggplot(heat_df, aes(x = factor(n_per_group), y = factor(n_peptides_cfg), fill = power)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.0f", power * 100)), size = 2.4) +
    scale_fill_viridis_c(limits = c(0, 1), labels = percent, option = "C") +
    facet_wrap(~ template_label) +
    labs(title = sprintf("Power heatmap - %s", m),
         subtitle = sprintf("alpha = %.2f, %d simulations per cell", ALPHA, N_SIM),
         x = "subjects per group", y = "peptides in annotation", fill = "power") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  sv(sprintf("power_heatmap_%s.png", m), p_heat, 14, 10)
}

# (e) head-to-head power difference
if (exists("power_wide") && "power_diff" %in% names(power_wide)) {
  p_diff <- ggplot(power_wide, aes(x = factor(n_per_group), y = factor(n_peptides_cfg),
                                   fill = power_diff)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%+.0f", power_diff * 100)), size = 2.4) +
    scale_fill_gradient2(low = "#C0504D", mid = "grey92", high = "#2C6FA6",
                         midpoint = 0, labels = percent, name = "DELTA - GSEA") +
    facet_wrap(~ template_label) +
    labs(title = "Power difference, DELTA minus GSEA",
         subtitle = sprintf("percentage points; blue favours DELTA, alpha = %.2f", ALPHA),
         x = "subjects per group", y = "peptides in annotation") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  sv("power_difference_heatmap.png", p_diff, 14, 10)

  p_scatter <- ggplot(power_wide, aes(x = GSEA, y = DELTA, colour = factor(n_per_group))) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
    geom_point(size = 1.8, alpha = 0.8) +
    coord_equal() +
    scale_x_continuous(limits = c(0, 1), labels = percent) +
    scale_y_continuous(limits = c(0, 1), labels = percent) +
    labs(title = "Matched-configuration power, DELTA against GSEA",
         x = "GSEA power", y = "DELTA power", colour = "n per group")
  sv("power_scatter_delta_vs_gsea.png", p_scatter, 8, 7)
}

# (f) minimum n for 80% power
n80_plot_df <- n80_summary %>% filter(!is.na(n_for_80))
if (nrow(n80_plot_df) > 0) {
  p_n80 <- ggplot(n80_plot_df, aes(x = n_peptides_cfg, y = n_for_80,
                                   colour = method, shape = method)) +
    geom_line(linewidth = 0.6) + geom_point(size = 2.5) +
    facet_wrap(~ template_label) +
    scale_x_log10() + scale_y_log10() +
    scale_colour_manual(values = method_cols) +
    labs(title = "Subjects per group needed for 80% power",
         subtitle = sprintf("alpha = %.2f, %d simulations per point", ALPHA, N_SIM),
         x = "peptides in annotation", y = "n per group for 80% power") +
    theme(legend.position = "bottom")
  sv("n_required_80pct.png", p_n80, 14, 10)
}

cat("\n====== Power summary ======\n\n")
print(power_summary %>%
        select(method, template, n_per_group, n_peptides_cfg, power, n_sims) %>%
        arrange(template, method, n_peptides_cfg, n_per_group), n = 50)

cat(sprintf("\n Power outputs in: %s\n", OUT_DIR))
