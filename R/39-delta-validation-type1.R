#!/usr/bin/env Rscript
################################################################################
######### REVIEW: DELTA VALIDATION - TYPE I ERROR AND FDR CALIBRATION ##########
################################################################################
# adapted from anchors_DELTA_calibration/R/type-1-error.R. --> the old validation project
#
# ARMS
#   balanced  random split within run, over a grid of group sizes
#             -> type I error, FDR calibration, small-n behaviour
#   paired    plate-matched anchor pairs, stat_mode = "srlr_paired"
#             -> the longitudinal arm of the paper, which uses the paired
#                statistic and is not covered by the two unpaired arms
#   spikein, spikein_paired
#             signal planted in known species on top of a balanced or paired
#             split -> false discovery proportion when true effects exist, which
#             a complete null cannot show: under it every discovery is false
#
# Simulation runs on phiper 0.2.6 inside the container that produced the reported
# results; see review_round2/DELTA_validation/slurm/DEPLOY.md. GSEA is not re-run:
# it does not touch phiper and the seeds below reproduce the same splits.
#
# annotation size and overlapping-peptide correlation are not separate arms:
# both are read off every arm by stratifying the results on the number of
# peptides in the annotation, since the annotations genuinely overlap in the
# real library
#
# output: review_round2/DELTA_validation/type1/
################################################################################

suppressPackageStartupMessages({
  library(phiper)
  library(dplyr)
  library(purrr)
  library(readr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(Matrix)
})

source("R/37-delta-validation-common.R")

set.seed(632961)

# -- 0. Configuration ---------------------------------------------------------
N_CORES        <- 30
MAX_GB         <- 40
N_ITER         <- 30L
LOG            <- FALSE
RUN_SIMULATION <- TRUE
AGGREGATE      <- TRUE
ARMS           <- c("balanced", "paired", "spikein", "spikein_paired")

DATA_DIR <- "data/review_validation"
OUT_DIR  <- "review_round2/DELTA_validation/type1"
RAW_DIR  <- file.path(OUT_DIR, "raw")
TEMPLATE_DIR <- "review/DELTA_validation/effect_templates/processed"

# group sizes for the balanced arm; NA means "use every anchor, split in half"
N_PER_GROUP_GRID <- c(5L, 10L, 20L, 40L, NA_integer_)

# an iteration counts as a "burst" if its own false positive rate exceeds this;
# he per-iteration rate is bimodal rather than spread: most null datasets sit
# near 0.8%, a minority near 8%, and 3% falls in the empty valley between the
# two clusters ;bursts are the reason the mean FPR over a modest number of
# iterations is unstable - a cell that happens to draw none reads far lower than
# its neighbours - so the burst count is reported alongside the mean
BURST_THRESHOLD  <- 0.03

# number of plate-matched pairs for the paired arm
N_PAIRS_GRID     <- c(5L, 10L, 20L, NA_integer_)

# spike-in arms: group size / pairs, and how many species carry planted signal.
# Effects are resampled per species from one effect template, so they keep the
# magnitudes and the mixed directions of real comparisons
SPIKE_N_GRID      <- c(20L, 40L)
SPIKE_PAIRS_GRID  <- 20L
SPIKE_K_GRID      <- c(5L, 25L)
SPIKE_MIN_PEPTIDES <- 5L
SPIKE_ARMS        <- c("spikein", "spikein_paired")

# the rule the paper reports on (R/10-fdr.R)
REPORT_P <- 0.05
REPORT_Q <- 0.10

# iteration range to run in this process, and which grid cell to run
ITER_FROM <- NA_integer_   # NA -> 1
ITER_TO   <- NA_integer_   # NA -> N_ITER
CELL      <- NA_integer_   # NA -> every cell of the grid

# adapted for SLURM arrays
args <- commandArgs(trailingOnly = TRUE)
for (arg in args) {
  if (!grepl("=", arg)) next
  parts <- strsplit(arg, "=")[[1]]
  key <- parts[1]; value <- parts[2]
  if (key == "N_CORES") {
    v <- suppressWarnings(as.integer(value)); if (!is.na(v)) N_CORES <- v
  } else if (key == "MAX_GB") {
    v <- suppressWarnings(as.numeric(value)); if (!is.na(v)) MAX_GB <- v
  } else if (key == "N_ITER") {
    v <- suppressWarnings(as.integer(value)); if (!is.na(v)) N_ITER <- v
  } else if (key == "LOG") {
    LOG <- tolower(value) %in% c("true", "t", "1")
  } else if (key == "RUN_SIMULATION") {
    RUN_SIMULATION <- tolower(value) %in% c("true", "t", "1")
  } else if (key == "AGGREGATE") {
    AGGREGATE <- tolower(value) %in% c("true", "t", "1")
  } else if (key == "ARMS") {
    ARMS <- strsplit(value, ",")[[1]]
  } else if (key == "ITER_FROM") {
    v <- suppressWarnings(as.integer(value)); if (!is.na(v)) ITER_FROM <- v
  } else if (key == "ITER_TO") {
    v <- suppressWarnings(as.integer(value)); if (!is.na(v)) ITER_TO <- v
  } else if (key == "CELL") {
    v <- suppressWarnings(as.integer(value)); if (!is.na(v)) CELL <- v
  }
}

if (is.na(ITER_FROM)) ITER_FROM <- 1L
if (is.na(ITER_TO))   ITER_TO   <- N_ITER
stopifnot(ITER_FROM >= 1L, ITER_TO >= ITER_FROM)

# the seed is 632961 + seed_cell * 1000 + i, so iteration indices must stay below
# 1000 or one cell's high iterations collide with the next cell's low ones
if (ITER_TO > 999L) {
  stop("ITER_TO > 999 collides with the per-cell seed offset (g * 1000). ",
       "Widening the multiplier would change every existing seed.")
}

dir.create(RAW_DIR, recursive = TRUE, showWarnings = FALSE)

cat(sprintf("Config: iterations %d-%d of %d  B_DELTA=%d  B_GSEA=%d  N_CORES=%d  ARMS=%s\n",
            ITER_FROM, ITER_TO, N_ITER, STUDY_B_PERMUTATIONS, GSEA_B_PERMUTATIONS,
            N_CORES, paste(ARMS, collapse = ",")))

# -- 1. import anchors --------------------------------------------------------
exist_mat <- readRDS(file.path(DATA_DIR, "anchors_exist.rds"))
richness  <- read_csv(file.path(DATA_DIR, "anchor_richness.csv"), show_col_types = FALSE)
peplib    <- load_study_peplib()

# fixed peptide universe: everything seen in at least one anchor
detected_global <- which(as.numeric(Matrix::colSums(exist_mat)) > 0)
exist_mat <- exist_mat[, detected_global, drop = FALSE]

cat(sprintf("Anchors: %d samples x %d detected peptides (%d runs, %d run-plates)\n",
            nrow(exist_mat), ncol(exist_mat),
            n_distinct(richness$run_id), n_distinct(richness$run_plate)))

peplib <- peplib[peplib$peptide_id %in% colnames(exist_mat), , drop = FALSE]

gene_sets <- build_gene_sets(peplib, universe = colnames(exist_mat))
cat(sprintf("Gene sets built for GSEA: %d annotations across %d ranks\n",
            length(gene_sets$sets), n_distinct(gene_sets$meta$rank)))

# align the richness table to the matrix row order
richness <- richness[match(rownames(exist_mat), richness$sample_id), ]
stopifnot(identical(richness$sample_id, rownames(exist_mat)))

# spike-in material: candidate species, as column indices of exist_mat, and the
# real per-peptide effects of each template
spike_pool <- gene_sets$sets[gene_sets$meta$rank == "species" &
                               gene_sets$meta$size >= SPIKE_MIN_PEPTIDES]
spike_deltas <- map(
  list.files(TEMPLATE_DIR, pattern = "^effect_.*\\.csv$", full.names = TRUE),
  function(f) {
    tmpl <- read_csv(f, show_col_types = FALSE)
    tmpl$prop2 - tmpl$prop1
  }
)

# -- 2. group assignment for each arm -----------------------------------------

#' random split within run, optionally on a subsample of a given size
#'
#' Splitting within run rather than across runs keeps run-level technical
#' variation balanced between the groups, which is the null the paper's own
#' comparisons approximate!!! --> really important
#'
#' built out of within-run pairs;
assign_balanced <- function(n_per_group) {
  pairs <- richness %>%
    select(sample_id, run_id) %>%
    group_by(run_id) %>%
    slice_sample(prop = 1) %>%                       # shuffle within run
    mutate(pair_idx = (row_number() - 1L) %/% 2L,
           n_in_blk = n()) %>%
    filter(pair_idx < n_in_blk %/% 2L) %>%           # drop an odd leftover
    ungroup() %>%
    mutate(pair_id = paste(run_id, pair_idx, sep = "_"))

  keep <- unique(pairs$pair_id)
  if (!is.na(n_per_group)) {
    if (n_per_group > length(keep)) {
      stop(sprintf("n_per_group = %d exceeds the %d available within-run pairs",
                   n_per_group, length(keep)))
    }
    keep <- sample(keep, n_per_group)
  }

  pairs %>%
    filter(pair_id %in% keep) %>%
    group_by(pair_id) %>%
    mutate(group_test = sample(c("A", "B"))) %>%
    ungroup() %>%
    select(sample_id, group_test)
}

#' Plate-matched anchor pairs for the paired statistic
#'
#' Two anchors from the same plate are as tightly matched as this assay gets:
#' same sample, same IP plate, same library prep. Pairing them reproduces the
#' structure of the paper's longitudinal comparisons, where the paired
#' statistic conditions on subject
assign_paired <- function(n_pairs) {
  pairs <- richness %>%
    select(sample_id, run_plate) %>%
    group_by(run_plate) %>%
    slice_sample(prop = 1) %>%                       # shuffle within plate
    mutate(pair_idx = (row_number() - 1L) %/% 2L,
           side     = ifelse(row_number() %% 2L == 1L, "A", "B"),
           n_in_blk = n()) %>%
    filter(pair_idx < n_in_blk %/% 2L) %>%           # drop an odd leftover
    ungroup() %>%
    mutate(pair_id = paste(run_plate, pair_idx, sep = "_"))

  keep <- unique(pairs$pair_id)
  if (!is.na(n_pairs)) {
    if (n_pairs > length(keep)) stop("n_pairs exceeds the available plate pairs")
    keep <- sample(keep, n_pairs)
  }

  pairs %>%
    filter(pair_id %in% keep) %>%
    select(sample_id, group_test = side, pair_id)
}

#' Plant signal in k species on top of a null split
#'
#' Each species takes its effects from one template, resampled to its size. A
#' positive effect d switches a peptide on in each negative group B sample with
#' probability d, a negative one does the same in group A. The anchor background
#' and its correlation stay intact; the planted positives themselves are drawn
#' independently per sample and peptide.
plant_signal <- function(assignment, k) {
  sub  <- as.matrix(exist_mat[assignment$sample_id, , drop = FALSE])
  in_a <- assignment$group_test == "A"
  targets <- sample(names(spike_pool), k)
  spiked  <- integer(0)

  for (tg in targets) {
    idx <- spike_pool[[tg]]
    d <- sample(spike_deltas[[sample.int(length(spike_deltas), 1L)]],
                length(idx), replace = TRUE)
    for (j in seq_along(idx)) {
      rows <- if (d[j] > 0) which(!in_a) else which(in_a)
      neg  <- rows[sub[rows, idx[j]] == 0]
      flip <- neg[runif(length(neg)) < abs(d[j])]
      if (length(flip) > 0L) {
        sub[flip, idx[j]] <- 1L
        spiked <- c(spiked, idx[j])
      }
    }
  }

  list(mat     = sub,
       spiked  = colnames(sub)[unique(spiked)],
       targets = sub("^species\\|\\|", "", targets))
}

# -- 3. Long-format assembly for compute_delta --------------------------------
# compute_delta wants the fully expanded sample x peptide grid, the same shape
# R/01-data-prepare.R produces for the main analysis
make_delta_input <- function(assignment, mat = exist_mat) {
  sub <- mat[assignment$sample_id, , drop = FALSE]
  n_s <- nrow(sub); n_p <- ncol(sub)

  df <- data.frame(
    sample_id  = rep(rownames(sub), times = n_p),
    peptide_id = rep(colnames(sub), each  = n_s),
    exist      = as.integer(as.matrix(sub)),
    stringsAsFactors = FALSE
  )
  df$subject_id <- df$sample_id
  df <- left_join(df, assignment, by = "sample_id")
  df
}

# -- 4. simulation grid -------------------------------------------------------
# seed_cell enters the seed, so it is pinned rather than taken from the row: the
# paired cells have to keep the 10-13 of the first validation round, whose GSEA
# output is reused on the same splits. 6-9 stay unused
grid <- bind_rows(
  tibble(arm = "balanced", level = as.numeric(N_PER_GROUP_GRID),
         seed_cell = seq_along(N_PER_GROUP_GRID)),
  tibble(arm = "paired", level = as.numeric(N_PAIRS_GRID),
         seed_cell = 9L + seq_along(N_PAIRS_GRID)),
  tidyr::expand_grid(arm = "spikein", level = as.numeric(SPIKE_N_GRID),
                     spike_k = SPIKE_K_GRID),
  tidyr::expand_grid(arm = "spikein_paired", level = as.numeric(SPIKE_PAIRS_GRID),
                     spike_k = SPIKE_K_GRID)
)
spike_rows <- which(is.na(grid$seed_cell))
grid$seed_cell[spike_rows] <- 13L + seq_along(spike_rows)
grid <- filter(grid, arm %in% ARMS)

level_tag <- function(arm, level) if (is.na(level)) "all" else sub("\\.", "p", format(level, trim = TRUE))

cat(sprintf("Grid: %d cells x %d iterations = %d null datasets, each scored by both methods\n",
            nrow(grid), N_ITER, nrow(grid) * N_ITER)) #logs

# which rows of the grid this process runs; CELL only narrows what gets iterated
# over, the seed comes from seed_cell
if (is.na(CELL)) {
  cells_to_run <- seq_len(nrow(grid))
} else {
  if (CELL < 1L || CELL > nrow(grid)) {
    stop(sprintf("CELL=%d is outside the grid (1-%d)", CELL, nrow(grid)))
  }
  cells_to_run <- CELL
  cat(sprintf("This process runs cell %d only: %s %s\n",
              CELL, grid$arm[CELL], level_tag(grid$arm[CELL], grid$level[CELL])))
}

# -- 5. simulation loop -------------------------------------------------------
if (RUN_SIMULATION) {
  stopifnot("the validation must run on the phiper version behind the reported results" =
              as.character(packageVersion("phiper")) == "0.2.6")

  original_plan <- setup_parallel(N_CORES, MAX_GB)
  on.exit(future::plan(original_plan), add = TRUE)

  for (g in cells_to_run) {
    arm <- grid$arm[g]; level <- grid$level[g]
    tag <- sprintf("%s_%s", arm, level_tag(arm, level))
    if (arm %in% SPIKE_ARMS) tag <- sprintf("%s_k%d", tag, grid$spike_k[g])

    for (i in seq.int(ITER_FROM, ITER_TO)) {
      if (arm %in% SPIKE_ARMS) {
        f_spike <- file.path(RAW_DIR, sprintf("spike_%s_iter%02d.csv", tag, i))
        if (file.exists(f_spike)) next

        cat(sprintf("\n====== %s | iteration %d/%d ======\n", tag, i, N_ITER))
        set.seed(632961L + grid$seed_cell[g] * 1000L + i)

        is_paired  <- arm == "spikein_paired"
        assignment <- if (is_paired) assign_paired(as.integer(level)) else assign_balanced(as.integer(level))
        spike <- plant_signal(assignment, grid$spike_k[g])

        res <- run_delta(
          x               = make_delta_input(assignment, spike$mat),
          group_col       = "group_test",
          peptide_library = peplib,
          stat_mode       = if (is_paired) "srlr_paired" else STUDY_STAT_MODE,
          paired_by       = if (is_paired) "pair_id" else NULL,
          log             = LOG,
          log_file        = file.path(RAW_DIR, sprintf("log_%s_iter%02d.txt", tag, i))
        )
        detected <- colnames(spike$mat)[colSums(spike$mat) > 0]
        res <- delta_attach_set_keys(res, peplib, detected, spiked = spike$spiked)
        res$is_target <- res$rank == "species" & res$feature %in% spike$targets
        res$arm <- arm; res$level <- level; res$spike_k <- grid$spike_k[g]
        res$iteration <- i; res$method <- "DELTA"
        write_csv(res, f_spike)
        cat(sprintf("  DELTA: %d features, %d spiked peptides\n",
                    nrow(res), length(spike$spiked)))
        next
      }

      f_delta <- file.path(RAW_DIR, sprintf("delta_%s_iter%02d.csv", tag, i))
      f_gsea  <- file.path(RAW_DIR, sprintf("gsea_%s_iter%02d.csv",  tag, i))
      if (file.exists(f_delta) && file.exists(f_gsea)) next

      cat(sprintf("\n====== %s | iteration %d/%d ======\n", tag, i, N_ITER))

      # one seed per (cell, iteration) so both methods see the identical split
      # and a resumed run reproduces what an uninterrupted one would have done
      set.seed(632961L + grid$seed_cell[g] * 1000L + i)

      assignment <- switch(arm,
        balanced = assign_balanced(as.integer(level)),
        paired   = assign_paired(as.integer(level))
      )

      pair_id <- if (arm == "paired") assignment$pair_id else NULL
      cat(sprintf("  %d samples (%s)\n", nrow(assignment),
                  paste(sprintf("%s=%d", names(table(assignment$group_test)),
                                as.integer(table(assignment$group_test))), collapse = ", ")))

      # -- DELTA --
      if (!file.exists(f_delta)) {
        dfl <- make_delta_input(assignment)
        res <- run_delta(
          x               = dfl,
          group_col       = "group_test",
          peptide_library = peplib,
          stat_mode       = if (arm == "paired") "srlr_paired" else STUDY_STAT_MODE,
          paired_by       = if (arm == "paired") "pair_id" else NULL,
          log             = LOG,
          log_file        = file.path(RAW_DIR, sprintf("log_%s_iter%02d.txt", tag, i))
        )
        sub_mat  <- exist_mat[assignment$sample_id, , drop = FALSE]
        detected <- colnames(sub_mat)[Matrix::colSums(sub_mat) > 0]
        res <- delta_attach_set_keys(res, peplib, detected)
        res$arm <- arm; res$level <- level; res$iteration <- i; res$method <- "DELTA"
        res$n_per_group <- min(table(assignment$group_test))
        write_csv(res, f_delta)
        rm(dfl); gc()
        cat(sprintf("  DELTA: %d features\n", nrow(res)))
      }

      # -- GSEA --
      if (!file.exists(f_gsea)) {
        gres <- run_gsea(
          mat       = exist_mat[assignment$sample_id, , drop = FALSE],
          group     = assignment$group_test,
          gene_sets = gene_sets,
          pair_id   = pair_id
        )
        gres$arm <- arm; gres$level <- level; gres$iteration <- i; gres$method <- "GSEA"
        gres$n_per_group <- min(table(assignment$group_test))
        write_csv(gres, f_gsea)
        cat(sprintf("  GSEA:  %d features\n", nrow(gres)))
      }
    }
  }

  cat("\n✓ Null simulation complete.\n")
  future::plan(original_plan)
}

# ==============================================================================
# -- 6. Collect ----------------------------------------------------------------
# ==============================================================================

# everything below reads the whole of raw/ and rewrites every summary and
# figure, so it is the collection pass's job alone; an array task stops here!
if (!AGGREGATE) {
  cat("\nAGGREGATE=FALSE - raw output written, collection left to the aggregate job.\n")
  quit(save = "no", status = 0L)
}

read_arm <- function(prefix, size_col) {
  files <- list.files(RAW_DIR, pattern = sprintf("^%s_.*\\.csv$", prefix), full.names = TRUE)
  stopifnot("no result CSVs - run the simulation first" = length(files) > 0)
  map_dfr(files, ~ suppressMessages(read_csv(.x, show_col_types = FALSE))) %>%
    mutate(set_size = .data[[size_col]])
}

delta_all <- read_arm("delta", "n_peptides_used")
gsea_all  <- read_arm("gsea",  "set_size")

cat(sprintf("Collected: DELTA %d rows, GSEA %d rows\n", nrow(delta_all), nrow(gsea_all)))

# both methods are held to their own permutation p-value. DELTA additionally
# reports a standardised test statistics, which is what lambda_GC is computed from;
# for GSEA the NES plays that role
delta_all <- delta_all %>%
  mutate(test_id = ifelse(key_verified, pep_set_hash, paste("unverified", rank, feature)))

# GSEA tests the same annotations on the same splits, so it takes DELTA's keys
# and is counted on the same hypotheses
set_keys <- delta_all %>% distinct(arm, level, iteration, rank, feature, test_id)

both <- bind_rows(
  delta_all %>% transmute(method, arm, level, iteration, n_per_group,
                          rank, feature, set_size, p_perm, test_id,
                          stand = T_obs_stand),
  gsea_all  %>%
    left_join(set_keys, by = c("arm", "level", "iteration", "rank", "feature")) %>%
    transmute(method, arm, level, iteration, n_per_group,
              rank, feature, set_size, p_perm, test_id,
              stand = NES)
) %>%
  filter(!is.na(p_perm)) %>%
  mutate(size_bin = make_size_bin(set_size),
         cell     = ifelse(is.na(level), paste0(arm, "_all"), sprintf("%s_%g", arm, level)))

write_csv(both, file.path(OUT_DIR, "null_results_combined.csv"))

# ==============================================================================
# -- 7. calibration summaries -------------------------------------------------
# ==============================================================================

#' The paper's decision rule, as in R/10-fdr.R: BH over the distinct peptide sets
#' of one analysis, reporting p < 0.05 and q < 0.10
report_rule <- function(df) {
  df %>%
    distinct(test_id, .keep_all = TRUE) %>%
    mutate(q_bh = p.adjust(p_perm, "BH"),
           hit  = p_perm < REPORT_P & q_bh < REPORT_Q)
}

report_by_iter <- both %>%
  group_by(method, arm, level, cell, n_per_group, iteration) %>%
  group_modify(~ report_rule(.x) %>%
                 summarise(n_tests_dedup = n(), n_hits = sum(hit))) %>%
  ungroup()

# per iteration: the realised false positive rate of a single analysis. This is
# the quantity a reader cares about - it is one run of the papers pipeline on
# data known to hold no signal
summary_by_iter <- both %>%
  group_by(method, arm, level, cell, n_per_group, iteration) %>%
  summarise(
    n_features   = n(),
    p_le_0.05    = mean(p_perm <= 0.05),
    p_le_0.01    = mean(p_perm <= 0.01),
    p_le_0.001   = mean(p_perm <= 0.001),
    lambda_gc    = median(qchisq(1 - p_perm, df = 1), na.rm = TRUE) / CHISQ1_MEDIAN,
    .groups = "drop"
  ) %>%
  left_join(report_by_iter,
            by = c("method", "arm", "level", "cell", "n_per_group", "iteration")) %>%
  mutate(any_hit = as.integer(n_hits > 0))

write_csv(summary_by_iter, file.path(OUT_DIR, "summary_by_iteration.csv"))

# per cell: the same, averaged over iterations. The SE is across iterations, so
# it reflects how much one analysis differs from the next rather than the
# within-analysis sampling error; the binomial test against nominal lives in the
# size-stratified table below, where the bins are the unit of interest
summary_by_cell <- summary_by_iter %>%
  group_by(method, arm, level, cell, n_per_group) %>%
  summarise(
    n_iter            = n(),
    mean_features     = mean(n_features),
    type1_0.05        = mean(p_le_0.05),
    se_type1_0.05     = sd(p_le_0.05) / sqrt(n()),
    # the median is unaffected by how many bursts a cell happens to draw, so it
    # is the statistic that varies smoothly with n; the mean is kept because it
    # is what "type I error" conventionally means
    median_type1_0.05 = median(p_le_0.05),
    n_burst           = sum(p_le_0.05 > BURST_THRESHOLD),
    burst_rate        = mean(p_le_0.05 > BURST_THRESHOLD),
    type1_0.01        = mean(p_le_0.01),
    type1_0.001       = mean(p_le_0.001),
    mean_tests_dedup  = mean(n_tests_dedup),
    # every discovery on a complete null is false, so V/R is 1 whenever R > 0 and
    # the FDR of an analysis is simply the chance it discovers anything at all.
    # Under the paper's rule this has to stay at or below q = 0.10
    n_iter_any_sig    = sum(any_hit),
    frac_iter_any_sig = mean(any_hit),
    frac_tests_hit    = mean(n_hits / n_tests_dedup),
    lambda_gc         = mean(lambda_gc),
    .groups = "drop"
  ) %>%
  # exact (Clopper-Pearson) interval on the realised FDR; this is the number the
  # calibration claim rests on, and with few or no events a normal-theory SE is
  # meaningless: 0 events in 30 iterations only bounds the rate at 9.5%, but the
  # big main script was run with N_ITER = 500 so its fine
  rowwise() %>%
  mutate(
    any_sig_lo = binom.test(n_iter_any_sig, n_iter)$conf.int[1],
    any_sig_hi = binom.test(n_iter_any_sig, n_iter)$conf.int[2]
  ) %>%
  ungroup()

write_csv(summary_by_cell, file.path(OUT_DIR, "summary_by_cell.csv"))
cat("\n-- Type I error / FDR by cell --\n")
print(summary_by_cell, n = Inf, width = Inf)

# stratified by annotation size: the reviewer's "annotation size" question, and
# the place where an aggregation statistic is most likely to misbehave (but it does not really)
summary_by_size <- both %>%
  group_by(method, arm, level, cell, size_bin) %>%
  summarise(
    n_tests     = n(),
    n_sig_005   = sum(p_perm <= 0.05),
    type1_0.05  = n_sig_005 / n_tests,
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(binom_p = binom.test(n_sig_005, n_tests, p = 0.05)$p.value) %>%
  ungroup()

write_csv(summary_by_size, file.path(OUT_DIR, "summary_by_size_bin.csv"))

# spike-in: false discovery proportion where true effects exist. A deduplicated
# test is non-null if its peptide set holds any spiked peptide; the strict score
# also calls a discovery false when under 10% of its peptides carry signal, so an
# annotation that merely overlaps a planted species cannot rescue the rate
spike_files <- list.files(RAW_DIR, pattern = "^spike_.*\\.csv$", full.names = TRUE)

if (length(spike_files) > 0L) {
  spike_all <- map_dfr(spike_files, ~ suppressMessages(read_csv(.x, show_col_types = FALSE))) %>%
    filter(!is.na(p_perm)) %>%
    mutate(test_id = ifelse(key_verified, pep_set_hash, paste("unverified", rank, feature)))

  spike_by_iter <- spike_all %>%
    group_by(arm, level, spike_k, iteration) %>%
    group_modify(~ report_rule(.x) %>%
                   summarise(
                     n_tests      = n(),
                     n_nonnull    = sum(n_spiked > 0),
                     R            = sum(hit),
                     V            = sum(hit & n_spiked == 0),
                     V_strict     = sum(hit & n_spiked / n_peptides_used < 0.10),
                     target_found = sum(hit & is_target),
                     target_n     = sum(is_target)
                   )) %>%
    ungroup() %>%
    mutate(fdp        = ifelse(R > 0, V / R, 0),
           fdp_strict = ifelse(R > 0, V_strict / R, 0))

  spike_summary <- spike_by_iter %>%
    group_by(arm, level, spike_k) %>%
    summarise(
      n_iter         = n(),
      mean_tests     = mean(n_tests),
      mean_nonnull   = mean(n_nonnull),
      mean_R         = mean(R),
      mean_V         = mean(V),
      fdr            = mean(fdp),
      fdr_se         = sd(fdp) / sqrt(n()),
      fdr_strict     = mean(fdp_strict),
      fdr_strict_se  = sd(fdp_strict) / sqrt(n()),
      target_recall  = sum(target_found) / sum(target_n),
      .groups = "drop"
    )

  write_csv(spike_summary, file.path(OUT_DIR, "spikein_fdr.csv"))
  cat("\n-- Spike-in FDR under the paper's rule --\n")
  print(spike_summary, n = Inf, width = Inf)
}

# ==============================================================================
# -- 8. figures ---------------------------------------------------------------
# ==============================================================================

theme_set(theme_bw(base_size = 11))
method_cols <- c(DELTA = "#2C6FA6", GSEA = "#C0504D")

sv <- function(name, plot, w, h) {
  ggsave(file.path(OUT_DIR, name), plot, width = w, height = h, dpi = 150, bg = "white")
}

# (a) p-value histograms, method x arm
p_hist <- ggplot(both, aes(x = p_perm, fill = method)) +
  geom_histogram(binwidth = 0.05, boundary = 0, colour = "white", alpha = 0.85) +
  facet_grid(method ~ cell, scales = "free_y") +
  scale_fill_manual(values = method_cols, guide = "none") +
  labs(title = "Null p-value distribution", x = "permutation p", y = "count")
sv("p_hist_by_method_cell.png", p_hist, 16, 7)

# (b) QQ against uniform
qq_df <- both %>%
  group_by(method, cell) %>%
  arrange(p_perm, .by_group = TRUE) %>%
  mutate(expected = (row_number() - 0.5) / n()) %>%
  ungroup()

p_qq <- ggplot(qq_df, aes(x = -log10(expected), y = -log10(p_perm), colour = method)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey40") +
  geom_point(size = 0.4, alpha = 0.4) +
  facet_wrap(~ cell) +
  scale_colour_manual(values = method_cols) +
  labs(title = "Null p-value QQ plot", x = "expected -log10(p)", y = "observed -log10(p)")
sv("p_qq_by_cell.png", p_qq, 14, 10)

# (c) calibration curve: observed rejection rate against nominal alpha
alphas <- seq(0.005, 1, by = 0.005)
calib <- both %>%
  group_by(method, cell) %>%
  reframe(alpha = alphas, observed = map_dbl(alphas, ~ mean(p_perm <= .x)))

p_calib <- ggplot(calib, aes(x = alpha, y = observed, colour = method)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_line(linewidth = 0.7) +
  facet_wrap(~ cell) +
  coord_equal() +
  scale_colour_manual(values = method_cols) +
  labs(title = "Calibration: observed against nominal rejection rate",
       x = "nominal alpha", y = "observed rejection rate")
sv("calibration_by_cell.png", p_calib, 14, 10)

# (c2) the report's calibration figure: the extremes of both arms the paper uses
calib_report <- calib %>%
  filter(cell %in% c("balanced_5", "balanced_20", "balanced_all",
                     "paired_5", "paired_20", "paired_all"))

p_calib_report <- ggplot(calib_report, aes(x = alpha, y = observed, colour = method)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_line(linewidth = 0.7) +
  facet_wrap(~ cell, nrow = 2) +
  coord_equal() +
  scale_colour_manual(values = method_cols) +
  labs(x = "nominal alpha", y = "observed rejection rate", colour = NULL) +
  theme(legend.position = "bottom")
sv("calibration_report.png", p_calib_report, 8.5, 6.5)

# (d) type I error against group size (balanced arm)
bal <- summary_by_cell %>% filter(arm == "balanced")
if (nrow(bal) > 0) {
  p_n <- ggplot(bal, aes(x = n_per_group, y = type1_0.05, colour = method)) +
    geom_hline(yintercept = 0.05, linetype = "dashed", colour = "red") +
    geom_errorbar(aes(ymin = type1_0.05 - 1.96 * se_type1_0.05,
                      ymax = type1_0.05 + 1.96 * se_type1_0.05), width = 0, alpha = 0.6) +
    geom_line() + geom_point(size = 2.5) +
    scale_x_log10(breaks = sort(unique(bal$n_per_group))) +
    scale_colour_manual(values = method_cols) +
    labs(title = "Type I error against group size (balanced null)",
         subtitle = "alpha = 0.05; error bars are 1.96 SE across iterations",
         x = "anchors per group", y = "observed rejection rate")
  sv("type1_vs_n_balanced.png", p_n, 8, 5.5)
}

# (f) type I error against annotation size
p_size <- ggplot(summary_by_size %>% filter(!is.na(size_bin)),
                 aes(x = size_bin, y = type1_0.05, fill = method)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_hline(yintercept = 0.05, linetype = "dashed", colour = "red") +
  facet_wrap(~ cell) +
  scale_fill_manual(values = method_cols) +
  labs(title = "Type I error by annotation size",
       x = "peptides in annotation", y = "observed rejection rate") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
sv("type1_by_size_bin.png", p_size, 15, 10)

# (f1) the same, balanced arm pooled: the report's annotation-size figure
size_report <- both %>%
  filter(arm == "balanced", !is.na(size_bin)) %>%
  group_by(method, size_bin) %>%
  summarise(type1_0.05 = mean(p_perm <= 0.05), .groups = "drop")

p_size_report <- ggplot(size_report, aes(x = size_bin, y = type1_0.05, fill = method)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_hline(yintercept = 0.05, linetype = "dashed", colour = "red") +
  scale_fill_manual(values = method_cols) +
  labs(x = "peptides in annotation", y = "observed rejection rate", fill = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
sv("type1_by_size_report.png", p_size_report, 8, 4.2)

# (f2/f3) null p-value distribution split by annotation size, with the balanced
# arm's group sizes pooled: the annotation-size question with the sample-size
# axis collapsed out. Balanced arm only, since that is the calibration arm
both_bal_size <- both %>% filter(arm == "balanced", !is.na(size_bin))

p_hist_size <- ggplot(both_bal_size, aes(x = p_perm, fill = method)) +
  geom_histogram(binwidth = 0.05, boundary = 0, colour = "white", alpha = 0.85) +
  facet_grid(method ~ size_bin, scales = "free_y") +
  scale_fill_manual(values = method_cols, guide = "none") +
  labs(title = "Null p-value distribution by annotation size (balanced group sizes pooled)",
       x = "permutation p", y = "count")
sv("p_hist_by_size.png", p_hist_size, 18, 6)

alphas_size <- seq(0.005, 1, by = 0.005)
calib_size <- both_bal_size %>%
  group_by(method, size_bin) %>%
  reframe(alpha = alphas_size, observed = map_dbl(alphas_size, ~ mean(p_perm <= .x)))

p_calib_size <- ggplot(calib_size, aes(x = alpha, y = observed, colour = method)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_line(linewidth = 0.7) +
  facet_wrap(~ size_bin) +
  coord_equal() +
  scale_colour_manual(values = method_cols) +
  labs(title = "Calibration by annotation size (balanced group sizes pooled)",
       x = "nominal alpha", y = "observed rejection rate")
sv("calibration_by_size.png", p_calib_size, 14, 10)

# (g) inflation factor
p_lambda <- ggplot(summary_by_cell, aes(x = cell, y = lambda_gc, fill = method)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "red") +
  scale_fill_manual(values = method_cols) +
  labs(title = "Inflation factor (lambda_GC) under the null",
       x = NULL, y = "lambda_GC") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
sv("lambda_gc_by_cell.png", p_lambda, 10, 5.5)

# (h) realised FDR: fraction of null analyses returning any discovery
p_fdr <- ggplot(summary_by_cell, aes(x = cell, y = frac_iter_any_sig, fill = method)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_hline(yintercept = REPORT_Q, linetype = "dashed", colour = "red") +
  scale_fill_manual(values = method_cols) +
  labs(title = "Fraction of null analyses yielding at least one reported annotation",
       subtitle = "p < 0.05 and BH q < 0.10 over the distinct peptide sets of one analysis",
       x = NULL, y = "fraction of iterations") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
sv("bh_any_discovery_by_cell.png", p_fdr, 10, 5.5)

cat(sprintf("\n✓ Type I error outputs in: %s\n", OUT_DIR))
