## Reviewer response: explicit marking of the pooled breast-milk timepoints
## in Figure 3, panels a-c.
##
## Background
## ----------
## For mom_milk only, R/01-data-prepare.R:671-673 pools the raw collection
## timepoints when building `timepoint_recoded`:
##     W2 (T3) -> M1 (T4)
##     M2 (T5) -> M3 (T6)
## Across the whole dataset that is 8 W2 and 7 M2 samples. Figure 3 additionally
## restricts to subjects (a, b) / dyads (c) present at all three milk
## timepoints, which removes nearly all of them - see pooling_summary.csv.
##
## The raw timepoint is NOT stored as a column anywhere: the parquet and
## data/sample_metadata.csv carry `timepoint_recoded` only. It is recovered from
## the sample_id token that follows the -K-/-M- subject marker; parse_raw_tp()
## asserts the result against the known timepoint vocabulary and against the
## recoding rule, so a naming change fails loudly instead of mislabelling.
##
## This script does not recompute distances. R/07-heatmaps.R caches each panel's
## similarity matrix as .rds with the published row/column order preserved in
## the dimnames, so the panels here are the published ones with an overlay
## added. R/07-heatmaps.R is not modified.
##
## Outputs -> review/breast_milk_pooling/

library(ggplot2)
library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(phiper)   # theme_phip() only

set.seed(632961)

out_dir <- "review/breast_milk_pooling"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

MARK_COL <- "#00C2D1"   # cyan: reads against the whole inferno ramp
N_PERM   <- 10000

## -- raw timepoint recovery ---------------------------------------------------
TP_VOCAB <- c("P12", "P28", "B", "W2", "M1", "M2", "M3", "M6", "M12")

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

## pooling rule, as applied in R/01-data-prepare.R
POOLED_INTO <- c(W2 = "M1", M2 = "M3")

## -- sample-level metadata (no parquet needed) --------------------------------
sm <- read_csv(
  "data/sample_metadata.csv",
  show_col_types = FALSE,
  col_types = cols(subject_id = col_character(), dyade = col_character())
) %>%
  select(sample_id, subject_id, dyade, big_group, timepoint_recoded) %>%
  mutate(raw_tp = parse_raw_tp(sample_id))

## verify the recovered timepoints actually reproduce the documented recoding
recode_check <- sm %>%
  filter(big_group == "mom_milk", raw_tp %in% names(POOLED_INTO)) %>%
  mutate(expected = unname(POOLED_INTO[raw_tp])) %>%
  left_join(
    tibble(timepoint_recoded = c("T4", "T6", "T7"), recoded_lbl = c("M1", "M3", "M6")),
    by = "timepoint_recoded"
  )
stopifnot(identical(recode_check$expected, recode_check$recoded_lbl))

## printed block label per axis position
BLOCK_LBL <- c(
  mom_milk_T4 = "BM_M1", mom_milk_T6 = "BM_M3", mom_milk_T7 = "BM_M6",
  mom_serum_T0 = "M_P12", mom_serum_T1 = "M_P28", mom_serum_T2 = "M_B",
  kid_serum_T2 = "I_B",   kid_serum_T6 = "I_M3", kid_serum_T8 = "I_M12"
)

axis_table <- function(ids, axis) {
  tibble(sample_id = ids, idx = seq_along(ids), axis = axis) %>%
    left_join(sm, by = "sample_id") %>%
    mutate(
      block  = unname(BLOCK_LBL[paste(big_group, timepoint_recoded, sep = "_")]),
      block  = factor(block, levels = unique(block[order(idx)])),
      pooled = raw_tp %in% names(POOLED_INTO)
    ) %>%
    group_by(block) %>%
    mutate(idx_in_block = row_number()) %>%
    ungroup()
}

## -- panel definitions --------------------------------------------------------
## In every panel R/07-heatmaps.R maps x = matrix rows, y = matrix columns.
panels <- list(
  a = list(
    rds   = "results/other_plots/heatmap_breastmilk_T4_T6_T7_similarity.rds",
    title = "Figure 3a - breast milk M1 to M6",
    x_lab = "Breast milk sample (ordered M1 → M3 → M6 by subject)",
    y_lab = "Breast milk sample",
    size  = c(21, 21)
  ),
  b = list(
    rds   = "results/other_plots/heatmap_breastmilk_x_pregnancy_T0_T1_T2_vs_T4_T6_T7_similarity.rds",
    title = "Figure 3b - breast milk M1 to M6 vs. mother serum P12 to B",
    x_lab = "Mother serum sample (ordered P12 → P28 → B by subject)",
    y_lab = "Breast milk sample (ordered M1 → M3 → M6 by subject)",
    size  = c(20, 20)
  ),
  c = list(
    rds   = "results/other_plots/heatmap_breastmilk_x_kidserum_T2_T6_T8_vs_T4_T6_T7_similarity.rds",
    title = "Figure 3c - breast milk M1 to M6 vs. infant serum B to M12",
    x_lab = "Infant serum sample (ordered B → M3 → M12 by dyad)",
    y_lab = "Breast milk sample (ordered M1 → M3 → M6 by dyad)",
    size  = c(20, 20)
  )
)

## -- plotting -----------------------------------------------------------------
PAL <- viridisLite::viridis(256, option = "inferno", direction = -1)

## geometry of the margin tick strip, in tile units
TICK_OUT <- 1.9   # outer edge, measured from the panel border
TICK_IN  <- 0.7   # inner edge

build_panel <- function(spec, xt, yt, mat) {
  nx <- nrow(xt); ny <- nrow(yt)

  sim_long <- mat %>%
    as.data.frame() %>%
    rownames_to_column("row_id") %>%
    pivot_longer(-row_id, names_to = "col_id", values_to = "similarity") %>%
    mutate(
      x = xt$idx[match(row_id, xt$sample_id)],
      y = yt$idx[match(col_id, yt$sample_id)]
    )

  ## axis breaks restart within each block, matching the published figure;
  ## step adapts so the short blocks in panels b and c get more than one tick
  brk <- function(tb) {
    step <- if (max(tb$idx_in_block) >= 40) 20 else 5
    tb %>%
      filter(idx_in_block == 1 | idx_in_block %% step == 0) %>%
      select(idx, idx_in_block)
  }
  bx <- brk(xt); by <- brk(yt)

  ## block separators and block name positions
  sep <- function(tb) {
    tb %>% group_by(block) %>% summarise(end = max(idx), mid = mean(idx), .groups = "drop")
  }
  sx <- sep(xt); sy <- sep(yt)

  px <- filter(xt, pooled)
  py <- filter(yt, pooled)

  p <- ggplot(sim_long, aes(x = x, y = y, fill = similarity)) +
    geom_raster() +
    scale_fill_gradientn(
      colours = PAL, limits = c(0, 1), oob = scales::squish,
      name = "Kulczynski similarity"
    )

  ## block separators
  if (nrow(sx) > 1) {
    p <- p + geom_vline(xintercept = head(sx$end, -1) + 0.5,
                        colour = "white", linewidth = 0.4)
  }
  if (nrow(sy) > 1) {
    p <- p + geom_hline(yintercept = head(sy$end, -1) + 0.5,
                        colour = "white", linewidth = 0.4)
  }

  ## ---- the marking: full-span translucent band + solid margin tick ----------
  if (nrow(px)) {
    p <- p +
      annotate("rect", xmin = px$idx - 0.5, xmax = px$idx + 0.5,
               ymin = 0.5, ymax = ny + 0.5,
               fill = MARK_COL, alpha = 0.36) +
      annotate("rect", xmin = px$idx - 0.5, xmax = px$idx + 0.5,
               ymin = -TICK_OUT, ymax = -TICK_IN,
               fill = MARK_COL, colour = NA) +
      annotate("text", x = px$idx, y = -TICK_OUT - 0.6, label = px$raw_tp,
               colour = MARK_COL, size = 3, fontface = "bold", vjust = 1)
  }
  if (nrow(py)) {
    p <- p +
      annotate("rect", ymin = py$idx - 0.5, ymax = py$idx + 0.5,
               xmin = 0.5, xmax = nx + 0.5,
               fill = MARK_COL, alpha = 0.36) +
      annotate("rect", ymin = py$idx - 0.5, ymax = py$idx + 0.5,
               xmin = -TICK_OUT, xmax = -TICK_IN,
               fill = MARK_COL, colour = NA) +
      annotate("text", y = py$idx, x = -TICK_OUT - 0.6, label = py$raw_tp,
               colour = MARK_COL, size = 3, fontface = "bold", hjust = 1)
  }

  n_marked <- nrow(px) + nrow(py)
  cap <- if (n_marked == 0) {
    "No W2 or M2 samples enter this panel - the pooling has no effect here."
  } else {
    paste0(
      "Cyan bands and margin ticks: samples collected at W2, pooled into the ",
      "M1 block (see R/01-data-prepare.R:671-673).\n",
      nrow(px), " marked on x, ", nrow(py), " marked on y. ",
      "No M2 samples enter this panel."
    )
  }

  ## a fixed margin of ~4 tile units holds the tick strip and its label
  mar <- max(4, 0.03 * max(nx, ny))

  p +
    scale_x_continuous(
      breaks = bx$idx, labels = bx$idx_in_block,
      limits = c(-mar, nx + 0.5), expand = expansion(0)
    ) +
    scale_y_continuous(
      breaks = by$idx, labels = by$idx_in_block,
      limits = c(-mar, ny + 0.5), expand = expansion(0)
    ) +
    annotate("text", x = sx$mid, y = ny + 0.5, label = as.character(sx$block),
             vjust = -0.4, size = 3.4, fontface = "bold") +
    annotate("text", y = sy$mid, x = nx + 0.5, label = as.character(sy$block),
             hjust = -0.15, size = 3.4, fontface = "bold", angle = 270) +
    coord_cartesian(clip = "off") +
    labs(x = spec$x_lab, y = spec$y_lab, title = spec$title, caption = cap) +
    guides(fill = guide_colorbar(
      title.position = "top", title.hjust = 0.5,
      barwidth = grid::unit(8, "cm"), barheight = grid::unit(0.45, "cm")
    )) +
    theme_phip() +
    theme(
      legend.position      = "top",
      legend.direction     = "horizontal",
      legend.justification = "center",
      plot.title           = element_text(lineheight = 0.8, size = 15),
      plot.caption         = element_text(hjust = 0, size = 9, lineheight = 1.1),
      legend.box.margin    = margin(b = 6),
      plot.margin          = margin(6, 22, 6, 6),
      text                 = element_text(size = 14),
      axis.text            = element_text(size = 9),
      panel.grid           = element_blank()
    )
}

## -- run over the three panels ------------------------------------------------
axis_rows <- list()
summary_rows <- list()

for (nm in names(panels)) {
  spec <- panels[[nm]]
  if (!file.exists(spec$rds)) {
    stop("missing cached similarity matrix: ", spec$rds,
         "\nrun the corresponding block of R/07-heatmaps.R first", call. = FALSE)
  }
  mat <- readRDS(spec$rds)

  xt <- axis_table(rownames(mat), "x")
  yt <- axis_table(colnames(mat), "y")
  stopifnot(!any(is.na(xt$block)), !any(is.na(yt$block)))

  p <- build_panel(spec, xt, yt, mat)

  ggsave(file.path(out_dir, sprintf("fig3%s_pooling_marked.png", nm)), p,
         width = spec$size[1], height = spec$size[2], units = "cm",
         dpi = 300, bg = "white")
  ggsave(file.path(out_dir, sprintf("fig3%s_pooling_marked.svg", nm)), p,
         width = spec$size[1], height = spec$size[2], units = "cm",
         bg = "white")

  axis_rows[[nm]] <- bind_rows(xt, yt) %>% mutate(panel = nm, .before = 1)

  summary_rows[[nm]] <- bind_rows(xt, yt) %>%
    group_by(panel = nm, axis, block) %>%
    summarise(
      n            = n(),
      n_raw_W2     = sum(raw_tp == "W2"),
      n_raw_M2     = sum(raw_tp == "M2"),
      n_unpooled   = sum(!pooled),
      .groups      = "drop"
    )

  message(sprintf(
    "panel %s: %d x %d | pooled on x: %d | pooled on y: %d",
    nm, nrow(xt), nrow(yt), sum(xt$pooled), sum(yt$pooled)
  ))
}

pooled_samples <- bind_rows(axis_rows) %>%
  filter(pooled) %>%
  transmute(panel, axis, position = idx, block, position_in_block = idx_in_block,
            sample_id, subject_id, dyade, big_group,
            raw_timepoint = raw_tp, timepoint_recoded,
            pooled_into = unname(POOLED_INTO[raw_tp]))

write_csv(pooled_samples, file.path(out_dir, "pooled_samples.csv"))
write_csv(bind_rows(summary_rows), file.path(out_dir, "pooling_summary.csv"))

## -- does the pooling change anything? ----------------------------------------
## For the affected block (BM_M1) compare each sample's mean similarity profile
## between the W2 samples and the true M1 samples, and test the difference by
## permuting the W2 label within the block.
perm_test <- function(v, is_pooled, n_perm = N_PERM) {
  if (sum(is_pooled) == 0 || sum(!is_pooled) == 0) return(NA_real_)
  obs <- mean(v[is_pooled]) - mean(v[!is_pooled])
  k   <- sum(is_pooled)
  d   <- replicate(n_perm, {
    s <- sample.int(length(v), k)
    mean(v[s]) - mean(v[-s])
  })
  (1 + sum(abs(d) >= abs(obs))) / (n_perm + 1)
}

effect_rows <- list()

for (nm in names(panels)) {
  mat <- readRDS(panels[[nm]]$rds)
  xt  <- axis_table(rownames(mat), "x")
  yt  <- axis_table(colnames(mat), "y")

  ## the milk axis is the one carrying a BM_ block; panel a has milk on both,
  ## in which case the matrix is symmetric and the x axis is representative.
  milk_axis <- if (any(grepl("^BM_", xt$block))) "x" else "y"
  mt <- if (milk_axis == "x") xt else yt
  ot <- if (milk_axis == "x") yt else xt

  blk <- mt %>% filter(block == "BM_M1")
  if (!any(blk$pooled)) {
    effect_rows[[nm]] <- tibble(
      panel = nm, comparison = "no pooled samples in panel", n_pooled = 0L,
      n_true_M1 = nrow(blk), mean_pooled = NA_real_, mean_true_M1 = NA_real_,
      difference = NA_real_, perm_p = NA_real_, pooled_pct_rank = NA_character_
    )
    next
  }

  ## A milk sample's similarity profile runs along the opposite axis, so only
  ## ids present there are reachable. In panels b and c that axis is serum, so
  ## the within-BM_M1 comparison simply does not exist for them.
  get_row <- function(sid) if (milk_axis == "x") mat[sid, ] else mat[, sid]
  reachable <- if (milk_axis == "x") colnames(mat) else rownames(mat)

  within_ref <- intersect(blk$sample_id, reachable)
  other_ref  <- ot %>% filter(block != "BM_M1") %>% pull(sample_id) %>%
    intersect(reachable)

  prof <- function(sid, ref) {
    v <- get_row(sid)[ref]
    mean(v[names(v) != sid], na.rm = TRUE)
  }

  comparisons <- list(
    "mean similarity within the BM_M1 block" = within_ref,
    "mean similarity to the other blocks"    = other_ref
  )

  for (cmp in names(comparisons)) {
    ref <- comparisons[[cmp]]
    if (!length(ref)) next
    v <- vapply(blk$sample_id, prof, numeric(1), ref = ref)
    is_p <- blk$pooled
    pr <- vapply(v[is_p], function(x) mean(v[!is_p] < x), numeric(1))

    effect_rows[[paste(nm, cmp)]] <- tibble(
      panel        = nm,
      comparison   = cmp,
      n_pooled     = sum(is_p),
      n_true_M1    = sum(!is_p),
      mean_pooled  = mean(v[is_p]),
      mean_true_M1 = mean(v[!is_p]),
      difference   = mean(v[is_p]) - mean(v[!is_p]),
      perm_p       = perm_test(v, is_p),
      pooled_pct_rank = paste(sprintf("%.0f%%", 100 * pr), collapse = ", ")
    )
  }
}

pooling_effect <- bind_rows(effect_rows) %>%
  mutate(
    note = "perm_p from 10000 label permutations within the BM_M1 block; with 1-2 pooled samples power is minimal, so pooled_pct_rank (percentile of each W2 sample within the true-M1 distribution) is the more informative column"
  )

write_csv(pooling_effect, file.path(out_dir, "pooling_effect.csv"))

print(as.data.frame(pooling_effect[, c("panel", "comparison", "n_pooled",
                                       "mean_pooled", "mean_true_M1",
                                       "difference", "perm_p",
                                       "pooled_pct_rank")]))

message("\nwrote to ", out_dir, ":")
message("  fig3{a,b,c}_pooling_marked.{png,svg}")
message("  pooled_samples.csv, pooling_summary.csv, pooling_effect.csv")
