################################################################################
########################### RICHNESS PLOT FIGURE 1 #############################
################################################################################
source("R/25-utils.R")
library(phiper)
library(phiperio)
library(ggplot2)
library(scales)
library(openxlsx)
library(magrittr)

# create PHIP data object from input data with reproducible seed
withr::with_preserve_seed({
  ps <- convert_standard(
    data_long_path    = "data/phiper_validated_babies_full.parquet",
    sample_id         = "sampleID",
    peptide_id        = "peptideID",
    exist             = "exist",
    fold_change       = "fold_change",
    counts_input      = "input",
    counts_hit        = "count",
    peptide_library   = TRUE,
    materialise_table = TRUE,
    auto_expand       = FALSE,
    n_cores           = 10
  )
})

## computing alpha diversity
## this is the main workhorse for computing the alpha diversity in phiper - it
## does everything, calculate the coefs and absolute richness by group/time and
## combined groups and carries the columns important for later plotting
ranks <- c("peptide_id", "species", "genus", "order")
alpha_df <- compute_alpha(
  ps,
  group_col   = c("big_group", "timepoint_recoded"),
  group_interaction = TRUE,
  ranks       = ranks,
  carry_cols  = c("months_since_birth", "subject_id")
)

# define group-specific knots (months) and colors
group_time_palettes <- list(
  mom_serum = list(
    knots = c(-7, -3, 0),
    cols = c("#F6A1C7", "#E32877", "#8C0303")
  ),
  kid_serum = list(
    # reviewer: I_B (0 m) and I_M3 (6 m) were nearly identical greens; the ramp
    # now spreads in hue and lightness. Kept in sync with combo_pal in
    # R/04-tsne-multiple-groups.R
    knots = c(0, 6, 12),
    cols = c("#D9F0A3", "#56A65C", "#0f9c69")
  ), # "#06402B"
  mom_milk = list(
    knots = c(0, 6, 12, 16),
    cols = c("#7bb3f8", "#0063ab", "#0050a1", "#002765")
  ) # "#372569"
)

# returns df with a new column `point_color` (hex per row)
make_group_time_colors <- function(df,
                                   group_col = "group", # can be NULL now
                                   time_col = "months_since_birth",
                                   palettes = group_time_palettes,
                                   clamp = TRUE,
                                   # choose a palette when group_col is NULL:
                                   palette_if_null = c("auto", "mom_serum", "kid_serum", "mom_milk"),
                                   custom_if_null = NULL # vector of hex OR list(knots, cols)
) {
  palette_if_null <- match.arg(palette_if_null)

  # extract time, robust-ish
  t_raw <- df[[time_col]]
  t_num <- if (is.numeric(t_raw)) t_raw else suppressWarnings(as.numeric(t_raw))

  # ---------- helpers ----------
  build_grad <- function(pal, tt) {
    if (is.null(pal) || is.na(tt)) {
      return(NA_character_)
    }
    rng <- range(pal$knots, finite = TRUE)
    vals <- rescale(pal$knots, to = c(0, 1), from = rng)
    grad <- gradient_n_pal(pal$cols, values = vals)
    ts <- rescale(tt, to = c(0, 1), from = rng)
    if (clamp) ts <- pmin(pmax(ts, 0), 1)
    grad(ts)
  }

  auto_palette_from_range <- function(tt) {
    r <- range(tt, finite = TRUE)
    if (!all(is.finite(r))) r <- c(0, 1)
    if (r[2] <= 0) {
      return(palettes$mom_serum)
    }
    if (r[1] >= 0 && r[2] <= 12) {
      return(palettes$kid_serum)
    }
    if (r[1] >= 0 && r[2] > 12) {
      return(palettes$mom_milk)
    }
    # spans negative->positive: stitch through 0
    if (r[2] <= 12) {
      list(
        knots = c(palettes$mom_serum$knots, palettes$kid_serum$knots[-1]),
        cols  = c(palettes$mom_serum$cols, palettes$kid_serum$cols[-1])
      )
    } else {
      list(
        knots = c(palettes$mom_serum$knots, palettes$mom_milk$knots[-1]),
        cols  = c(palettes$mom_serum$cols, palettes$mom_milk$cols[-1])
      )
    }
  }

  make_from_hex_vec <- function(tt, cols) {
    r <- range(tt, finite = TRUE)
    if (!all(is.finite(r))) r <- c(0, 1)
    list(knots = seq(r[1], r[2], length.out = length(cols)), cols = cols)
  }

  # ---------- main logic ----------
  if (is.null(group_col)) {
    # pick the single palette
    pal_single <-
      if (!is.null(custom_if_null)) {
        if (is.list(custom_if_null)) custom_if_null else make_from_hex_vec(t_num, custom_if_null)
      } else if (palette_if_null == "auto") {
        auto_palette_from_range(t_num)
      } else {
        palettes[[palette_if_null]]
      }

    df$point_color <- vapply(t_num, function(tt) build_grad(pal_single, tt), character(1))
    return(df)
  }

  # with groups: use the per-group palettes as before
  g <- df[[group_col]]
  df$point_color <- mapply(function(grp, tt) build_grad(palettes[[as.character(grp)]], tt),
                           g, t_num,
                           USE.NAMES = FALSE
  )
  df
}

################################################################################
######################### PLOTTING #############################################
################################################################################
# i plot it using the phiper function plot_alpha_diversity; it is not finished
# and is a dev-version, actually as the whole package, cause i didnt have time
# to finish it...; but nvm it actually works for now, the user interface is only
# not the best

set.seed(14082025)

# richness + GAM smooth
p1 <- alpha_df %>%
  plot_alpha_diversity(
    metric          = "richness",
    group_col       = "big_group",
    rank_col        = "rank",
    filter_ranks    = "peptide_id",
    time_col        = "months_since_birth",
    continuous_mode = "gam",
    gam_k           = 9,
    ci_method       = "bootstrap",
    ci_level        = 0.95,
    boot_R          = 5000,
    boot_seed       = 2137,
    boot_progress   = TRUE,
    ci_fill         = "grey10",
    ci_alpha        = 0.30,
    point_alpha     = 0.0
  ) +
  theme(
    text = element_text(family = "monte", size = 20),
    legend.position = "top", # move it above the plot
    legend.box = "horizontal", # keep items in a row
    legend.margin = margin(b = -5), # fine-tune spacing) +
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 15),
    axis.title.y = element_text(lineheight = 0.33, hjust = 0.5),
    plot.margin = margin(t = 7, r = 3, b = 8, l = 9)
  ) +
  scale_colour_manual(
    name = "Group",
    labels = c("Kid serum", "Mom milk", "Mom serum"),
    values = c("#68a689", "#07338c", "#8c0303"),
    # document the shape coding on the keys: circle / triangle / square,
    # in the same order as the labels above
    guide = guide_legend(
      override.aes = list(shape = c(16, 17, 15), alpha = 1, size = 3)
    )
  ) +
  ylim(0, 2260) +
  scale_x_continuous(breaks = seq(-8, 16, 2)) +
  ylab("Number of enriched\n peptides per subject") +
  xlab("Months since birth") +
  geom_vline(xintercept = 4, color = "red", linewidth = 1, linetype = "dashed") +
  annotate(
    geom = "text", x = -5.8, y = 1900, label = "M_P12", size = 4,
    family = "monte"
  ) +
  annotate(
    geom = "text", x = -2.2, y = 2100, label = "M_P28", size = 4,
    family = "monte"
  ) +
  annotate(
    geom = "text", x = 1.4, y = 550, label = "M_B/I_B", size = 4,
    family = "monte"
  ) +
  annotate(
    geom = "text", x = 0.9, y = 2150, label = "BM_M1", size = 4,
    family = "monte"
  ) +
  annotate(
    geom = "text", x = 3, y = 2225, label = "BM_M3", size = 4,
    family = "monte"
  ) +
  annotate(
    geom = "text", x = 6, y = 2250, label = "BM_M6", size = 4,
    family = "monte"
  ) +
  annotate(
    geom = "text", x = 12, y = 2050, label = "BM_M12", size = 4,
    family = "monte"
  ) +
  annotate(
    geom = "text", x = 5.1, y = 600, label = "I_M3", size = 4,
    family = "monte"
  ) +
  annotate(
    geom = "text", x = 14.1, y = 850, label = "I_M12", size = 4,
    family = "monte"
  )

# make colored points
pts <- alpha_df$big_group %>%
  dplyr::filter(rank == "peptide_id") %>%
  make_group_time_colors(
    group_col = "big_group",
    time_col = "months_since_birth"
  )

# overlay with a separate color scale just for points
# reviewer: mother serum as squares, breast milk as triangles, infant serum
# keeps the circles
p_colored <- p1 +
  ggnewscale::new_scale_color() +
  geom_point(
    data = pts,
    aes(x = months_since_birth, y = richness, color = point_color,
        shape = big_group),
    size = 1.6, alpha = 0.7, inherit.aes = FALSE, show.legend = FALSE
  ) +
  scale_color_identity() +
  scale_shape_manual(
    values = c(kid_serum = 16, mom_milk = 17, mom_serum = 15),
    guide = "none"
  )

ggsave("results/other_plots/panel1d_richness_final.svg",
       plot = p_colored,
       height = 10,
       width = 28, units = "cm", dpi = 300, bg = "white"
)

# ---- Source Data (Nature Medicine): Fig 1e ----------------------------------
# GAM fit + bootstrap band (layer 3 of p1 carries .x/.y/lwr/upr) and the
# per-sample points; no identifiers, months rounded to 0.1
sd_dir <- "review_round2/source_data/panels"
dir.create(sd_dir, recursive = TRUE, showWarnings = FALSE)
sd_gam <- p1$layers[[3]]$data
write.csv(data.frame(group = sd_gam$big_group, months_since_birth = round(sd_gam$.x, 3),
                     gam_fit = round(sd_gam$.y, 2), ci95_lower = round(sd_gam$lwr, 2),
                     ci95_upper = round(sd_gam$upr, 2)),
          file.path(sd_dir, "Fig1e_gam.csv"), row.names = FALSE)
sd_pts <- pts[order(pts$big_group, pts$months_since_birth, pts$richness), ]
write.csv(data.frame(group = sd_pts$big_group, months_since_birth = round(sd_pts$months_since_birth, 1),
                     n_bound_peptides = sd_pts$richness),
          file.path(sd_dir, "Fig1e_points.csv"), row.names = FALSE)

################################################################################
################## SAME PANEL, EXACT BREAST MILK COLLECTION DATES ##############
################################################################################
# In the panel above the breast milk samples sit at their nominal timepoint
# (W2 = 0.5, M1 = 1, M2 = 2, M3 = 3, M6 = 6, M12 = 12 months) because we have no
# exact collection date for the serum samples, hence no shared calendar anchor.
# We now have exact collection datetimes for the milk samples
# (data/breastmilk_dates_collection.xlsx, sheet "breastmilk_ids": 265 of the 266
# samples across 105 mothers; the M6 sample of subject xxxxxx carries the text
# "NA" and stays at its nominal month, see the is.na() guard below).
#
# Same trick as for the serum samples: per mother, her EARLIEST dated milk sample
# is pinned at its nominal age and every later sample is placed at that anchor
# plus the exact elapsed time. So the spacing *within* a mother becomes exact
# while the absolute age of her whole trajectory stays nominal -- this does not
# turn the x axis into exact ages. months_since_birth counts 30-day months
# (mom_serum -1.5 is exactly 45 days), so days are divided by 30 to match.
library(dplyr)
library(readxl)

# col_types is not optional here: one cell of the datetime column holds the text
# "NA", which makes readxl coerce the whole column to character and hand back the
# raw Excel serial numbers as strings. Forcing "date" parses the real datetimes
# and yields NA for that one cell (readxl warns about it, which is expected).
bm_dates <- read_excel(
  "data/breastmilk_dates_collection.xlsx",
  sheet = "breastmilk_ids",
  col_types = c("text", "text", "text", "date")
) %>%
  select(sample_id = phipseq_id, collection_datetime = collectiond_datetime)

# subject_id + nominal month per milk sample, straight from the sample metadata
bm_nominal <- readr::read_csv("data/sample_metadata.csv", show_col_types = FALSE) %>%
  filter(big_group == "mom_milk") %>%
  select(sample_id, subject_id, months_since_birth)

# anchor each mother at the nominal age of her earliest dated sample
bm_exact <- bm_nominal %>%
  inner_join(bm_dates, by = "sample_id") %>%
  group_by(subject_id) %>%
  arrange(collection_datetime, .by_group = TRUE) %>%
  mutate(
    months_exact = first(months_since_birth) +
      as.numeric(
        difftime(collection_datetime, first(collection_datetime), units = "days")
      ) / 30
  ) %>%
  ungroup() %>%
  select(subject_id, months_since_birth, months_exact)

# patch a COPY of the alpha table so the panel above keeps its nominal x axis.
# only the mom_milk rows move, and only on the `big_group` element -- the
# `big_group * timepoint_recoded` element feeds the LMM and the mean/sd summary
# further down, which stay on nominal timepoints.
# (subject_id, months_since_birth) is unique across all 266 milk samples.
alpha_df_bm <- alpha_df
alpha_df_bm$big_group <- alpha_df_bm$big_group %>%
  left_join(bm_exact, by = c("subject_id", "months_since_birth")) %>%
  mutate(
    months_since_birth = ifelse(
      big_group == "mom_milk" & !is.na(months_exact),
      months_exact,
      months_since_birth
    )
  ) %>%
  select(-months_exact)

set.seed(14082025)

# identical to p1 above, only the data differ: the mom_milk GAM is refit on the
# exact x, mom_serum and kid_serum are untouched
p1_bm <- alpha_df_bm %>%
  plot_alpha_diversity(
    metric          = "richness",
    group_col       = "big_group",
    rank_col        = "rank",
    filter_ranks    = "peptide_id",
    time_col        = "months_since_birth",
    continuous_mode = "gam",
    gam_k           = 9,
    ci_method       = "bootstrap",
    ci_level        = 0.95,
    boot_R          = 5000,
    boot_seed       = 2137,
    boot_progress   = TRUE,
    ci_fill         = "grey10",
    ci_alpha        = 0.30,
    point_alpha     = 0.0
  ) +
  theme(
    text = element_text(family = "monte", size = 20),
    legend.position = "top",
    legend.box = "horizontal",
    legend.margin = margin(b = -5),
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 15),
    axis.title.y = element_text(lineheight = 0.33, hjust = 0.5),
    plot.margin = margin(t = 7, r = 3, b = 8, l = 9)
  ) +
  scale_colour_manual(
    name = "Group",
    labels = c("Kid serum", "Mom milk", "Mom serum"),
    values = c("#68a689", "#07338c", "#8c0303"),
    guide = guide_legend(
      override.aes = list(shape = c(16, 17, 15), alpha = 1, size = 3)
    )
  ) +
  ylim(0, 2260) +
  scale_x_continuous(breaks = seq(-8, 16, 2)) +
  ylab("Number of enriched\n peptides per subject") +
  xlab("Months since birth") +
  geom_vline(xintercept = 4, color = "red", linewidth = 1, linetype = "dashed") +
  annotate(
    geom = "text", x = -5.8, y = 1900, label = "M_P12", size = 4,
    family = "monte"
  ) +
  annotate(
    geom = "text", x = -2.2, y = 2100, label = "M_P28", size = 4,
    family = "monte"
  ) +
  annotate(
    geom = "text", x = 1.4, y = 550, label = "M_B/I_B", size = 4,
    family = "monte"
  ) +
  annotate(
    geom = "text", x = 0.9, y = 2150, label = "BM_M1", size = 4,
    family = "monte"
  ) +
  annotate(
    geom = "text", x = 3, y = 2225, label = "BM_M3", size = 4,
    family = "monte"
  ) +
  annotate(
    geom = "text", x = 6, y = 2250, label = "BM_M6", size = 4,
    family = "monte"
  ) +
  annotate(
    geom = "text", x = 12, y = 2050, label = "BM_M12", size = 4,
    family = "monte"
  ) +
  annotate(
    geom = "text", x = 5.1, y = 600, label = "I_M3", size = 4,
    family = "monte"
  ) +
  annotate(
    geom = "text", x = 14.1, y = 850, label = "I_M12", size = 4,
    family = "monte"
  )

pts_bm <- alpha_df_bm$big_group %>%
  dplyr::filter(rank == "peptide_id") %>%
  make_group_time_colors(
    group_col = "big_group",
    time_col = "months_since_birth"
  )

p_colored_bm <- p1_bm +
  ggnewscale::new_scale_color() +
  geom_point(
    data = pts_bm,
    aes(x = months_since_birth, y = richness, color = point_color,
        shape = big_group),
    size = 1.6, alpha = 0.7, inherit.aes = FALSE, show.legend = FALSE
  ) +
  scale_color_identity() +
  scale_shape_manual(
    values = c(kid_serum = 16, mom_milk = 17, mom_serum = 15),
    guide = "none"
  )

ggsave("results/other_plots/panel1d_richness_exactBMdates.svg",
       plot = p_colored_bm,
       height = 10,
       width = 28, units = "cm", dpi = 300, bg = "white"
)

################################################################################
################################ STABPLOT ######################################
################################################################################
# compute_repertoire_stability() and .bootstrap_gam_one() are no longer in the
# phiper package; they live in R/25-utils.R, already sourced at the top of this file.

set.seed(14082025)

## create phip_data PREDICTS; MAY BLOW UP YOUR RAM IF YOU HAVE LOWER THAN 64GB
withr::with_preserve_seed({
  ps1 <- convert_standard(
    data_long_path = "peptides_joined.parquet",
    peptide_library = TRUE,
    subject_id = "SUBJECTID",
    sample_id = "sample_id",
    peptide_id = "peptide_name",
    fold_change = "fold_change",
    timepoint = "timepoint",
    materialise_table = TRUE,
    auto_expand = TRUE,
    n_cores = 12
  )
})

# add binary exist columns + filter only to the healthy adults
ps1 <- add_exist(ps1)
ps1 %<>% filter(GROUP == "Healthy controls")

# 1) compute kulczynski for babies data
stab_df <- compute_repertoire_stability(
  x = ps_merged_box_bin,
  group_col = "big_group",
  time_col = "months_since_birth",
  similarity = "kulczynski",
  drop_self = TRUE
)

# 1) compute kulczynski for PREDICTS data
stab_df2 <- compute_repertoire_stability(
  x = ps1,
  group_col = NULL,
  time_col = "timepoint",
  similarity = "kulczynski",
  drop_self = TRUE
)

# get the marker tables
df <- tibble::as_tibble(stab_df)
marker_tbl <- attr(stab_df, "baseline_marker", exact = TRUE)
drop_self <- isTRUE(attr(stab_df, "drop_self", exact = TRUE))

# block the group levels
grp_levels <- unique(df$group)
df$group <- factor(df$group, levels = grp_levels)
if (is.data.frame(marker_tbl) && nrow(marker_tbl)) {
  marker_tbl$group <- factor(marker_tbl$group, levels = grp_levels)
}

# --- bootstrap GAM per group: k=9, R=500, level=0.95, seed=2137 ---------------
## helper
preds <- split(df, df$group) |>
  purrr::map_dfr(function(d) {
    out <- .bootstrap_gam_one(
      as.data.frame(d),
      xvar = "time",
      yvar = "similarity",
      k_req = 9,
      R = 5000,
      level = 0.95,
      seed = 2137,
      progress = TRUE,
      nonneg = TRUE
    )
    out$group <- unique(d$group)
    out
  })
preds$group <- factor(preds$group, levels = grp_levels)
preds$.grp <- preds$group

# marker fill colors (unnamed -> map to levels)
# its not important anymore, as sasha wanted the markers removed
marker_fill_colors <- c("#07338c", "#8c0303", "#68a689")
if (length(marker_fill_colors) == length(grp_levels) &&
    is.null(names(marker_fill_colors))) {
  names(marker_fill_colors) <- grp_levels
}

# --- final ggplot --------------------------------------------------------------
p_stab <- ggplot() +
  # in this setting we do not draw points (point_alpha = 0)
  geom_ribbon(
    data = preds,
    aes(x = .data$.x, ymin = .data$lwr, ymax = .data$upr, group = .data$.grp),
    fill = "grey40", alpha = 0.30, colour = NA, inherit.aes = FALSE
  ) +
  geom_line(
    data = preds,
    aes(x = .data$.x, y = .data$.y, color = .data$group, group = .data$.grp),
    linewidth = 1
  ) +
  labs(color = "Group") +
  theme_phip() +
  # baseline markers with custom fills
  (if (isTRUE(drop_self) && is.data.frame(marker_tbl) && nrow(marker_tbl)) ggnewscale::new_scale_fill() else NULL) +
  (if (isTRUE(drop_self) && is.data.frame(marker_tbl) && nrow(marker_tbl) && FALSE) {
    geom_point(
      data = marker_tbl,
      aes(x = .data$x_marker, y = .data$y_marker, fill = .data$group),
      shape = 21, size = 2.5, stroke = 0.6, colour = "black",
      inherit.aes = FALSE, show.legend = FALSE
    )
  } else {
    NULL
  }) +
  (if (isTRUE(drop_self) && is.data.frame(marker_tbl) && nrow(marker_tbl)) {
    scale_fill_manual(values = marker_fill_colors, guide = "none")
  } else {
    NULL
  }) +
  coord_cartesian(ylim = c(0, 1)) +
  # scale_x_continuous(breaks = seq(-8, 16, 2)) +
  ylab("Repertoire stability (Kulczynski)") +
  xlab("Time since baseline (months)") +
  scale_colour_manual(
    name = "Group",
    labels = c("Kid serum", "Mom milk", "Mom serum"),
    values = c(
      "mom_serum" = "#8c0303",
      "mom_milk" = "#07338c",
      "kid_serum" = "#68a689"
    )
  )

# 1) years -> months
df2 <- stab_df2 %>%
  transmute(
    subject_id,
    group = "all",
    time = (as.numeric(time) * 12) + 16,
    similarity
  )

# 2) Bootstrap GAM df2
preds2 <- .bootstrap_gam_one(
  as.data.frame(df2),
  xvar = "time",
  yvar = "similarity",
  k_req = 9,
  R = 5000,
  level = 0.95,
  seed = 2137,
  progress = TRUE,
  nonneg = TRUE
)

# 3) overlay on the same plot: gray ribbon + black dashed line
p_stab2 <- p_stab +
  ggplot2::geom_ribbon(
    data = preds2,
    ggplot2::aes(x = .x, ymin = lwr, ymax = upr),
    inherit.aes = FALSE,
    fill = "grey40", alpha = 0.20
  ) +
  ggplot2::geom_line(
    data = preds2,
    ggplot2::aes(x = .x, y = .y, linetype = "Overall (df2)"),
    inherit.aes = FALSE,
    linewidth = 1.2,
    color = "#9a37de",
    alpha = 0.75
  ) +
  ggplot2::scale_linetype_manual(
    name = NULL,
    values = c("Overall (df2)" = "longdash"),
    labels = "Healthy adults"
  ) #+
# scale_x_break(c(-9.5 * 12 + 16, -4.5 * 12 + 16))

p_stab3 <- p_stab2 +
  ggplot2::geom_vline(
    xintercept = -104,
    linetype = "dotted",
    linewidth = 1,
    alpha = 0.6,
    color = "#9a37de"
  ) +
  ggplot2::geom_vline(
    xintercept = -6,
    linetype = "dotted",
    linewidth = 1,
    alpha = 0.6,
    color = "#8c0303"
  ) +
  ggplot2::geom_vline(
    xintercept = 0.5,
    linetype = "dotted",
    linewidth = 1,
    alpha = 0.6,
    color = "#07338c"
  ) +
  ggplot2::geom_vline(
    xintercept = 0,
    linetype = "dotted",
    linewidth = 1,
    alpha = 0.6,
    color = "#68a689"
  ) +
  ggplot2::scale_x_continuous(
    limits = c(-106, 17),
    breaks = c(-104, -32, seq(-10, 16, 2)),
    minor_breaks = NULL
  ) +
  ggbreak::scale_x_break(
    c(-103, -33, -31, -9),
    scales = "fixed",
    space  = 0.02
  ) +
  ggplot2::theme(panel.grid.minor.x = ggplot2::element_blank())

# --- 1) POINTS for stab_df (3 groups) -----------------------------------------
pts1 <- stab_df %>%
  make_group_time_colors(group_col = "group", time_col = "time")

p_stab4 <- p_stab3 +
  ggnewscale::new_scale_color() +
  geom_point(
    data = pts1,
    aes(x = time, y = similarity, color = point_color),
    size = 1.4, alpha = 0.5, inherit.aes = FALSE, show.legend = FALSE
  ) +
  scale_color_identity()

pts2 <- stab_df2 %>%
  mutate(time2 = time * 12 + 16) %>%
  make_group_time_colors(
    group_col = NULL,
    time_col = "time2",
    custom_if_null = c("#e0087f", "#e0087f", "#d037de", "#9a37de")
  )

p_stab5 <- p_stab4 +
  ggnewscale::new_scale_color() +
  geom_jitter(
    data = pts2, width = 0.30,
    aes(x = time2, y = similarity, color = point_color),
    size = 1.4, alpha = 0.30, inherit.aes = FALSE, show.legend = FALSE
  ) +
  scale_color_identity() +
  guides(
    colour = guide_legend(
      nrow = 1, byrow = TRUE,
      keywidth = unit(0.1, "cm"),
      keyheight = unit(0.9, "cm"),
      override.aes = list(linewidth = 3)
    )
  ) +
  annotate(
    geom = "text", label = "Adults\n baseline", x = -104, y = 0.1,
    size = 12, color = "#9a37de", family = "monte", fontface = "bold",
    lineheight = 0.35
  ) +
  annotate(
    geom = "text", label = "Mom serum\n baseline", x = -7.5, y = 0.1,
    size = 12, color = "#8c0303", family = "monte", fontface = "bold",
    lineheight = 0.35
  ) +
  annotate(
    geom = "text", label = "Kid serum\n baseline", x = -1.5, y = 0.1,
    size = 12, color = "#68a689", family = "monte", fontface = "bold",
    lineheight = 0.35
  ) +
  annotate(
    geom = "text", label = "Mom milk\n baseline", x = 1.8, y = 0.1,
    size = 12, color = "#07338c", family = "monte", fontface = "bold",
    lineheight = 0.35
  ) +
  annotate(
    geom = "text", x = -32, y = 0.935, label = "Adults after\n 6 years",
    size = 10, lineheight = 0.35, fontface = "bold",
    family = "monte"
  ) +
  annotate(
    geom = "text", x = -8, y = 0.92, label = "Adults after\n 8 years",
    size = 10, lineheight = 0.35, fontface = "bold",
    family = "monte"
  ) +
  annotate(
    geom = "text", x = 16, y = 0.835, label = "Adults after\n 10 years",
    size = 10, lineheight = 0.35, fontface = "bold",
    family = "monte"
  ) +
  theme(
    axis.text.x.top = element_blank(),
    axis.ticks.x.top = element_blank(),
    axis.title.x.top = element_blank(),
    axis.line.x.top = element_blank(),
    legend.title = element_text(size = 55),
    legend.text = element_text(size = 50),
    legend.spacing.x = grid::unit(0.1, "cm"),
    legend.spacing.y = grid::unit(0.06, "cm"),
    legend.key.width = grid::unit(1.1, "cm"),
    legend.key.height = grid::unit(0.6, "cm"),
    legend.box.spacing = grid::unit(0.08, "cm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.position = "top",
    text = element_text(family = "monte", size = 55),
    axis.title.y = element_text(
      margin = margin(r = -1.7, unit = "lines"),
      lineheight = 0.01,
      hjust = 0.33,
      vjust = 3.2
    ),
    axis.title.x = element_text(
      margin = margin(
        t = -1.3,
        b = 0.2,
        unit = "lines"
      ),
      vjust = 0.12,
      hjust = 0.57
    )
  )

ggsave("results/stab-rich_plots/stability_natmed_final.png",
       height = 20, width = 40, units = "cm", dpi = 300, bg = "white"
)
ggsave("results/stab-rich_plots/stability_natmed_legend.png",
       height = 15, width = 60, units = "cm", dpi = 300, bg = "white"
)

###############################################################################
############################ BETA DIVERSITY TO SHARE ###########################
################################################################################
library(lme4)
library(emmeans)
library(dplyr)
library(readxl)

# filter to peptide_id rank (same level as in plot)
df_pep <- alpha_df$`big_group * timepoint_recoded` %>%
  filter(rank == "peptide_id")

# fit LMM: group × timepoint interaction, subject as random effect
fit <- lmer(
  richness ~ phip_interaction + (1 | subject_id),
  data = df_pep
)

# all pairwise comparisons of big_group × timepoint_recoded cells
em <- emmeans(fit, ~ phip_interaction)
x <- pairs(em, adjust = "BH")  # or "bonferroni", "fdr", etc.
write.xlsx(x, "results/alpha_mixed_model.xlsx")

################################################################################
######################## MEAN / SD OF ENRICHED PEPTIDES ########################
################################################################################
# Summary of enriched peptides per subject used in the figure 1 legend.
# - pooled: mean +/- sd pooled across all timepoints within a big_group
# - by_tp : mean +/- sd per big_group x timepoint_recoded cell
library(dplyr)
pep_df <- alpha_df$`big_group` %>%
  dplyr::filter(rank == "peptide_id")

summary_pooled <- pep_df %>%
  dplyr::group_by(big_group) %>%
  dplyr::summarise(
    n    = dplyr::n(),
    mean = round(mean(richness, na.rm = TRUE), 2),
    sd   = round(sd(richness, na.rm = TRUE), 2),
    .groups = "drop"
  )

pep_df2 <- alpha_df$`big_group * timepoint_recoded` %>%
  dplyr::filter(rank == "peptide_id")

summary_by_tp <- pep_df2 %>%
  dplyr::group_by(phip_interaction) %>%
  dplyr::summarise(
    n    = dplyr::n(),
    mean = round(mean(richness, na.rm = TRUE), 2),
    sd   = round(sd(richness, na.rm = TRUE), 2),
    .groups = "drop"
  )

print(as.data.frame(summary_pooled))
print(as.data.frame(summary_by_tp))
