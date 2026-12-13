#!/usr/bin/env Rscript
################################################################################
##### KULCZYNSKI STABILITY I_B vs I_M12, SPLIT BY DELTA SPECIES SIGN ###########
################################################################################
## Question: is the I_B -> I_M12 repertoire stability carried by the species
## that DELTA finds enriched at birth, or by those enriched at 12 months?
##
## Design
##   1. Take the DELTA table for kid_serum_T2 vs kid_serum_T8 (= I_B vs I_M12)
##      and keep `rank == "species"` only. Coarser ranks are dropped on purpose:
##      annotations nest, so a peptide can sit under a positive phylum and a
##      negative species at the same time. One species per peptide means the
##      two peptide sets below are disjoint by construction.
##   2. Split those species by the sign of T_obs_stand. T_obs_stand > 0 means
##      "more in group1", and group1 here is kid_serum_T2, so
##          positive -> enriched at I_B          negative -> enriched at I_M12
##      No significance filter: every species row is used.
##   3. Recompute the Kulczynski similarity between each subject's I_B and I_M12
##      repertoire three times - over all peptides, over the positive-species
##      peptides, over the negative-species peptides.
##   4. Plot the three as a Figure 2h style violin + box + points panel.
##
## The "all peptides" box is the reference: it is the same quantity as the
## I_B vs I_M12 box of Figure 2h (R/07-heatmaps.R:1026-1245), computed on the
## same 65 subject pairs, so the two should agree. The script checks this
## against results/other_plots/ only implicitly - see the console summary.
##
## Input is results/results/kid_serum_T2_vs_kid_serum_T8/*_data.rds, the exact
## frame R/03-analysis.R handed to compute_delta(). Using it rather than the
## parquet guarantees the same 65 subjects and the same 97,866 peptide universe
## the DELTA statistics were computed on.
##
## Kulczynski is the phiper formula, copied from R/07-heatmaps.R:1166-1168:
##     0.5 * (a/(a+b) + a/(a+c))
##     a = |I_B ∩ I_M12|   b = |I_B \ I_M12|   c = |I_M12 \ I_B|
## restricted to the peptide subset. Peptides absent at both timepoints add to
## none of a, b, c, so subsetting only ever removes informative peptides.
##
## Environment: phiper 0.4.2 (default library) - the only phiper call is
## theme_phip(). Runs in ~1 min, no cluster needed.
##
## Output: review/kulczynski_6c_natmed/
##   kulczynski_species_signed.svg / .png   the panel
##   kulczynski_per_subject.csv             65 subjects x 3 categories
##   kulczynski_stats.csv                   per-category summary + paired tests
##   species_sign_assignment.csv            species, T_obs_stand, sign, n peptides
################################################################################

library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(ggsignif)
library(phiper)

set.seed(1234)

CMP      <- "kid_serum_T2_vs_kid_serum_T8"
CMP_DIR  <- file.path("results/results", CMP)
OUT_DIR  <- "review/kulczynski_6c_natmed"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# theme_phip() hardcodes base_family = "Montserrat", installed under
# ~/.local/share/fonts/montserrat/ and resolved natively by systemfonts.
#
# phiper's .onLoad turns showtext on, and showtext must be turned back off here.
# Two reasons: it drops the underscore glyph in multi-line axis labels (so
# "T_obs_stand" renders as "T obs stand"), and it outlines all text to <path> in
# the SVG, which makes the file useless for the Inkscape assembly under
# main_figures/. With it off, ragg and svglite hit systemfonts directly and the
# SVG keeps real, editable <text> elements.
showtext::showtext_auto(FALSE)

stopifnot(nrow(systemfonts::system_fonts()[
  systemfonts::system_fonts()$family == "Montserrat", ]) > 0)

################################################################################
### 1. SPECIES SPLIT BY SIGN OF T_obs_stand ####################################
################################################################################

delta <- read.csv(
  file.path(CMP_DIR, "DELTA_framework", "delta_table_fdr.csv"),
  stringsAsFactors = FALSE
)

stopifnot(
  unique(delta$group1) == "kid_serum_T2",
  unique(delta$group2) == "kid_serum_T8"
)

species_tbl <- delta %>%
  filter(rank == "species") %>%
  transmute(
    species     = feature,
    T_obs_stand = T_obs_stand,
    p_perm      = p_perm,
    p_adj_bh    = p_adj_bh,
    n_peptides_used = n_peptides_used,
    sign        = if_else(T_obs_stand > 0, "positive", "negative")
  )

# one row per species, and no zeros to assign a side to
stopifnot(
  !anyDuplicated(species_tbl$species),
  all(species_tbl$T_obs_stand != 0)
)

message(sprintf(
  "species tested: %d  (positive/at I_B: %d, negative/at I_M12: %d)",
  nrow(species_tbl), sum(species_tbl$sign == "positive"),
  sum(species_tbl$sign == "negative")
))

################################################################################
### 2. PEPTIDE ASSIGNMENT ######################################################
################################################################################

peplib <- readRDS("results/peptide_library.rds")
peplib$peptide_id <- as.character(peplib$peptide_id)

dat <- readRDS(file.path(CMP_DIR, paste0(CMP, "_data.rds")))
dat$peptide_id <- as.character(dat$peptide_id)

universe <- sort(unique(dat$peptide_id))

pep_species <- peplib %>%
  filter(peptide_id %in% universe) %>%
  transmute(peptide_id, species = as.character(species))

stopifnot(nrow(pep_species) == length(universe))

pep_sign <- pep_species %>%
  left_join(species_tbl %>% select(species, sign), by = "species") %>%
  mutate(sign = replace_na(sign, "untested"))

# the three peptide sets, long form: "all" holds the whole universe, the two
# signed sets are disjoint, and peptides whose species was not tested (or is
# NA in the library) appear only under "all"
pep_sets <- bind_rows(
  tibble(peptide_id = universe,                                  category = "all"),
  tibble(peptide_id = pep_sign$peptide_id[pep_sign$sign == "positive"], category = "positive"),
  tibble(peptide_id = pep_sign$peptide_id[pep_sign$sign == "negative"], category = "negative")
)

set_sizes <- pep_sets %>% count(category, name = "n_peptides")

stopifnot(
  length(intersect(
    pep_sign$peptide_id[pep_sign$sign == "positive"],
    pep_sign$peptide_id[pep_sign$sign == "negative"]
  )) == 0L
)

message(sprintf(
  "peptides: universe %d | positive %d | negative %d | untested %d (in 'all' only, %d with NA species)",
  length(universe),
  sum(pep_sign$sign == "positive"),
  sum(pep_sign$sign == "negative"),
  sum(pep_sign$sign == "untested"),
  sum(is.na(pep_sign$species))
))

################################################################################
### 3. KULCZYNSKI PER SUBJECT PER PEPTIDE SET ##################################
################################################################################

# per subject x peptide: present at I_B, present at I_M12
pairs_tbl <- dat %>%
  filter(exist == 1L) %>%
  distinct(subject_id, peptide_id, group_char) %>%
  mutate(tp = if_else(group_char == "kid_serum_T2", "I_B", "I_M12")) %>%
  group_by(subject_id, peptide_id) %>%
  summarise(
    in_b   = any(tp == "I_B"),
    in_m12 = any(tp == "I_M12"),
    .groups = "drop"
  )

subjects <- sort(unique(dat$subject_id))

kulczynski_tbl <- pairs_tbl %>%
  inner_join(pep_sets, by = "peptide_id", relationship = "many-to-many") %>%
  group_by(subject_id, category) %>%
  summarise(
    a = sum(in_b & in_m12),
    n_b   = sum(in_b),
    n_m12 = sum(in_m12),
    .groups = "drop"
  ) %>%
  # a subject with no hit at all in a set produces no rows above; make it explicit
  complete(
    subject_id = subjects,
    category   = unique(pep_sets$category),
    fill = list(a = 0L, n_b = 0L, n_m12 = 0L)
  ) %>%
  mutate(
    similarity = if_else(
      n_b > 0L & n_m12 > 0L,
      0.5 * (a / n_b + a / n_m12),
      NA_real_
    )
  )

n_undef <- kulczynski_tbl %>%
  filter(is.na(similarity)) %>%
  count(category, name = "n_undefined")

if (nrow(n_undef)) {
  message("subjects with an undefined coefficient (empty repertoire on one side):")
  print(as.data.frame(n_undef))
}

################################################################################
### 4. STATISTICS ##############################################################
################################################################################

cat_levels <- c("all", "positive", "negative")

cat_labels <- set_sizes %>%
  mutate(
    label = case_when(
      category == "all"      ~ sprintf("All peptides\nno subsetting\n%s peptides", format(n_peptides, big.mark = ",")),
      category == "positive" ~ sprintf("T_obs_stand > 0\nenriched at I_B\n%s peptides", format(n_peptides, big.mark = ",")),
      category == "negative" ~ sprintf("T_obs_stand < 0\nenriched at I_M12\n%s peptides", format(n_peptides, big.mark = ","))
    )
  )

d_plot <- kulczynski_tbl %>%
  filter(!is.na(similarity)) %>%
  mutate(category = factor(category, levels = cat_levels))

summary_tbl <- d_plot %>%
  group_by(category) %>%
  summarise(
    n       = dplyr::n(),
    mean    = mean(similarity),
    sd      = sd(similarity),
    median  = median(similarity),
    q25     = quantile(similarity, 0.25),
    q75     = quantile(similarity, 0.75),
    min     = min(similarity),
    max     = max(similarity),
    .groups = "drop"
  ) %>%
  left_join(set_sizes, by = "category")

print(as.data.frame(summary_tbl))

# paired Wilcoxon signed-rank: the same subjects carry all three coefficients
comps <- list(
  c("all", "positive"),
  c("all", "negative"),
  c("positive", "negative")
)

wide <- d_plot %>%
  select(subject_id, category, similarity) %>%
  pivot_wider(names_from = category, values_from = similarity)

test_tbl <- purrr::map_dfr(comps, function(cc) {
  ok <- !is.na(wide[[cc[1]]]) & !is.na(wide[[cc[2]]])
  x  <- wide[[cc[1]]][ok]
  y  <- wide[[cc[2]]][ok]
  tt <- suppressWarnings(wilcox.test(x, y, paired = TRUE))
  tibble(
    group_a     = cc[1],
    group_b     = cc[2],
    n_pairs     = sum(ok),
    median_a    = median(x),
    median_b    = median(y),
    median_diff = median(y - x),
    V           = unname(tt$statistic),
    p           = tt$p.value
  )
}) %>%
  mutate(p_adj = p.adjust(p, method = "BH"))

print(as.data.frame(test_tbl))

p_stars <- function(p) {
  ifelse(p <= 0.001, "***", ifelse(p <= 0.01, "**", ifelse(p <= 0.05, "*", "ns")))
}

################################################################################
### 5. FIGURE 2h STYLE PANEL ###################################################
################################################################################

pal <- c(all = "#1c6c4c", positive = "#f5335d", negative = "#00bfff")

p <- ggplot(d_plot, aes(x = category, y = similarity)) +
  geom_violin(colour = "black", fill = NA, linewidth = 0.6) +
  geom_boxplot(aes(fill = category),
    width = 0.46, outlier.shape = NA, linewidth = 0.35,
    alpha = 0.85, colour = "black"
  ) +
  geom_point(
    position = position_jitter(width = 0.22, height = 0, seed = 1),
    size = 1.2, alpha = 0.45, colour = "black"
  ) +
  scale_fill_manual(values = pal, guide = "none") +
  scale_x_discrete(labels = setNames(cat_labels$label, cat_labels$category)) +
  # Figure 2h fixes y to [0, 1] because it spans boxes up to ~0.8; every value
  # here is below 0.35, so the axis is cut to the data or the panel is unreadable
  scale_y_continuous(breaks = seq(0, 0.45, 0.05), expand = expansion(mult = c(0.01, 0.03))) +
  # upper limit runs past the last break to leave headroom for the top bracket's star
  coord_cartesian(ylim = c(0, 0.47)) +
  labs(
    x = NULL,
    y = "Kulczynski similarity",
    title = "I_B vs I_M12 repertoire stability, split by DELTA species sign",
    subtitle = paste(
      "Species-level DELTA annotations for kid_serum_T2 vs kid_serum_T8,",
      "split on sign(T_obs_stand);\npositive = more at I_B. n = 65 paired subjects,",
      "paired Wilcoxon signed-rank, BH-adjusted."
    )
  ) +
  theme_phip() +
  theme(
    axis.text.x        = element_text(angle = 0, hjust = 0.5, size = 12, lineheight = 0.95),
    axis.text.y        = element_text(size = 13),
    axis.title         = element_text(size = 16),
    plot.title         = element_text(size = 15),
    plot.subtitle      = element_text(size = 10, hjust = 0.5, lineheight = 1),
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    plot.margin        = margin(10, 20, 10, 10)
  ) +
  geom_signif(
    comparisons = comps,
    annotations = p_stars(test_tbl$p_adj),
    # adjacent pairs low, the all-vs-negative bracket spans the panel so it sits on top
    y_position  = c(0.375, 0.435, 0.405),
    tip_length  = 0.01,
    textsize    = 4.5
  )

ggsave(file.path(OUT_DIR, "kulczynski_species_signed.svg"), p,
  height = 18, width = 22, units = "cm", dpi = 300, bg = "white",
  device = svglite::svglite
)
ggsave(file.path(OUT_DIR, "kulczynski_species_signed.png"), p,
  height = 18, width = 22, units = "cm", dpi = 300, bg = "white",
  device = ragg::agg_png
)

# Extended Data Fig. 9 at final print size (Nature: Arial 5-7 pt, strokes
# 0.25-1 pt, max 183 mm wide). Same data, labels and tests as p above.
ED_DIR <- "review_round2/final_artwork/extended_data/panels"
dir.create(ED_DIR, recursive = TRUE, showWarnings = FALSE)

# category wording as it stands in the manuscript's Extended Data Fig. 9
ed_labels <- set_sizes %>%
  mutate(label = sprintf(
    c(all      = "All peptides\nno subsetting\n%s peptides",
      positive = "Decay of maternal\nrepertoire\n%s peptides",
      negative = "Maturation of\ninfant's repertoire\n%s peptides")[as.character(category)],
    format(n_peptides, big.mark = ",")
  ))
ed_subtitle <- paste(
  "Species-level DELTA annotations for kid_serum_T2 vs kid_serum_T8,",
  "split on sign(T_obs_stand);\npositive = maternal comp. n = 65 paired subjects,",
  "paired Wilcoxon signed-rank, BH-adjusted."
)

p_ed <- ggplot(d_plot, aes(x = category, y = similarity)) +
  geom_violin(colour = "black", fill = NA, linewidth = 0.3) +
  geom_boxplot(aes(fill = category),
    width = 0.46, outlier.shape = NA, linewidth = 0.22,
    alpha = 0.85, colour = "black"
  ) +
  geom_point(
    position = position_jitter(width = 0.22, height = 0, seed = 1),
    size = 1.1, alpha = 0.55, colour = "black", stroke = 0
  ) +
  scale_fill_manual(values = pal, guide = "none") +
  scale_x_discrete(labels = setNames(ed_labels$label, ed_labels$category)) +
  scale_y_continuous(breaks = seq(0, 0.45, 0.05), expand = expansion(mult = c(0.01, 0.03))) +
  coord_cartesian(ylim = c(0, 0.47)) +
  labs(x = NULL, y = "Kulczynski similarity", title = p$labels$title, subtitle = ed_subtitle) +
  theme_phip(base_size = 6, base_family = "Arial") +
  theme(
    axis.text          = element_text(size = 6, colour = "black", lineheight = 0.95),
    axis.title         = element_text(size = 7, face = "bold"),
    plot.title         = element_text(size = 7, face = "bold", hjust = 0.5, margin = margin(b = 3)),
    plot.subtitle      = element_text(size = 5.5, hjust = 0.5, lineheight = 1, margin = margin(b = 4)),
    axis.line          = element_line(colour = "black", linewidth = 0.25),
    axis.ticks         = element_line(colour = "black", linewidth = 0.25),
    plot.margin        = margin(2, 2, 2, 2, "mm")
  ) +
  geom_signif(
    comparisons = comps,
    annotations = p_stars(test_tbl$p_adj),
    y_position  = c(0.375, 0.435, 0.405),
    tip_length  = 0.01,
    textsize    = 6 / .pt,
    size        = 0.15
  )

ggsave(file.path(ED_DIR, "ED9.svg"), p_ed,
  height = 100, width = 120, units = "mm", bg = "white",
  device = svglite::svglite
)

# ---- Source Data (Nature Medicine): ED Fig 9 --------------------------------
# paired design: one row per infant (panel-local index, rows in random order),
# the three peptide sets as columns; paired Wilcoxon + BH as in the figure
sd_dir <- "review_round2/source_data/panels"
dir.create(sd_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(44)
sd_w <- wide[sample(nrow(wide)), setdiff(names(wide), "subject_id")]
write.csv(data.frame(infant = seq_len(nrow(sd_w)), round(as.data.frame(sd_w), 4)),
          file.path(sd_dir, "ED9.csv"), row.names = FALSE)
write.csv(as.data.frame(test_tbl), file.path(sd_dir, "ED9_stats.csv"), row.names = FALSE)

################################################################################
### 6. TABLES ##################################################################
################################################################################

write.csv(
  kulczynski_tbl %>% arrange(category, subject_id),
  file.path(OUT_DIR, "kulczynski_per_subject.csv"),
  row.names = FALSE
)

write.csv(
  bind_rows(
    summary_tbl %>% mutate(what = "summary"),
    test_tbl %>% mutate(what = "paired_wilcoxon")
  ),
  file.path(OUT_DIR, "kulczynski_stats.csv"),
  row.names = FALSE
)

write.csv(
  species_tbl %>%
    left_join(
      pep_sign %>% filter(sign != "untested") %>% count(species, name = "n_peptides_in_universe"),
      by = "species"
    ) %>%
    arrange(desc(T_obs_stand)),
  file.path(OUT_DIR, "species_sign_assignment.csv"),
  row.names = FALSE
)

message("wrote ", normalizePath(OUT_DIR))
