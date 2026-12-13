#!/usr/bin/env Rscript
################################################################################
######## PCoA WITHOUT GROUP COLOURS, SHADED BY SEROPOSITIVE SPECIES ############
################################################################################
## The PCoA of R/11-pcoa.R marks every sample by its group_time (mother serum,
## infant serum, breast milk x timepoint) and draws a big centroid per group.
## This script redraws the SAME ordination with the group information removed:
## one point per sample, shaded by the number of seropositive species the sample
## carries (alpha diversity, `phiper::compute_alpha()` at `rank == "species"`).
## The question it answers is whether the structure the group colouring shows is
## also a richness gradient, without asserting the groups up front.
##
## One sample - a breast milk sample at 987 species against 378 for the next
## highest - is excluded as a richness outlier; see OUTLIER_SAMPLES below.
##
## Same ordination, not a new one: the distance matrix is read from the cache
## R/04/R/11 already wrote (results/tsne/data/dist_bc.rds - Kulczynski on
## `exist`, no normalisation) and handed to `compute_pcoa()` with the same
## defaults as R/11:117, so PCoA1/PCoA2 are the published coordinates to the
## last digit. Only the colour aesthetic changes.
##
## Environment: phiper 0.4.2, the DEFAULT library - do NOT prepend
## ~/R/phiper-0.2.6 here. `compute_alpha()` exists only in 0.4.2 (0.2.6 has
## `compute_alpha_diversity()` instead), which is why this is a script in the
## R/33+ range rather than a section of R/11: R/11 needs 0.2.6 for
## `phip_convert()`, and the two versions are not co-installable. Nothing here
## needs `phip_convert()` - the long table comes straight out of the parquet via
## duckdb - so the whole script runs under 0.4.2. Runtime < 1 min, no cluster.
##
## Inputs
##   results/tsne/data/dist_bc.rds              cached Kulczynski distances (862 samples)
##   data/phiper_validated_babies_full.parquet  long table, `exist` + sample metadata
##   data/peplib.parquet                        peptide -> species annotation
##
## Output: review/pcoa_richness/
##   pcoa_species_richness.svg / .png   the panel
##   pcoa_species_richness.csv          per-sample coordinates + species count
################################################################################

library(dplyr)
library(ggplot2)
library(DBI)
library(duckdb)
library(phiper)

DIST_PATH   <- "results/tsne/data/dist_bc.rds"
LONG_PATH   <- "data/phiper_validated_babies_full.parquet"
PEPLIB_PATH <- "data/peplib.parquet"
OUT_DIR     <- "review/pcoa_richness"
N_THREADS   <- 4

# One breast milk sample carries 987 seropositive species where the next highest
# in the cohort has 378 (2.6x, and the 99th percentile is 365) - a singleton that
# takes up half the colour range on its own. It is dropped from the panel and the
# exported table. The ordination is NOT recomputed without it: the coordinates
# have to stay the published ones, and PCoA on 861 samples would move every
# point. The check below refuses to run if it stops being a clear outlier.
# Its sample ID is kept in data/participant_ids.csv (not distributed).
participant_ids <- read.csv("data/participant_ids.csv", colClasses = "character")
OUTLIER_SAMPLES <- participant_ids$id[participant_ids$use == "pcoa_outlier"]

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

stopifnot(packageVersion("phiper") >= "0.4.2")

# theme_phip() hardcodes base_family = "Montserrat", installed under
# ~/.local/share/fonts/montserrat/ and resolved natively by systemfonts.
# phiper's .onLoad turns showtext on; with it on the SVG text is outlined to
# <path> and useless for the Inkscape assembly, so turn it back off and let
# ragg/svglite hit systemfonts directly (same as R/44).
showtext::showtext_auto(FALSE)

stopifnot(nrow(systemfonts::system_fonts()[
  systemfonts::system_fonts()$family == "Montserrat", ]) > 0)

################################################################################
### 1. ORDINATION (CACHED DISTANCES) ###########################################
################################################################################

if (!file.exists(DIST_PATH)) {
  stop("Missing ", DIST_PATH, ". Run the distance step of R/04-tsne-multiple-groups.R ",
       "or R/11-pcoa.R first - this script never recomputes the distances, so that ",
       "its coordinates stay identical to the published PCoA.")
}

dist_bc <- readRDS(DIST_PATH)
stopifnot(inherits(dist_bc, "dist"))
message("distance matrix: ", attr(dist_bc, "Size"), " samples")

pcoa_res <- phiper::compute_pcoa(dist_bc)

pct <- pcoa_res$var_explained
axis_lab <- function(i) {
  sprintf("PCoA%d (%.1f%% of variance)", i, pct[[paste0("%PCoA", i)]])
}

coords <- pcoa_res$sample_coords %>%
  select(sample_id, PCoA1, PCoA2)

################################################################################
### 2. SEROPOSITIVE SPECIES PER SAMPLE #########################################
################################################################################
## Only the exist == 1 rows are pulled. In mode = "binary" compute_alpha()
## counts the rank categories that hold at least one positive peptide, so the
## exist == 0 rows cannot change richness - and 885,661 positive rows out of
## 84.4M keep this a seconds-long query instead of a memory problem. Peptides
## whose species is NA (25,789 of the 357,190 in peplib) are dropped here
## explicitly; compute_alpha() does not count NA as a category either, so this
## only makes the intent visible in the SQL.

con <- dbConnect(duckdb::duckdb())
on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
dbExecute(con, sprintf("PRAGMA threads=%d", N_THREADS))

pos <- dbGetQuery(con, sprintf("
  SELECT p.sample_id, p.peptide_id, l.species, p.exist
  FROM read_parquet('%s') p
  JOIN read_parquet('%s') l USING (peptide_id)
  WHERE p.exist = 1 AND l.species IS NOT NULL
", LONG_PATH, PEPLIB_PATH))

message("positive peptide-species rows: ", nrow(pos),
        " over ", n_distinct(pos$sample_id), " samples")

# sample metadata, for the exported table only - it never enters the figure
sample_meta <- dbGetQuery(con, sprintf("
  SELECT DISTINCT sample_id, big_group, timepoint_recoded, months_since_birth
  FROM read_parquet('%s')
", LONG_PATH))

alpha_div <- phiper::compute_alpha(
  pos,
  group_cols = NULL,
  ranks      = "species",
  mode       = "binary",
  metrics    = "richness"
)

species_richness <- (if (is.data.frame(alpha_div)) alpha_div else alpha_div[[1]]) %>%
  filter(.data$rank == "species") %>%
  select(sample_id, n_species = richness)

stopifnot(!anyDuplicated(species_richness$sample_id))

################################################################################
### 3. JOIN ####################################################################
################################################################################

plot_df <- coords %>%
  left_join(species_richness, by = "sample_id") %>%
  left_join(sample_meta, by = "sample_id")

stopifnot(
  nrow(plot_df) == attr(dist_bc, "Size"),
  !anyNA(plot_df$n_species),
  !anyNA(plot_df$PCoA1), !anyNA(plot_df$PCoA2)
)

# drop the richness outlier, and verify it is still the one described above
dropped <- plot_df %>% filter(sample_id %in% OUTLIER_SAMPLES)
plot_df <- plot_df %>% filter(!sample_id %in% OUTLIER_SAMPLES)

stopifnot(
  nrow(dropped) == length(OUTLIER_SAMPLES),
  min(dropped$n_species) > 2 * max(plot_df$n_species)
)
message(sprintf(
  "dropped %d outlier sample(s): %s (%s species; highest kept: %d)",
  nrow(dropped), paste(dropped$sample_id, collapse = ", "),
  paste(dropped$n_species, collapse = ", "), max(plot_df$n_species)
))

################################################################################
### 4. PANEL ###################################################################
################################################################################

p <- ggplot(plot_df, aes(x = PCoA1, y = PCoA2, fill = n_species)) +
  geom_point(shape = 21, size = 2.8, stroke = 0.15, colour = "grey25", alpha = 0.9) +
  # counts run from 14 to 378 with the median at 230, so a linear ramp spends
  # most of its range above the bulk of the data and flattens the low tail;
  # log10 spreads the sparse samples out
  scale_fill_viridis_c(
    name      = "Seropositive\nspecies",
    option    = "viridis",
    transform = "log10",
    breaks    = c(25, 50, 100, 200, 300),
    labels    = scales::label_number(accuracy = 1),
    # the bar length has to be set on the guide, not in theme(): a top-level
    # legend.key.height is applied per break, which stretches the bar to six
    # times its size and clips it off the canvas
    guide = guide_colourbar(theme = theme(
      legend.key.width  = grid::unit(0.45, "cm"),
      legend.key.height = grid::unit(4.5, "cm")
    ))
  ) +
  labs(
    x = axis_lab(1),
    y = axis_lab(2),
    title = "PCoA of the Kulczynski distances, shaded by seropositive species",
    subtitle = paste0(
      "Same ordination as the group-coloured PCoA, groups unmarked.\n",
      nrow(plot_df), " samples (one richness outlier removed); ",
      "species richness from compute_alpha(), log10 colour scale."
    )
  ) +
  coord_equal() +
  theme_phip() +
  # theme_phip() puts the legend at the bottom in a 0.2 cm horizontal strip,
  # which crushes a continuous colourbar - move it to the side and stand it up
  theme(
    legend.position   = "right",
    legend.direction  = "vertical",
    axis.text           = element_text(size = 12),
    axis.title          = element_text(size = 14),
    plot.title.position = "plot",
    plot.title          = element_text(size = 15, hjust = 0),
    plot.subtitle       = element_text(size = 10, hjust = 0, lineheight = 1.1)
  )

ggsave(file.path(OUT_DIR, "pcoa_species_richness.svg"), p,
  height = 16, width = 22, units = "cm", dpi = 300, bg = "white",
  device = svglite::svglite
)
ggsave(file.path(OUT_DIR, "pcoa_species_richness.png"), p,
  height = 16, width = 22, units = "cm", dpi = 300, bg = "white",
  device = ragg::agg_png
)

################################################################################
### 5. TABLE + SUMMARY #########################################################
################################################################################

write.csv(
  plot_df %>% arrange(desc(n_species)),
  file.path(OUT_DIR, "pcoa_species_richness.csv"),
  row.names = FALSE
)

message(sprintf(
  "seropositive species per sample: min %d, median %d, max %d",
  min(plot_df$n_species), as.integer(median(plot_df$n_species)),
  max(plot_df$n_species)
))
message(sprintf(
  "Spearman vs PCoA1: rho = %.3f | vs PCoA2: rho = %.3f",
  cor(plot_df$n_species, plot_df$PCoA1, method = "spearman"),
  cor(plot_df$n_species, plot_df$PCoA2, method = "spearman")
))
message("wrote ", OUT_DIR)
