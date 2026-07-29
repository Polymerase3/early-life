################################################################################
############ REVIEW: ANCHOR CORRECTION OF TECHNICAL RICHNESS VARIATION #########
################################################################################
# for every comparison in the study, quantify how much of the observed richness
# difference between the two groups is technical (anchor-derived) rather than
# biological; we can do this cause the variation in anchors depicts pure technical noise!
#
# for a comparison of groups A and B:
#   P(C)     = plates holding at least one sample in the comparison
#   A_p      = anchor richness index on plate p (4 anchors, shrunk by default)
#   A_min    = min over P(C) of A_p
#   f_p      = A_min / A_p  <= 1                  - per-plate retention factor
#   R_j      = observed richness of sample j
#   R_j_corr = f_p * R_j                          - technically corrected
#
#   ratio_obs  = median(R_A)      / median(R_B)
#   ratio_corr = median(R_A_corr) / median(R_B_corr)
#   tech_diff  = 100 * (ratio_obs / ratio_corr - 1)
#
# tech_diff is the percentage by which plate technical differences inflate the
# observed group ratio; actually almost the same method as DELTA, but we are not rarefying
#
# A_p is shrunk via partial pooling (plate random effect) by default
#
# Outputs (review/batch_effects/rarefaction/):
#   comparison_technical_differential.csv
#   technical_differential_histogram.png
#   richness_ratio_before_after.png
################################################################################

library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(ggplot2)
library(ggrepel)
library(lme4)
library(phiper)

OUT_DIR <- "review/batch_effects/rarefaction"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

paired_subject_comparisons <- list(
  c("mom_serum_T0", "mom_serum_T1"),
  c("mom_serum_T0", "mom_serum_T2"),
  c("mom_serum_T1", "mom_serum_T2"),
  c("kid_serum_T2", "kid_serum_T6"),
  c("kid_serum_T2", "kid_serum_T8"),
  c("kid_serum_T6", "kid_serum_T8"),
  c("mom_milk_T4",  "mom_milk_T6"),
  c("mom_milk_T4",  "mom_milk_T7"),
  c("mom_milk_T4",  "mom_milk_T8")
)

paired_dyade_comparisons <- list(
  c("mom_serum_T2",     "kid_serum_T2"),
  c("mom_kid_serum_T2", "kid_serum_T6"),
  c("mom_kid_serum_T2", "kid_serum_T8"),
  c("mom_serum_T2",     "mom_milk_T4"),
  c("mom_serum_T2",     "mom_milk_T6"),
  c("mom_serum_T2",     "mom_milk_T7"),
  c("kid_serum_T6",     "mom_milk_T4"),
  c("kid_serum_T6",     "mom_milk_T6"),
  c("kid_serum_T6",     "mom_milk_T7"),
  c("kid_serum_T8",     "mom_milk_T4"),
  c("kid_serum_T8",     "mom_milk_T8"),
  c("kid_serum_T8",     "mom_milk_T7")
)

COMPARISONS <- c(
  lapply(paired_subject_comparisons, function(x) list(a = x[1], b = x[2], family = "within-subject")),
  lapply(paired_dyade_comparisons,   function(x) list(a = x[1], b = x[2], family = "within-dyad"))
)

## -- sample-level table ----------------------------------------------------------
# mom_kid_serum_T2 is not a big_group x timepoint cell: it is a dyad flag marking
# 66 kid_serum T2 + 34 mom_serum T2 samples, so it is resolved via its column; it was
# a replacement for kids where we did not have kid_serum samples
con <- DBI::dbConnect(duckdb::duckdb())
samples <- DBI::dbGetQuery(con, "
  SELECT sample_id,
         ANY_VALUE(big_group)         AS big_group,
         ANY_VALUE(timepoint_recoded) AS tp,
         ANY_VALUE(run_id)            AS run_id,
         ANY_VALUE(plate_id)          AS plate_id,
         ANY_VALUE(mom_kid_serum_T2)  AS mom_kid_serum_T2,
         SUM(CAST(exist AS INTEGER))  AS richness
  FROM read_parquet('data/phiper_validated_babies_full.parquet')
  GROUP BY sample_id") %>%
  mutate(plate = paste0(run_id, plate_id))
DBI::dbDisconnect(con, shutdown = TRUE)

# label -> sample_ids
resolve_group <- function(label) {
  m <- regmatches(label, regexec("^(mom_serum|kid_serum|mom_milk)_(T[0-9]+)$", label))[[1]]
  if (length(m) == 3) {
    return(samples %>% filter(big_group == m[2], tp == m[3]))
  }
  if (label %in% names(samples)) {
    return(samples %>% filter(.data[[label]] %in% c(TRUE, 1)))
  }
  stop("cannot resolve group label: ", label)
}

## -- anchor index ----------------------------------------------------------------
anchor_index <- function() {
  f <- list.files("data/review_batch/zigp_norm", full.names = TRUE)
  a <- tibble(file = basename(f)) %>%
    mutate(
      rich  = vapply(f, function(x) max(length(readLines(x)) - 1L, 0L), integer(1)),
      plate = sub("^(R[0-9]+P[0-9]+)_.*$", "\\1", file),
      type  = sub("^R[0-9]+P[0-9]+_[0-9]+_(Anchor|Mock|NC)_.*$", "\\1", file)
    ) %>%
    filter(type == "Anchor", rich > 0)

  fit <- lme4::lmer(log(rich) ~ 1 + (1 | plate), data = a)
  shrunk <- tibble(
    plate    = rownames(lme4::ranef(fit)$plate),
    A_shrunk = exp(lme4::fixef(fit)[1] + lme4::ranef(fit)$plate[, 1])
  )
  a %>%
    group_by(plate) %>%
    summarise(A_raw = median(rich), .groups = "drop") %>%
    left_join(shrunk, by = "plate")
}

idx <- anchor_index()

## -- per-comparison summary -------------------------------------------------------
summarise_comparison <- function(cmp) {
  ga <- resolve_group(cmp$a); gb <- resolve_group(cmp$b)
  both <- bind_rows(ga %>% mutate(.grp = "A"), gb %>% mutate(.grp = "B")) %>%
    left_join(idx, by = "plate")

  stopifnot(nrow(ga) > 0, nrow(gb) > 0, !anyNA(both$A_shrunk))

  # retention factors over the plates involved in THIS comparison
  both <- both %>%
    mutate(
      f_shrunk = min(A_shrunk) / A_shrunk,
      f_raw    = min(A_raw)    / A_raw,
      R_corr_shrunk = f_shrunk * richness,
      R_corr_raw    = f_raw    * richness
    )

  med <- function(v, g) stats::median(v[both$.grp == g])

  ratio_obs         <- med(both$richness,      "A") / med(both$richness,      "B")
  ratio_corr_shrunk <- med(both$R_corr_shrunk, "A") / med(both$R_corr_shrunk, "B")
  ratio_corr_raw    <- med(both$R_corr_raw,    "A") / med(both$R_corr_raw,    "B")

  plates_a <- unique(ga$plate); plates_b <- unique(gb$plate)

  tibble(
    comparison   = paste(cmp$a, "vs", cmp$b),
    family       = cmp$family,
    group_a      = cmp$a,
    group_b      = cmp$b,
    n_a          = nrow(ga),
    n_b          = nrow(gb),
    median_a     = med(both$richness, "A"),
    median_b     = med(both$richness, "B"),
    ratio_obs    = round(ratio_obs, 3),
    median_a_corr = round(med(both$R_corr_shrunk, "A"), 1),
    median_b_corr = round(med(both$R_corr_shrunk, "B"), 1),
    ratio_corr    = round(ratio_corr_shrunk, 3),
    ratio_corr_raw = round(ratio_corr_raw, 3),
    # % by which plate technical differences inflate the observed ratio
    tech_diff_pct     = round(100 * (ratio_obs / ratio_corr_shrunk - 1), 2),
    tech_diff_pct_raw = round(100 * (ratio_obs / ratio_corr_raw    - 1), 2),
    n_plates_a    = length(plates_a),
    n_plates_b    = length(plates_b),
    shared_plates = length(intersect(plates_a, plates_b))
  )
}

results <- bind_rows(lapply(COMPARISONS, summarise_comparison)) %>%
  arrange(desc(abs(tech_diff_pct)))

write_csv(results, file.path(OUT_DIR, "comparison_technical_differential.csv"))
print(as.data.frame(results %>% select(comparison, n_a, n_b, median_a, median_b,
                                       ratio_obs, ratio_corr, tech_diff_pct,
                                       shared_plates)), row.names = FALSE)

## -- figures ----------------------------------------------------------------------
# recoding timepoints again...
recode_tp <- function(x) {
  x <- gsub("T0", "P12", x, fixed = TRUE)
  x <- gsub("T1", "P28", x, fixed = TRUE)
  x <- gsub("T2", "B",   x, fixed = TRUE)
  x <- gsub("T4", "M1",  x, fixed = TRUE)
  x <- gsub("T6", "M3",  x, fixed = TRUE)
  x <- gsub("T7", "M6",  x, fixed = TRUE)
  x <- gsub("T8", "M12", x, fixed = TRUE)
  x
}


FONT <- 29

INDEX_COLOURS <- c("partial-pooled (primary)" = "#4C78A8",
                   "raw plate median"         = "#F58518")

# histogram: distribution of the technical differential under BOTH plate
# indices
hist_df <- results %>%
  select(comparison, tech_diff_pct, tech_diff_pct_raw) %>%
  tidyr::pivot_longer(
    c(tech_diff_pct, tech_diff_pct_raw),
    names_to = "index", values_to = "value"
  ) %>%
  mutate(index = factor(
    ifelse(index == "tech_diff_pct", "partial-pooled (primary)", "raw plate median"),
    levels = names(INDEX_COLOURS)
  ))

p_hist <- ggplot(hist_df, aes(x = value, fill = index)) +
  geom_histogram(binwidth = 1, colour = "white", linewidth = 0.3,
                 position = "identity", alpha = 0.6) +
  geom_vline(xintercept = 0, linewidth = 0.7, colour = "grey30") +
  scale_fill_manual(values = INDEX_COLOURS) +
  labs(
    title = "Anchor-derived technical differential",
    subtitle = sprintf("%d comparisons | how much plate technical variation inflates the observed richness ratio",
                       nrow(results)),
    x = "Technical inflation of the group ratio (%)",
    y = "Comparisons",
    fill = NULL
  ) +
  phiper::theme_phip() +
  theme(text = element_text(size = FONT),
        legend.position = "top",
        panel.grid.minor = element_blank())

ggsave(file.path(OUT_DIR, "technical_differential_histogram.png"),
       p_hist, width = 10, height = 6.5, dpi = 300, bg = "white")

# scatter: observed vs corrected ratio; the y = x diagonal is "no correction",
# so distance from it IS the technical component
lim <- range(c(results$ratio_obs, results$ratio_corr)) * c(0.95, 1.05)

p_scatter <- ggplot(results, aes(x = ratio_obs, y = ratio_corr)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey55", linewidth = 0.6) +
  geom_hline(yintercept = 1, linewidth = 0.3, colour = "grey80") +
  geom_vline(xintercept = 1, linewidth = 0.3, colour = "grey80") +
  geom_point(aes(colour = family), size = 4.6) +
  ggrepel::geom_text_repel(aes(label = recode_tp(comparison)), size = 6.2, max.overlaps = 30,
                           colour = "grey25", segment.colour = "grey75") +
  scale_colour_manual(values = c("within-subject" = "#4C78A8", "within-dyad" = "#E45756")) +
  coord_equal(xlim = lim, ylim = lim) +
  labs(
    title = "Richness ratio before and after anchor correction",
    subtitle = "Dashed line = no change; distance from it is the technical component",
    x = "Observed richness ratio (A / B)",
    y = "After anchor correction",
    colour = NULL
  ) +
  phiper::theme_phip() +
  theme(text = element_text(size = FONT),
        legend.position = "top", panel.grid.minor = element_blank())

ggsave(file.path(OUT_DIR, "richness_ratio_before_after.png"),
       p_scatter, width = 9, height = 9, dpi = 300, bg = "white")

message(sprintf("median |tech_diff| = %.2f%% | max = %.2f%% (%s)",
                median(abs(results$tech_diff_pct)),
                max(abs(results$tech_diff_pct)),
                results$comparison[which.max(abs(results$tech_diff_pct))]))
