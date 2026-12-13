################################################################################
############ REVIEW: ANCHOR-CALIBRATED RAREFACTION VALIDATION OF DELTA #########
################################################################################
# reviewer concern: differences between groups cannot be separated from batch /
# IP efficiency, because compartment (and to a lesser degree timepoint) is
# confounded with sequencing run
#
# this script rarefies away the TECHNICAL component (based on the anchor samples)
# of the richness difference and re-runs DELTA to see whether the reported target
# features survive. It is based on the idea Hesham had in his latest paper, to
# get rid of the batch effects. It is quite important for DELTA, as DELTA tests
# the absolute differences, not the relative ones, so differences in alpha
# diversity can potentially strongly influence the final results
#
# METHOD (relative / anchor-calibrated) pseudocode:
#   for a comparison C:
#     P(C)  = plates holding at least one sample in C
#     A_p   = anchor richness index for plate p (4 anchors/plate)
#     A_min = min over P(C) of A_p                  - technically weakest plate
#     f_p   = A_min / A_p  <= 1                     - per-plate retention factor
#     K_j   = round(f_p * R_j)                      - per-sample target richness
#   each sample keeps K_j of its R_j enriched peptides; DELTA is re-run; repeat
#
# A_p IS SHRUNK BY DEFAULT. Raw values computed on the raw, non-shrunk richness
# values are retained as sensitivity check
#
# ASSUMPTION: richness is multiplicative, R_j = biology_j * technical_p, with
# samples inheriting the plate technical state at elasticity 1
#
# ONE-SIDED: survival is strong evidence; failure is NOT proof the finding is
# false, since rarefaction removes real peptides too!!!
#
# TWO RAREFACTION SCHEMES:
#   random - uniform thinning to K_j. The primary arm, repeated B_ITER times.
#   top_k  - keep the K_j highest fold-change peptides. Deterministic, one pass
#
# DELTA SETTINGS MATCH THE STUDY (03-analysis.R)
#
# all outputs:
#           review/batch_effects/rarefaction/
#           retention_factors_all.csv            - per-plate f_p, by comparison
#           comparison_design.csv                - group sizes, plates, targets
#           delta_iterations_all.csv             - every draw, every feature
#           delta_stability_all.csv              - the stability summary
#           observed_vs_rarefied_points.csv      - the plotted values (table view)
#           observed_vs_rarefied_scatter.png     - primary arm (random)
#           observed_vs_rarefied_by_scheme.png   - random vs top_k
################################################################################

library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(ggplot2)
library(ggrepel)
library(lme4)
library(future.apply)
library(phiper)

OUT_DIR <- "review/batch_effects/rarefaction"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

PARQUET <- "data/phiper_validated_babies_full.parquet"

B_ITER  <- as.integer(Sys.getenv("RAREFY_B", "5"))        # pilot default
B_PERM  <- as.integer(Sys.getenv("RAREFY_PERM", "2000"))
N_CORES <- as.integer(Sys.getenv("RAREFY_CORES", "30"))
SEED    <- 20260718

set.seed(SEED)

## -- comparison definitions ---------------------------------------------------
# groups are the boolean flag columns of the parquet, resolved exactly as
# 03-analysis.R
tg <- function(...) {
  x <- c(...)
  tibble(rank = x[c(TRUE, FALSE)], feature = x[c(FALSE, TRUE)])
}

# for each comparison/timepoint etc we have a different set of features to test;
# those mirror our findings from fig. 3 and 6 in the manuscript, to stress-test
# our most important claims
TARGETS_BIRTH <- tg(
  "species", "Enterovirus A",
  "species", "Lymphocryptovirus humangamma4",
  "species", "Varicellovirus humanalpha3",
  "species", "Rhinovirus A",
  "species", "Rhinovirus B",
  "genus",   "Streptococcus",
  "species", "Parabacteroides distasonis",
  "genus",   "Prevotella",
  "is_flagellum", "TRUE",
  "species", "Barnesiella intestinihominis",
  "genus",   "Lactobacillus",
  "species", "Bubalus bubalis",
  "genus",   "Triticum"
)

TARGETS_MILK <- tg(
  "species", "Lymphocryptovirus humangamma4",
  "species", "Alphainfluenzavirus influenzae",
  "species", "Staphylococcus aureus",
  "species", "Escherichia coli",
  "species", "Barnesiella intestinihominis",
  "order",   "Lactobacillales"
)

TARGETS_FEEDING <- tg(
  "species", "Bubalus bubalis",
  "family",  "Orthoherpesviridae",
  "species", "Mycoplasmoides pneumoniae",
  "genus",   "Simplexvirus",
  "species", "Pseudomonas aeruginosa"
)

TARGETS_SIBLINGS <- tg(
  "species", "Staphylococcus aureus",
  "species", "Streptococcus pneumoniae",
  "species", "Clostridium perfringens",
  "species", "Rhinovirus A",
  "species", "Pisum sativum"
)

TARGETS_SMOKING <- tg(
  "species", "Orthopneumovirus hominis",
  "species", "Cytomegalovirus humanbeta5"
)

TARGETS_DELMODE <- tg(
  "species", "Streptococcus pneumoniae",
  "species", "Varicellovirus humanalpha3",
  "species", "Rhinovirus B",
  "species", "Simplexvirus humanalpha2",
  "order",   "Poales"
)

cmp <- function(label, a, b, paired_by, family, targets) {
  list(label = label, a = a, b = b, paired_by = paired_by,
       family = family, targets = targets)
}

# those are the comps we did in the fig. 3 and 6 (i guess it's 6; the one with
# metadata comps)
COMPARISONS <- list(
  # -- batch 1: infant repertoire against its origin and its own past ----------
  cmp("kidT2_vs_momT2",        "kid_serum_T2", "mom_serum_T2", "dyade_recoded",
      "within-dyad",     TARGETS_BIRTH),
  cmp("kidT6_vs_kidT2",        "kid_serum_T6", "kid_serum_T2", "subject_id",
      "within-subject",  TARGETS_BIRTH),
  cmp("kidT8_vs_kidT2",        "kid_serum_T8", "kid_serum_T2", "subject_id",
      "within-subject",  TARGETS_BIRTH),

  # -- batch 2: milk over time and across compartments -------------------------
  cmp("milkT7_vs_milkT4",      "mom_milk_T7",  "mom_milk_T4",  "subject_id",
      "within-subject",  TARGETS_MILK),
  cmp("momT2_vs_milkT4",       "mom_serum_T2", "mom_milk_T4",  "dyade_recoded",
      "within-dyad",     TARGETS_MILK),
  cmp("kidT6_vs_milkT6",       "kid_serum_T6", "mom_milk_T6",  "dyade_recoded",
      "within-dyad",     TARGETS_MILK),

  # -- batch 3: exposure strata within a timepoint -----------------------------
  cmp("kidT6_BF_vs_MF",        "kid_serum_T6_feeding_BF",  "kid_serum_T6_feeding_MF",
      NULL, "stratified", TARGETS_FEEDING),
  cmp("kidT8_BF_vs_MF",        "kid_serum_T8_feeding_BF",  "kid_serum_T8_feeding_MF",
      NULL, "stratified", TARGETS_FEEDING),
  cmp("kidT8_sib_vs_nosib",    "kid_serum_T8_siblings",    "kid_serum_T8_no_siblings",
      NULL, "stratified", TARGETS_SIBLINGS),
  cmp("kidT2_smoke_vs_nosmoke", "kid_serum_T2_smoking_yes", "kid_serum_T2_smoking_no",
      NULL, "stratified", TARGETS_SMOKING),
  cmp("kidT6_VG_vs_CS",        "kid_serum_T6_delmode_VG",  "kid_serum_T6_delmode_CS",
      NULL, "stratified", TARGETS_DELMODE),
  cmp("kidT8_VG_vs_CS",        "kid_serum_T8_delmode_VG",  "kid_serum_T8_delmode_CS",
      NULL, "stratified", TARGETS_DELMODE)
)

## -- peptide library ----------------------------------------------------------
ALL_RANKS <- unique(unlist(lapply(COMPARISONS, function(x) x$targets$rank)))

peplib <- arrow::read_parquet("data/peplib.parquet") %>%
  select(peptide_id, all_of(ALL_RANKS)) %>%
  mutate(across(everything(), as.character)) %>%
  as.data.frame()

# filter every library peptide belonging to a comparison's target features
target_peptides <- function(targets) {
  hits <- lapply(seq_len(nrow(targets)), function(i) {
    col <- peplib[[targets$rank[i]]]
    peplib$peptide_id[!is.na(col) & col == targets$feature[i]]
  })
  unique(unlist(hits))
}

## -- computing anchor index per plate -----------------------------------------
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
    summarise(A_raw = median(rich), n_anchor = n(), .groups = "drop") %>%
    left_join(shrunk, by = "plate")
}

idx <- anchor_index()

## -- per-comparison data ------------------------------------------------------
# two small tables per comparison:
#   meta - one row per sample: group, pairing id, plate, richness R_j
#   tgt  - one row per (sample, target peptide) ENRICHED in that sample,
#          carrying its within-sample fold-change rank
# the full enriched table is never materialised in R!!! the fold-change ranking
# that the top_k scheme needs is computed once in DuckDB.
prepare <- function(cc) {
  con <- DBI::dbConnect(duckdb::duckdb())
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)

  where <- sprintf("(COALESCE(%s, FALSE) OR COALESCE(%s, FALSE))", cc$a, cc$b)

  meta <- DBI::dbGetQuery(con, sprintf("
    SELECT sample_id,
           ANY_VALUE(subject_id)     AS subject_id,
           ANY_VALUE(dyade_recoded)  AS dyade_recoded,
           ANY_VALUE(run_id) || ANY_VALUE(plate_id) AS plate,
           ANY_VALUE(COALESCE(%s, FALSE)) AS is_a,
           SUM(CAST(exist AS INTEGER)) AS richness
    FROM read_parquet('%s')
    WHERE %s
    GROUP BY sample_id", cc$a, PARQUET, where)) %>%
    mutate(group_char = ifelse(is_a, cc$a, cc$b)) %>%
    select(-is_a)

  # complete pairs only, matching 03-analysis.R
  if (!is.null(cc$paired_by)) {
    meta <- meta %>%
      group_by(.data[[cc$paired_by]]) %>%
      filter(any(group_char == cc$a), any(group_char == cc$b)) %>%
      ungroup()
  }

  tp <- tibble(peptide_id = target_peptides(cc$targets))
  duckdb::duckdb_register(con, "tgt_pep", tp)
  duckdb::duckdb_register(con, "keep_samples", meta %>% select(sample_id))

  tgt <- DBI::dbGetQuery(con, sprintf("
    SELECT r.sample_id, r.peptide_id, r.rank_fc
    FROM (
      SELECT sample_id, peptide_id,
             ROW_NUMBER() OVER (PARTITION BY sample_id ORDER BY fold_change DESC) AS rank_fc
      FROM read_parquet('%s')
      WHERE %s AND exist = 1
    ) r
    JOIN tgt_pep      t ON t.peptide_id = r.peptide_id
    JOIN keep_samples k ON k.sample_id  = r.sample_id", PARQUET, where))

  # retention factors over the plates this comparison actually spans
  factors <- meta %>%
    distinct(plate) %>%
    left_join(idx, by = "plate") %>%
    mutate(
      f_shrunk = min(A_shrunk) / A_shrunk,
      f_raw    = min(A_raw)    / A_raw
    )
  stopifnot(!anyNA(factors$A_shrunk))

  meta <- meta %>%
    left_join(factors %>% select(plate, f_shrunk), by = "plate") %>%
    mutate(K = pmax(round(f_shrunk * richness), 1L))

  list(cc = cc, meta = meta, tgt = tgt, target_pep = tp$peptide_id,
       factors = factors)
}

message("preparing ", length(COMPARISONS), " comparisons ...") #logs
PREP <- lapply(COMPARISONS, prepare)
names(PREP) <- vapply(COMPARISONS, function(x) x$label, character(1))

# retention factor / design report
report <- bind_rows(lapply(PREP, function(p) {
  p$meta %>%
    count(plate, group_char) %>%
    left_join(p$factors, by = "plate") %>%
    mutate(comparison = p$cc$label, .before = 1)
}))
write_csv(report, file.path(OUT_DIR, "retention_factors_all.csv"))

design <- bind_rows(lapply(PREP, function(p) {
  tibble(
    comparison   = p$cc$label,
    group_a      = p$cc$a,
    group_b      = p$cc$b,
    family       = p$cc$family,
    paired_by    = if (is.null(p$cc$paired_by)) "none" else p$cc$paired_by,
    n_a          = sum(p$meta$group_char == p$cc$a),
    n_b          = sum(p$meta$group_char == p$cc$b),
    n_plates     = n_distinct(p$meta$plate),
    n_features   = nrow(p$cc$targets),
    n_target_pep = length(p$target_pep),
    median_R     = median(p$meta$richness),
    median_K     = median(p$meta$K),
    min_f        = round(min(p$meta$f_shrunk), 3)
  )
}))
write_csv(design, file.path(OUT_DIR, "comparison_design.csv"))
print(as.data.frame(design), row.names = FALSE)

## -- rarefaction ---------------------------------------------------------------------
# uniform thinning of R_j peptides down to K_j means the surviving target
# peptides are a uniform random subset: the NUMBER that survives is
# hypergeometric, and given that number the identities are exchangeable. So a
# draw only ever has to touch the target peptides, never the full enriched set.
rarefy_random <- function(meta, tgt) {
  n_tgt <- tgt %>% count(sample_id, name = "n_target")
  info <- meta %>%
    select(sample_id, richness, K) %>%
    left_join(n_tgt, by = "sample_id") %>%
    mutate(n_target = coalesce(n_target, 0L))

  keep_n <- with(info, stats::rhyper(nn = nrow(info), m = n_target,
                                     n = pmax(richness - n_target, 0L), k = K))
  names(keep_n) <- info$sample_id

  tgt %>%
    group_by(sample_id) %>%
    slice_sample(prop = 1) %>%                       # random order within sample
    filter(row_number() <= keep_n[[cur_group()$sample_id]]) %>%
    ungroup() %>%
    select(sample_id, peptide_id)
}

rarefy_top_k <- function(meta, tgt) {
  tgt %>%
    left_join(meta %>% select(sample_id, K), by = "sample_id") %>%
    filter(rank_fc <= K) %>%
    select(sample_id, peptide_id)
}

## -- one DELTA run --------------------------------------------------------------------
delta_once <- function(p, kept, iter, scheme) {
  cc <- p$cc
  pair_col <- cc$paired_by
  # compute_delta always requires subject_id as the unit identifier; paired_by
  # names the column the two groups are actually linked on (subject for the
  # longitudinal comparisons, dyad for the mother/infant and milk ones)
  carry <- unique(c("group_char", "subject_id", pair_col))

  grid <- expand_grid(sample_id = p$meta$sample_id, peptide_id = p$target_pep) %>%
    left_join(p$meta %>% select(sample_id, all_of(carry)), by = "sample_id") %>%
    left_join(kept %>% mutate(hit = 1L), by = c("sample_id", "peptide_id")) %>%
    mutate(exist = ifelse(is.na(hit), 0L, 1L)) %>%
    select(-hit)

  ranks <- unique(cc$targets$rank)
  keep_list <- lapply(ranks, function(r) cc$targets$feature[cc$targets$rank == r])
  names(keep_list) <- ranks

  res <- phiper::compute_delta(
    x                 = as.data.frame(grid),
    rank_cols         = ranks,
    group_cols        = "group_char",
    exist_col         = "exist",
    paired_by         = pair_col,
    stat_mode         = if (is.null(pair_col)) "srlr" else "srlr_paired",
    weight_mode       = "equal",
    winsor_z          = Inf,
    rank_feature_keep = keep_list,
    peptide_library   = peplib,
    B_permutations    = B_PERM
  )

  as_tibble(res) %>%
    mutate(comparison = cc$label, family = cc$family,
           iteration = iter, scheme = scheme, .before = 1)
}

## -- driver ----------------------------------------------------------------------------
# one job per (comparison, draw); compute_delta runs sequentially inside each
# worker; BLAS threading is pinned to 1 so the workers do not oversubscribe!!!
Sys.setenv(OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
options(future.globals.maxSize = 8 * 1024^3)
if (.Platform$OS.type == "windows") {
  future::plan(future::multisession, workers = N_CORES) #multicore not available on windows
  # LiSC is linux, so makes no difference; but just to be sure it works everywhere
} else {
  future::plan(future::multicore, workers = N_CORES)
}

jobs <- c(
  # reference: no rarefaction at all
  lapply(names(PREP), function(l) list(label = l, scheme = "none", iter = 0L)),
  # deterministic top-k fold change
  lapply(names(PREP), function(l) list(label = l, scheme = "top_k", iter = 1L)),
  # primary arm (random)
  unlist(lapply(names(PREP), function(l) {
    lapply(seq_len(B_ITER), function(i) list(label = l, scheme = "random", iter = i))
  }), recursive = FALSE)
)

message(sprintf("running %d DELTA jobs on %d workers (B_ITER = %d, B_PERM = %d) ...",
                length(jobs), N_CORES, B_ITER, B_PERM)) #logs

t0 <- Sys.time()
out <- future_lapply(jobs, function(j) {
  p <- PREP[[j$label]]
  kept <- switch(j$scheme,
    none   = p$tgt %>% select(sample_id, peptide_id),
    top_k  = rarefy_top_k(p$meta, p$tgt),
    random = rarefy_random(p$meta, p$tgt)
  )
  delta_once(p, kept, j$iter, j$scheme)
}, future.seed = SEED) %>% bind_rows()
message(sprintf("done in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# flag ranks come back with feature "TRUE"; name them for the report
out <- out %>%
  mutate(feature = ifelse(rank == "is_flagellum" & feature == "TRUE",
                          "is_flagellum", feature))

write_csv(out, file.path(OUT_DIR, "delta_iterations_all.csv"))

## -- stability summary --------------------------------------------------------------
# the reportable quantity: in what fraction of draws does the finding hold? the higher the better ofc
# sig level matches the studys significance lvl in 03-analysis.R (p_perm < 0.05)
ALPHA <- 0.05

ref <- out %>%
  filter(scheme == "none") %>%
  select(comparison, rank, feature, T_ref = T_obs, p_ref = p_perm)

stability <- out %>%
  filter(scheme != "none") %>%
  group_by(comparison, family, rank, feature, scheme) %>%
  summarise(
    n_iter   = n(),
    pct_sig  = round(100 * mean(p_perm < ALPHA), 1),
    median_T = round(median(T_obs), 3),
    T_q05    = round(quantile(T_obs, 0.05), 3),
    T_q95    = round(quantile(T_obs, 0.95), 3),
    median_p = signif(median(p_perm), 3),
    .groups  = "drop"
  ) %>%
  left_join(ref, by = c("comparison", "rank", "feature")) %>%
  mutate(
    ref_sig        = p_ref < ALPHA,
    sign_kept      = sign(median_T) == sign(T_ref),
    T_retained_pct = round(100 * median_T / T_ref, 1)
  ) %>%
  arrange(comparison, rank, feature, scheme)

write_csv(stability, file.path(OUT_DIR, "delta_stability_all.csv"))

## -- headline ------------------------------------------------------------------------
# of the features the reference calls significant, how many survive the primary arm
surv <- stability %>%
  filter(scheme == "random", ref_sig) %>%
  summarise(
    n_ref_sig      = n(),
    n_survive      = sum(pct_sig >= 80 & sign_kept),
    sign_reversals = sum(!sign_kept),
    median_ret     = median(T_retained_pct),
    min_ret        = min(T_retained_pct),
    below_50pct    = sum(T_retained_pct < 50)
  )

message(sprintf(
  "reference-significant features: %d | surviving (>=80%% of draws, sign kept): %d | sign reversals: %d",
  surv$n_ref_sig, surv$n_survive, surv$sign_reversals))
message(sprintf(
  "T retained: median %.1f%%, min %.1f%% | below 50%%: %d",
  surv$median_ret, surv$min_ret, surv$below_50pct)) #logs to the console

print(as.data.frame(
  stability %>%
    filter(scheme == "random", ref_sig) %>%
    select(comparison, feature, T_ref, median_T, T_retained_pct, pct_sig)
), row.names = FALSE)

## -- summary figure -------------------------------------------------------------------
# prolly the most important one: corrected vs. uncorrected DELTAs
#
# the y = x diagonal is "rarefaction changed nothing", a point ON the diagonal
# means the effect is carried entirely by biology; a point pulled toward zero
# means part of the observed effect was plate technical variation
#
# Whiskers are not visible with the B_ITER cause the variation is so low and the
# estiamtion so precise

# colorig scheme
FAMILY_COLOURS <- c(
  "within-subject" = "#2a78d6",
  "within-dyad"    = "#008300",
  "stratified"     = "#e87ba4"  # all the metadata ones
)
FAMILY_SHAPES <- c(
  "within-subject" = 21,
  "within-dyad"    = 22,
  "stratified"     = 24
)

# display timepoint codes: the internal T-codes map onto the study's real
# timepoints; taken from R/01-data-prepare.R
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

# base font size for the exported panels
FONT <- 28

pts <- stability %>%
  mutate(
    family = factor(family, levels = names(FAMILY_COLOURS)),
    label  = paste0(feature, " (", recode_tp(comparison), ")")
  )

write_csv(
  pts %>%
    select(comparison, family, rank, feature, scheme, T_ref, median_T,
           T_q05, T_q95, T_retained_pct, pct_sig, ref_sig),
  file.path(OUT_DIR, "observed_vs_rarefied_points.csv")
)

# one shared range for both axes - equal scales are what make the y = x diagonal
# readable; calculated from data
lim_of <- function(d) {
  r <- range(c(d$T_ref, d$median_T, d$T_q05, d$T_q95), na.rm = TRUE)
  r + c(-1, 1) * diff(r) * 0.06
}

base_scatter <- function(d, label_n = 6) {
  # label only the points that moved most
  lab <- d %>%
    filter(ref_sig) %>%
    slice_min(T_retained_pct, n = label_n)

  ggplot(d, aes(x = T_ref, y = median_T)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                colour = "grey55", linewidth = 0.6) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey80") +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey80") +
    # draw-to-draw spread is ~1% of the axis range, i.e. usually shorter than
    # the marker is wide. Drawn OVER the points, dark and capped, so a whisker
    # narrower than its own marker still reads as a bar crossing it rather than
    # disappearing underneath. May delete entirely in the future?
    geom_point(aes(fill = family, shape = family),
               size = 3.4, colour = "white", stroke = 0.6) +
    geom_errorbar(aes(ymin = T_q05, ymax = T_q95),
                  width = 0.22, linewidth = 0.45, colour = "grey20",
                  alpha = 0.85, show.legend = FALSE) +
    ggrepel::geom_text_repel(
      data = lab, aes(label = label), size = 6.2, colour = "grey25",
      segment.colour = "grey65", segment.size = 0.3, max.overlaps = Inf,
      min.segment.length = 0, box.padding = 0.55, point.padding = 0.3,
      force = 8, seed = 1L
    ) +
    scale_fill_manual(values = FAMILY_COLOURS, drop = FALSE) +
    scale_shape_manual(values = FAMILY_SHAPES, drop = FALSE) +
    coord_equal(xlim = lim_of(d), ylim = lim_of(d)) +
    labs(
      x = "Observed DELTA statistic",
      y = "After anchor-calibrated rarefaction (median of draws)",
      fill = NULL, shape = NULL
    ) +
    phiper::theme_phip() +
    theme(text = element_text(size = FONT),
          legend.position = "top", panel.grid.minor = element_blank())
}

## primary arm
d_rand <- pts %>% filter(scheme == "random")

p_main <- base_scatter(d_rand) +
  labs(
    title = "DELTA statistics survive anchor-calibrated rarefaction",
    subtitle = sprintf(
      paste0("%d features across %d comparisons | %d rarefaction draws | dashed line = no change\n",
             "whiskers = 5-95%% of draws; most are narrower than the marker (median spread %.1f%% of the axis)"),
      nrow(d_rand), n_distinct(d_rand$comparison), max(d_rand$n_iter),
      100 * median(d_rand$T_q95 - d_rand$T_q05) / diff(lim_of(d_rand))
    )
  )

ggsave(file.path(OUT_DIR, "observed_vs_rarefied_scatter.png"),
       p_main, width = 9, height = 9.7, dpi = 300, bg = "white")

# Extended Data Fig. 3h at final print size (Nature: Arial 5-7 pt, strokes
# 0.25-1 pt): the primary-arm scatter without the in-plot title (the legend
# carries it), layer sizes and theme scaled down.
ED_DIR <- "review_round2/final_artwork/extended_data/panels"
dir.create(ED_DIR, recursive = TRUE, showWarnings = FALSE)
showtext::showtext_auto(FALSE)

p_ed3h <- base_scatter(d_rand)
for (l in p_ed3h$layers) {
  g <- class(l$geom)[1]
  if (g %in% c("GeomAbline", "GeomHline", "GeomVline")) l$aes_params$linewidth <- 0.25
  if (g == "GeomPoint") { l$aes_params$size <- 1.2; l$aes_params$stroke <- 0.25 }
  if (g == "GeomErrorbar") l$aes_params$linewidth <- 0.25
}

# The equal-scale panel is only ~48 mm square and every labelled point sits on
# the diagonal, where repel leaves the labels on top of the data. The same six
# labels go into the two empty triangles instead: the three highest points in a
# right-aligned column top-left, the rest left-aligned bottom-right, each tied
# to its point by a grey leader line. Slots are in data units of this panel.
is_lab <- vapply(p_ed3h$layers, function(l) inherits(l$geom, "GeomTextRepel"), logical(1))
lab_ed <- p_ed3h$layers[[which(is_lab)]]$data %>%
  arrange(desc(median_T)) %>%
  mutate(
    label = sub(" (", "\n(", sub(" ", "\n", label, fixed = TRUE), fixed = TRUE),
    left  = row_number() <= 3,
    tx    = ifelse(left, -3, 1.5),
    ty    = ifelse(left, 23 - 8.5 * (row_number() - 1), -3 - 9 * (row_number() - 4)),
    sx    = tx + ifelse(left, 0.6, -0.6)
  )
p_ed3h$layers <- p_ed3h$layers[!is_lab]
p_ed3h <- p_ed3h +
  geom_segment(data = lab_ed, aes(x = sx, y = ty, xend = T_ref, yend = median_T),
               inherit.aes = FALSE, colour = "grey60", linewidth = 0.2)
p_ed3h$layers <- c(p_ed3h$layers[length(p_ed3h$layers)], p_ed3h$layers[-length(p_ed3h$layers)])
for (side in c(TRUE, FALSE)) {
  p_ed3h <- p_ed3h +
    geom_text(data = lab_ed[lab_ed$left == side, ], aes(x = tx, y = ty, label = label),
              inherit.aes = FALSE, hjust = if (side) 1 else 0, size = 5 / .pt,
              lineheight = 0.9, colour = "grey25", family = "Arial")
}
p_ed3h$coordinates$clip <- "off"
p_ed3h <- p_ed3h +
  labs(y = "After anchor-calibrated rarefaction\n(median of draws)") +
  phiper::theme_phip(base_size = 6, base_family = "Arial") +
  theme(
    axis.text        = element_text(size = 6, colour = "black"),
    axis.title       = element_text(size = 7, face = "bold"),
    legend.text      = element_text(size = 6),
    # beside the square, where the 89 mm slot has room to spare: a top legend
    # would cost the square height, an inside one the room the labels need
    legend.position  = "right",
    legend.direction = "vertical",
    legend.margin    = margin(0, 0, 0, 0),
    panel.grid.minor = element_blank(),
    axis.line        = element_line(colour = "black", linewidth = 0.25),
    axis.ticks       = element_line(colour = "black", linewidth = 0.25),
    plot.margin      = margin(1.5, 1.5, 1.5, 1.5, "mm")
  )

ggsave(file.path(ED_DIR, "ED3h.svg"), p_ed3h,
       width = 89, height = 71.5, units = "mm", bg = "white", device = svglite::svglite)

## both schemes
p_scheme <- base_scatter(pts, label_n = 5) +
  facet_wrap(~ scheme, ncol = 2,
             labeller = as_labeller(c(random = "random thinning (primary)",
                                      top_k  = "top-K by fold change (worst case)"))) +
  labs(
    title = "Observed vs rarefied DELTA statistics, by rarefaction scheme",
    subtitle = paste0("Same features under both schemes; dashed line = rarefaction changed nothing\n",
                      "top-K is deterministic, so it has no draw-to-draw spread and no whiskers")
  )

ggsave(file.path(OUT_DIR, "observed_vs_rarefied_by_scheme.png"),
       p_scheme, width = 14, height = 8, dpi = 300, bg = "white")
