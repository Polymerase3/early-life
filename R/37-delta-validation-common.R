################################################################################
############ REVIEW: DELTA VALIDATION - SHARED SETTINGS AND GSEA ENGINE ########
################################################################################
# sourced by R/39-delta-validation-type1.R and R/40-delta-validation-power.R
# holds three things:
#
#   1. DELTA configuration used in the paper, copied verbatim from
#      R/03-analysis.R
#
#   2. The annotation -> peptide set construction, derived from the same
#      rank_cols and rank_feature_keep as DELTA, so the benchmark tests an
#      identical feature universe
#
#   3. A standard GSEA implementation (Subramanian et al. 2005, PNAS) with
#      phenotype permutation: weighted running-sum enrichment score, sample
#      label permutation, normalised enrichment score, nominal p and the GSEA
#      FDR q-value. Phenotype permutation rather than gene permutation is
#      important!!! --> the same scheme that DELTA uses and it preserves the
#      between peptides correlations!
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(Matrix)
  library(phiper)
})

# =============================================================================
# 1) DELTA settings, exactly as run in the paper
# =============================================================================
# from R/03-analysis.R:543-573. The call below passes exactly the arguments R/03
# passes and nothing else, so everything R/03 left to the defaults is left to the
# defaults here too. On phiper 0.2.6, the version behind the reported results,
# that means Stouffer aggregation averaged over prevalence bins (strat_bins) and
# the add-one permutation p-value. Those are not spelled out because 0.2.6 has no
# perm_method argument, and R/41 sources this file on 0.4.x, where the same call
# gives mid-p

STUDY_RANK_COLS <- c(
  "phylum", "class", "order", "family", "genus", "species",
  "is_auto", "is_infect", "is_EBV", "is_toxin", "is_PNP", "is_EM",
  "is_MPA", "is_patho", "is_probio", "is_IgA", "is_flagellum", "is_allergens",
  "anno_other", "anno_eucaryotic_pathogens", "anno_animals",
  "anno_fly_worm_bee_cocroach_mite_mosquito", "anno_plant_grass",
  "anno_is_fungi", "anno_fungi_type", "anno_is_food",
  "anno_food_subcategory", "anno_food_item", "anno_bacteria_archaea",
  "anno_is_homo_sapiens", "anno_viruses_bacteriophage", "anno_is_lacto_phage"
)

STUDY_RANK_FEATURE_KEEP <- list(
  phylum = NULL, class = NULL, order = NULL, family = NULL, genus = NULL, species = NULL,
  is_auto = "TRUE", is_infect = "TRUE", is_EBV = "TRUE", is_toxin = "TRUE", is_PNP = "TRUE", is_EM = "TRUE",
  is_MPA = "TRUE", is_patho = "TRUE", is_probio = "TRUE", is_IgA = "TRUE", is_flagellum = "TRUE", is_allergens = "TRUE",
  anno_is_fungi = "TRUE", anno_is_food = "TRUE", anno_is_homo_sapiens = "TRUE", anno_is_lacto_phage = "TRUE"
)

STUDY_B_PERMUTATIONS <- 150000L
STUDY_WEIGHT_MODE    <- "equal"
STUDY_STAT_MODE      <- "srlr"        # "srlr_paired" for the longitudinal arm
STUDY_WINSOR_Z       <- Inf # no winsorization

# GSEA convention: 1000 phenotype permutations is the GSEA default and what the
# method's own FDR q-value was calibrated on
GSEA_B_PERMUTATIONS <- 1000L

#' Load the study peptide library
#'
#' results/peptide_library.rds, not data/peplib.parquet: only the former carries
#' the anno_* columns that make up half of STUDY_RANK_COLS. Coerced to character
#' throughout to reproduce `peplib[] <- lapply(peplib, as.character)` in
#' R/03-analysis.R, which is what makes rank_feature_keep = "TRUE" match!!!
load_study_peplib <- function(path = "results/peptide_library.rds") {
  peplib <- readRDS(path)
  peplib[] <- lapply(peplib, as.character)
  peplib
}

#' compute_delta with the paper's settings and nothing else exposed
#'
#' @param x data frame with sample_id / peptide_id / exist / group column
#' @param group_col name of the two-level grouping column
#' @param peptide_library character-coerced library
#' @param rank_cols annotations to test; defaults to the study's full set
run_delta <- function(x,
                      group_col,
                      peptide_library,
                      rank_cols         = STUDY_RANK_COLS,
                      rank_feature_keep = STUDY_RANK_FEATURE_KEEP,
                      stat_mode         = STUDY_STAT_MODE,
                      paired_by         = NULL,
                      B_permutations    = STUDY_B_PERMUTATIONS,
                      log               = FALSE,
                      log_file          = "compute_delta.log") {
  # rank_feature_keep must only name columns that are actually being tested,
  # otherwise compute_delta filters on an annotation it never built.
  keep <- rank_feature_keep[intersect(names(rank_feature_keep), rank_cols)]
  if (length(keep) == 0L) keep <- NULL

  res <- phiper::compute_delta(
    x                 = x,
    exist_col         = "exist",
    rank_cols         = rank_cols,
    group_cols        = group_col,
    peptide_library   = peptide_library,
    B_permutations    = B_permutations,
    weight_mode       = STUDY_WEIGHT_MODE,
    stat_mode         = stat_mode,
    winsor_z          = STUDY_WINSOR_Z,
    rank_feature_keep = keep,
    paired_by         = paired_by,
    log               = log,
    log_file          = log_file
  )
  as.data.frame(res)
}

# =============================================================================
# 2) annotation -> peptide sets
# =============================================================================

#' Build GSEA gene sets from the DELTA annotation definition
#'
#' Reproduces how compute_delta enumerates features: every distinct non-missing
#' value of each rank column becomes one feature, except where
#' rank_feature_keep restricts a column to named values (the is_*/anno_is_*
#' flags, which are only tested in their TRUE state). Sets are then intersected
#' with `universe` so both methods rank the same peptides.
#'
#' VERIFIED against a real study run. compute_delta silently restricts itself to
#' peptides detected in at least one sample of the analysis, and reports every
#' annotation left holding at least one such peptide. Given the same detected
#' universe and min_size = 1, this function reproduces the feature list of
#' results/results/kid_serum_T2_vs_kid_serum_T8/DELTA_framework/delta_table.csv
#' exactly: 2632 of 2632 annotations, identical membership counts for every one,
#' no set present in one and absent from the other. That is what licenses the
#' claim that the benchmark tests the same features rather than a lookalike set.
#' Callers must therefore pass a `universe` of detected peptides - which is what
#' run_gsea enforces per analysis - and leave min_size at 1.
#'
#' @return named list of integer indices into `universe`
build_gene_sets <- function(peptide_library,
                            universe,
                            rank_cols         = STUDY_RANK_COLS,
                            rank_feature_keep = STUDY_RANK_FEATURE_KEEP,
                            min_size          = 1L) {
  lib <- peptide_library[peptide_library$peptide_id %in% universe, , drop = FALSE]
  pep_idx <- match(lib$peptide_id, universe)

  sets <- list()
  meta <- list()

  for (rc in rank_cols) {
    if (!rc %in% names(lib)) {
      warning("rank column absent from library, skipped: ", rc)
      next
    }
    vals <- lib[[rc]]
    keep_vals <- rank_feature_keep[[rc]]

    ok <- !is.na(vals) & nzchar(vals)
    if (!is.null(keep_vals)) ok <- ok & vals %in% keep_vals

    if (!any(ok)) next

    split_idx <- split(pep_idx[ok], vals[ok])
    split_idx <- split_idx[lengths(split_idx) >= min_size]
    if (length(split_idx) == 0L) next

    names(split_idx) <- paste(rc, names(split_idx), sep = "||")
    sets <- c(sets, split_idx)
    meta[[rc]] <- data.frame(
      set_id  = names(split_idx),
      rank    = rc,
      feature = sub("^[^|]*\\|\\|", "", names(split_idx)),
      size    = lengths(split_idx),
      stringsAsFactors = FALSE
    )
  }

  list(sets = lapply(sets, sort.int), meta = do.call(rbind, c(meta, list(make.row.names = FALSE))))
}

#' Attach the peptide-set key R/10 deduplicates on
#'
#' The validation has to count hypotheses the way the paper does, and R/10 counts
#' one test per distinct peptide set. Sets come from build_gene_sets() on the
#' peptides detected in this analysis, which is the universe compute_delta uses,
#' and are hashed exactly as delta_stratum_keys() in R/25-utils.R does. A stratum
#' whose rebuilt size disagrees with n_peptides_used is flagged and left
#' un-collapsed, as in delta_attach_keys().
#'
#' @param res run_delta() output
#' @param peptide_library character-coerced library
#' @param detected peptide ids with at least one positive in this analysis
#' @param spiked optional peptide ids carrying planted signal; adds n_spiked
delta_attach_set_keys <- function(res, peptide_library, detected, spiked = NULL) {
  sets <- build_gene_sets(peptide_library, universe = detected)
  keys <- data.frame(
    rank               = sets$meta$rank,
    feature            = sets$meta$feature,
    n_peptides_rebuilt = lengths(sets$sets, use.names = FALSE),
    pep_set_hash       = vapply(
      sets$sets,
      function(i) digest::digest(sort(unique(detected[i])), algo = "sha1"),
      character(1), USE.NAMES = FALSE
    ),
    stringsAsFactors = FALSE
  )
  if (!is.null(spiked)) {
    keys$n_spiked <- vapply(sets$sets, function(i) sum(detected[i] %in% spiked),
                            integer(1), USE.NAMES = FALSE)
  }

  out <- left_join(res, keys, by = c("rank", "feature"))
  out$key_verified <- !is.na(out$pep_set_hash) &
    out$n_peptides_rebuilt == out$n_peptides_used
  out
}

# =============================================================================
# 3) peptide-level statistics
# =============================================================================

#' Two-proportion score statistic per peptide
#'
#' The binary-data analogue of GSEA's signal-to-noise ranking metric. Positive
#' means higher prevalence in level 2 of `group`. Peptides that are constant
#' across all samples carry no information and are given 0 rather than NaN.
#'
#' @param mat sparse or dense samples x peptides 0/1 matrix
#' @param group vector of length nrow(mat) with exactly two levels
peptide_stat_unpaired <- function(mat, group) {
  lv <- levels(as.factor(group))
  stopifnot(length(lv) == 2L)

  # group sums as a matrix product rather than by subsetting rows; this is
  # called once per permutation, and repeatedly slicing rows out of a sparse
  # column-compressed matrix costs far more than the single sparse product
  g2 <- as.numeric(group == lv[2])
  g1 <- 1 - g2
  n1 <- sum(g1); n2 <- sum(g2)

  x1 <- as.numeric(crossprod(g1, mat))
  x2 <- as.numeric(crossprod(g2, mat))

  p1 <- x1 / n1
  p2 <- x2 / n2
  pp <- (x1 + x2) / (n1 + n2)

  se <- sqrt(pp * (1 - pp) * (1 / n1 + 1 / n2))
  z  <- (p2 - p1) / se
  z[!is.finite(z)] <- 0
  z
}

#' McNemar signed statistic per peptide, for the paired arm
#'
#' Mirrors stat_mode = "srlr_paired": evidence comes only from discordant
#' pairs. `pair_id` identifies the matched unit, `group` which side of the pair
#' a sample sits on. Positive means gained in level 2
peptide_stat_paired <- function(mat, group, pair_id) {
  lv <- levels(as.factor(group))
  stopifnot(length(lv) == 2L)

  s1 <- split(seq_along(group), pair_id)
  # keep only complete pairs with one sample on each side
  ok <- vapply(s1, function(ix) {
    g <- group[ix]
    length(ix) == 2L && all(lv %in% g)
  }, logical(1))
  s1 <- s1[ok]
  stopifnot("no complete pairs" = length(s1) > 0L)

  i1 <- vapply(s1, function(ix) ix[group[ix] == lv[1]][1], integer(1))
  i2 <- vapply(s1, function(ix) ix[group[ix] == lv[2]][1], integer(1))

  m1 <- mat[i1, , drop = FALSE]
  m2 <- mat[i2, , drop = FALSE]

  # discordance counted from the marginals and the concordant-positive count
  # Writing it as colSums(m1 * (1 - m2)) would densify: for a sparse matrix
  # (1 - m2) is a dense object the size of the whole peptide grid.
  both <- as.numeric(Matrix::colSums(m1 * m2))
  s1   <- as.numeric(Matrix::colSums(m1))
  s2   <- as.numeric(Matrix::colSums(m2))

  b  <- s1 - both   # present at level 1, lost at level 2
  cc <- s2 - both   # gained at level 2

  z <- (cc - b) / sqrt(b + cc)
  z[!is.finite(z)] <- 0
  z
}

# =============================================================================
# 4) enrichment score
# =============================================================================

#' weighted running-sum enrichment scores for every set, in one pass
#'
#' Evaluated only at the k positions where the running sum turns, rather than
#' walking all N ranks, so cost is O(N log N + sum of set sizes) per call
#' instead of O(N * number of sets). That is what makes 1000 phenotype
#' permutations affordable.
#'
#' @param stat peptide statistic, length N, aligned to the set indices
#' @param sets list of integer index vectors
#' @param weight_p exponent on |stat|; 1 is the GSEA default
es_all_sets <- function(stat, sets, weight_p = 1) {
  N   <- length(stat)
  ord <- order(stat, decreasing = TRUE, method = "radix")
  rankpos <- integer(N)
  rankpos[ord] <- seq_len(N)
  w_sorted <- abs(stat[ord])^weight_p

  vapply(sets, function(idx) {
    pos <- sort.int(rankpos[idx], method = "radix")
    k <- length(pos)
    if (k == 0L || k >= N) return(NA_real_)

    w  <- w_sorted[pos]
    NR <- sum(w)
    # a set whose peptides all have statistic 0 carries no signal at all
    if (NR <= 0) return(0)

    C    <- cumsum(w)
    miss <- (pos - seq_len(k)) / (N - k)

    # running sum just after each hit, and just before each hit; the walk ends
    # at exactly 0, so 0 is always a candidate for the downward excursion
    top <- max(C / NR - miss)
    bot <- min(c(0, c(0, C[-k]) / NR - miss))

    if (top > -bot) top else bot
  }, numeric(1))
}

# =============================================================================
# 5) GSEA with phenotype permutation
# =============================================================================

#' Standard GSEA benchmark
#'
#' Permutes the sample labels, re-derives every peptide statistic and re-scores
#' every set, giving a null that keeps the joint distribution of the peptides
#' intact. NES, nominal p and FDR q follow Subramanian et al. (2005): the null
#' is normalised within sign, the nominal p is the one-sided tail on the
#' same-sign null, and q is the ratio of the null tail proportion to the
#' observed tail proportion, made monotone in |NES|.
#'
#' Peptides never detected in the supplied samples are dropped before ranking -
#' the standard GSEA filter for non-expressed genes, since a block of tied
#' zeroes only dilutes the miss penalty. This is not merely a GSEA convention
#' here: compute_delta applies the identical restriction internally! so the
#' filter is what keeps the two methods on the same peptides rather than what
#' separates them. min_size is 1 for the same reason - DELTA reports
#' single-peptide annotations, so dropping them would make the comparison
#' incomplete at exactly the small-annotation end the reviewer asked about.
#'
#' @param mat samples x peptides 0/1 matrix, column names are peptide ids
#' @param group two-level grouping vector, length nrow(mat)
#' @param gene_sets output of build_gene_sets(), built on colnames(mat)
#' @param pair_id optional matched-pair id; switches to the McNemar statistic
#'   and to within-pair label swaps as the permutation
run_gsea <- function(mat,
                     group,
                     gene_sets,
                     B        = GSEA_B_PERMUTATIONS,
                     pair_id  = NULL,
                     weight_p = 1,
                     min_size = 1L) {
  sets <- gene_sets$sets
  meta <- gene_sets$meta

  paired <- !is.null(pair_id)
  stat_fun <- if (paired) {
    function(g) peptide_stat_paired(mat, g, pair_id)
  } else {
    function(g) peptide_stat_unpaired(mat, g)
  }

  stat_obs <- stat_fun(group)

  # restrict to detected peptides and re-index the sets onto the reduced universe
  detected <- which(as.numeric(Matrix::colSums(mat)) > 0)
  keep_map <- integer(ncol(mat))
  keep_map[detected] <- seq_along(detected)

  sets_r <- lapply(sets, function(idx) {
    v <- keep_map[idx]
    v[v > 0L]
  })
  big <- lengths(sets_r) >= min_size
  sets_r <- sets_r[big]
  meta   <- meta[match(names(sets_r), meta$set_id), , drop = FALSE]

  if (length(sets_r) == 0L) {
    return(data.frame())
  }

  es_obs <- es_all_sets(stat_obs[detected], sets_r, weight_p)

  # --- phenotype permutation ---------------------------------------------------
  es_null <- matrix(NA_real_, nrow = length(sets_r), ncol = B)
  for (b in seq_len(B)) {
    g_perm <- if (paired) {
      # swap the two members of a pair for a random subset of pairs
      g <- group
      prs <- unique(pair_id)
      flip <- prs[runif(length(prs)) < 0.5]
      sel <- pair_id %in% flip
      lv <- levels(as.factor(group))
      g[sel] <- ifelse(group[sel] == lv[1], lv[2], lv[1])
      g
    } else {
      sample(group)
    }
    st <- stat_fun(g_perm)
    es_null[, b] <- es_all_sets(st[detected], sets_r, weight_p)
  }

  # --- normalisation, nominal p and FDR q, all within sign -----------------------
  pos_mean <- apply(es_null, 1, function(v) { v <- v[v > 0]; if (length(v)) mean(v) else NA_real_ })
  neg_mean <- apply(es_null, 1, function(v) { v <- v[v < 0]; if (length(v)) mean(abs(v)) else NA_real_ })

  norm_by <- ifelse(es_obs >= 0, pos_mean, neg_mean)
  nes_obs <- ifelse(is.na(norm_by) | norm_by == 0, NA_real_, es_obs / norm_by)

  nes_null <- es_null / ifelse(es_null >= 0,
                               matrix(pos_mean, nrow(es_null), ncol(es_null)),
                               matrix(neg_mean, nrow(es_null), ncol(es_null)))

  # nominal p: one-sided tail against the same-sign part of this set's own null
  p_nom <- vapply(seq_along(es_obs), function(i) {
    v <- es_null[i, ]
    if (is.na(es_obs[i])) return(NA_real_)
    if (es_obs[i] >= 0) {
      v <- v[v >= 0]
      if (!length(v)) return(1 / (B + 1))
      (sum(v >= es_obs[i]) + 1) / (length(v) + 1)
    } else {
      v <- v[v < 0]
      if (!length(v)) return(1 / (B + 1))
      (sum(v <= es_obs[i]) + 1) / (length(v) + 1)
    }
  }, numeric(1))

  # GSEA FDR q: null tail proportion over observed tail proportion, pooled over
  # all sets, computed separately for the positive and negative NES halves
  all_null <- as.numeric(nes_null)
  all_null <- all_null[is.finite(all_null)]
  obs_ok   <- nes_obs[is.finite(nes_obs)]

  null_pos <- sort(all_null[all_null >= 0])
  null_neg <- sort(all_null[all_null <  0])
  obs_pos  <- sort(obs_ok[obs_ok >= 0])
  obs_neg  <- sort(obs_ok[obs_ok <  0])

  # proportion of v at or above x, and at or below x, for sorted v
  frac_ge <- function(x, v) {
    if (!length(v)) return(rep(NA_real_, length(x)))
    (length(v) - findInterval(x, v, left.open = TRUE)) / length(v)
  }
  frac_le <- function(x, v) {
    if (!length(v)) return(rep(NA_real_, length(x)))
    findInterval(x, v) / length(v)
  }

  q_gsea <- rep(NA_real_, length(nes_obs))
  ok  <- is.finite(nes_obs)
  pos <- ok & nes_obs >= 0
  neg <- ok & nes_obs <  0

  if (any(pos)) {
    num <- frac_ge(nes_obs[pos], null_pos)
    den <- frac_ge(nes_obs[pos], obs_pos)
    q_gsea[pos] <- pmin(1, num / den)
  }
  if (any(neg)) {
    num <- frac_le(nes_obs[neg], null_neg)
    den <- frac_le(nes_obs[neg], obs_neg)
    q_gsea[neg] <- pmin(1, num / den)
  }
  q_gsea[!is.finite(q_gsea)] <- NA_real_

  data.frame(
    rank        = meta$rank,
    feature     = meta$feature,
    set_id      = meta$set_id,
    set_size    = lengths(sets_r),
    ES          = es_obs,
    NES         = nes_obs,
    p_perm      = p_nom,
    q_gsea      = q_gsea,
    B           = B,
    stringsAsFactors = FALSE
  )
}

# =============================================================================
# 6) shared reporting helpers
# =============================================================================

# median of chi-squared(1), for the genomic-control inflation factor
CHISQ1_MEDIAN <- 0.4549364

#' Annotation-size bins, shared by the type-1 and power reports
make_size_bin <- function(x) {
  cut(x,
      breaks = c(-Inf, 1, 2, 5, 10, 25, 50, 100, 250, 500, 1000, Inf),
      labels = c("1", "2", "3-5", "6-10", "11-25", "26-50", "51-100",
                 "101-250", "251-500", "501-1000", "1000+"),
      right = TRUE)
}

#' Set up multicore futures and single-threaded BLAS
#'
#' Nested parallelism is the usual way these simulations fall over: every
#' worker would otherwise start its own BLAS thread pool.
setup_parallel <- function(n_cores, max_gb = 40) {
  Sys.setenv(OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
  options(future.globals.maxSize = max_gb * 1024^3, future.scheduling = 1)
  original <- future::plan()
  if (.Platform$OS.type == "windows") {
    future::plan(future::multisession, workers = n_cores)
  } else if (n_cores > 1L) {
    future::plan(future::multicore, workers = n_cores)
  } else {
    future::plan(future::sequential)
  }
  original
}
