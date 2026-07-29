source("R/25-utils.R")
library(phiper)
library(phiperio)
library(dplyr)
library(tidyr)
library(readr)
library(digest)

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

con <- ps$meta$con

## -- gestational age (weeks) per subject from upstream LLNEXT metadata --------
ga <- readr::read_tsv(
  "data/Metadata_LLNEXT_including_feedingmode.txt",
  show_col_types = FALSE
) %>%
  dplyr::transmute(
    subject_id = sub("^LLNEXT", "", as.character(next_id_infant)),
    gestage_weeks = round(as.numeric(birth_birthcard_reg_gestational_age_weeks))
  ) %>%
  dplyr::filter(!is.na(subject_id)) %>%
  dplyr::distinct(subject_id, .keep_all = TRUE)

## -- collect sample-level metadata (one row per sample_id) --------------------
raw_sm <- ps$data_long %>%
  dplyr::select(-peptide_id, -exist, -fold_change) %>%
  dplyr::distinct() %>%
  dplyr::collect()

## -- helpers -------------------------------------------------------------------
hash12 <- function(x) {
  substr(digest::digest(as.character(x), algo = "sha256", serialize = FALSE), 1, 12)
}
anon <- function(v, prefix) {
  u <- unique(as.character(v))
  hashed <- ifelse(is.na(u), NA_character_,
                   paste0(prefix, vapply(u, hash12, character(1))))
  unname(setNames(hashed, u)[as.character(v)])
}

derive_var <- function(df, var, level_map) {
  out <- rep(NA_character_, nrow(df))
  for (lv in names(level_map)) {
    cols <- grep(paste0("_", var, "_", lv, "$"), names(df),
                 value = TRUE, perl = TRUE)
    if (!length(cols)) next
    mat <- as.matrix(df[cols])
    hit <- rowSums(mat == 1L, na.rm = TRUE) > 0
    out[hit & is.na(out)] <- level_map[[lv]]
  }
  out
}
derive_siblings <- function(df) {
  out <- rep(NA_character_, nrow(df))
  yes_cols <- grep("_T\\d+_siblings$",    names(df), value = TRUE, perl = TRUE)
  no_cols  <- grep("_T\\d+_no_siblings$", names(df), value = TRUE, perl = TRUE)
  if (length(yes_cols)) {
    hit <- rowSums(as.matrix(df[yes_cols]) == 1L, na.rm = TRUE) > 0
    out[hit] <- "yes"
  }
  if (length(no_cols)) {
    hit <- rowSums(as.matrix(df[no_cols]) == 1L, na.rm = TRUE) > 0
    out[hit & is.na(out)] <- "no"
  }
  out
}

## -- clean sample metadata ----------------------------------------------------
sm <- raw_sm %>%
  dplyr::select(-dplyr::matches("(_CDrisk_|_lockdown_)"), -dyade) %>%
  dplyr::left_join(ga, by = "subject_id") %>%
  dplyr::mutate(months_since_birth = round(months_since_birth * 2) / 2) %>%
  dplyr::mutate(
    delivery_mode  = derive_var(., "delmode",  c(VG = "vaginal",  CS = "csection")),
    delivery_place = derive_var(., "delplace", c(home = "home",   hospital = "hospital")),
    feeding_mode   = derive_var(., "feeding",  c(BF = "breast",   MF = "mixed_or_formula")),
    infant_sex     = derive_var(., "sex",      c(male = "male",   female = "female")),
    preterm        = derive_var(., "preterm",  c(yes = "yes",     no = "no")),
    smoking        = derive_var(., "smoking",  c(yes = "yes",     no = "no")),
    siblings       = derive_siblings(.)
  ) %>%
  dplyr::select(
    -dplyr::matches("^(mom_serum|kid_serum|mom_milk|mom_kid_serum)_T\\d+(_.*)?$")
  )

## -- anonymize identifiers (keep originals for parquet join) ------------------
sm_clean <- sm %>%
  dplyr::mutate(
    sample_id_orig = sample_id,
    sample_id      = anon(sample_id,     "SAM_"),
    subject_id     = anon(subject_id,    "SUB_"),
    run_id         = anon(run_id,        "RUN_"),
    plate_id       = anon(plate_id,      "PLT_"),
    dyade_recoded  = anon(dyade_recoded, "DYD_")
  )

## -- sample-level metadata CSV ------------------------------------------------
sm_clean %>%
  dplyr::select(-sample_id_orig) %>%
  readr::write_csv("data/sample_metadata_ega.csv")

## -- full long parquet (peptide × sample, with anonymized + cleaned meta) ----
sm_for_join <- sm_clean %>%
  dplyr::rename(sample_id_anon = sample_id) %>%
  dplyr::select(sample_id_orig, sample_id_anon, dplyr::everything())

duckdb::dbWriteTable(con, "sm_for_join_tmp", sm_for_join, overwrite = TRUE)

joined <- ps$data_long %>%
  dplyr::select(sample_id_orig = sample_id,
                peptide_id, exist, fold_change) %>%
  dplyr::inner_join(dplyr::tbl(con, "sm_for_join_tmp"),
                    by = "sample_id_orig") %>%
  dplyr::select(-sample_id_orig) %>%
  dplyr::rename(sample_id = sample_id_anon)

DBI::dbExecute(
  con,
  sprintf(
    "COPY (%s) TO '%s' (FORMAT PARQUET);",
    dbplyr::sql_render(joined),
    "data/phiper_validated_babies_ega.parquet"
  )
)

DBI::dbExecute(con, "DROP TABLE IF EXISTS sm_for_join_tmp;")
