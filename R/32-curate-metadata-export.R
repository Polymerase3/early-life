## Curate per-sample metadata for database export.
## Joins metas_clean (dyad-level) onto sample_metadata (one row per sample),
## collapses timepoint-specific feeding variables, curates names, and recodes
## the timepoint back to the M/W/P notation.

library(dplyr)
library(readr)

## -- load ---------------------------------------------------------------------
sm <- read_csv(
  "data/sample_metadata.csv",
  show_col_types = FALSE,
  col_types = cols(
    subject_id = col_character(),
    run_id     = col_character(),
    plate_id   = col_character()
  )
)
m <- readRDS("data/metas_clean.rds")

## -- curate variable names (non-collapsed) ------------------------------------
rename_map <- c(
  id_mother                 = "next_id_mother",
  family_id                 = "FAMILY",
  infant_antibiotics_birth  = "infant_birthcard_med_antibiotics_T195_J01CA_B",
  gestage_birth_week_string = "birth_birthcard_reg_gestational_age_week_string",
  gestage_source            = "birth_birthcard_reg_source",
  delivery_mode_birthcard   = "baby_birthcard_delivery_mode",
  feeding_mode_birth        = "Feeding_mode_Birth",
  risk_cd                   = "risk_CD",
  risk_cd_bin               = "risk_CD_bin"
)
m <- dplyr::rename(m, !!!rename_map)

## helper join keys (kept separate from the variables we attach)
m$.link_infant <- m$id_infant
m$.link_mother <- sub("^LLNEXT", "", m$id_mother)

attach_vars <- setdiff(names(m), c(".link_infant", ".link_mother"))

## -- kid_serum: 1:1 on infant id ----------------------------------------------
sm_kid <- sm %>%
  dplyr::filter(big_group == "kid_serum") %>%
  dplyr::left_join(
    m %>% dplyr::select(.link_infant, dplyr::all_of(attach_vars)),
    by = c("subject_id" = ".link_infant")
  )

## -- mom_serum / mom_milk: join on mother id ----------------------------------
## twin mothers map to >1 dyad: collapse infant-level fields (agree -> keep,
## differ -> NA); mother-level fields are identical across twins.
collapse_u <- function(x) {
  u <- unique(x[!is.na(x)])
  if (length(u) == 1L) u[[1]] else NA
}

moms <- m %>%
  dplyr::group_by(.link_mother) %>%
  dplyr::summarise(
    dplyr::across(dplyr::all_of(attach_vars), collapse_u),
    .groups = "drop"
  )

sm_mom <- sm %>%
  dplyr::filter(big_group %in% c("mom_serum", "mom_milk")) %>%
  dplyr::left_join(moms, by = c("subject_id" = ".link_mother"))

## -- recombine (one row per sample) -------------------------------------------
joined <- dplyr::bind_rows(sm_kid, sm_mom)

## -- unified, timepoint-specific feeding_mode (BF / MF / FF) ------------------
## feedmode_m3 has messier categories than the ffq series; recode to BF/MF/FF.
recode_fm3 <- function(x) {
  dplyr::case_when(
    x == "BF"    ~ "BF",
    x == "FF"    ~ "FF",
    x == "FF/BF" ~ "MF",
    TRUE         ~ NA_character_   # incl. "Otherwise_namely:" and NA
  )
}

## Birth <- feedmode_birth; M1/M6/M12 <- ffq_complex_*;
## M3 <- ffq_complex_M3, falling back to recoded feedmode_m3 when NA.
feeding_mode_by_tp <- function(df) {
  tc  <- df$timepoint_recoded
  out <- rep(NA_character_, nrow(df))
  out[tc == "T2"] <- df$feedmode_birth[tc == "T2"]
  out[tc == "T4"] <- df$ffq_complex_M1[tc == "T4"]
  out[tc == "T7"] <- df$ffq_complex_M6[tc == "T7"]
  out[tc == "T8"] <- df$ffq_complex_M12[tc == "T8"]
  i6 <- tc == "T6"
  out[i6] <- dplyr::coalesce(df$ffq_complex_M3[i6],
                             recode_fm3(df$feedmode_m3[i6]))
  out
}

## ffq_simple kept as-is, collapsed to its matching sample timepoint
ffq_map <- c(T4 = "M1", T6 = "M3", T7 = "M6", T8 = "M12")
pick_ffq_simple <- function(df) {
  out <- rep(NA_character_, nrow(df))
  for (tc in names(ffq_map)) {
    col <- paste0("ffq_simple_", ffq_map[[tc]])
    idx <- df$timepoint_recoded == tc
    out[idx] <- df[[col]][idx]
  }
  out
}

joined <- joined %>%
  dplyr::mutate(
    feeding_mode = feeding_mode_by_tp(.),
    ffq_simple   = pick_ffq_simple(.),
    age_years = round(
      dplyr::if_else(
        big_group == "kid_serum",
        months_since_birth / 12,
        suppressWarnings(as.numeric(mother_delivery_age)) + months_since_birth / 12
      ), 2),
    sex = dplyr::if_else(
      big_group == "kid_serum",
      dplyr::recode(infant_sex, male = "M", female = "F"),
      "F"
    )
  )

## -- recode timepoint back to M/W/P notation ----------------------------------
tp_back <- c(
  T0 = "P12", T1 = "P28", T2 = "B",  T3 = "W2", T4 = "M1",
  T5 = "M2",  T6 = "M3",  T7 = "M6", T8 = "M12"
)
joined$timepoint <- unname(tp_back[joined$timepoint_recoded])
joined <- joined %>%
  dplyr::select(-dplyr::any_of("dyade")) %>%   # drop raw dyade from sample_metadata
  dplyr::rename(dyade = dyade_recoded)

## -- final column order -------------------------------------------------------
## keep ONLY clean sample identifiers + curated metas_clean-derived variables.
id_cols <- c(
  "sample_id", "subject_id", "run_id", "plate_id", "big_group",
  "dyade", "timepoint", "months_since_birth", "age_years", "sex"
)
drop_meta <- c(
  "id_infant", "id_mother", "infant_sex",
  "feedmode_birth", "feeding_mode_birth", "feedmode_m3",
  "feedmode_m3_txt", "feedmode_m3_bin",
  "gestage_birth_week_string", "delivery_mode_birthcard"
)
ffq_raw   <- grep("^ffq_(simple|complex)_M", attach_vars, value = TRUE)
meta_cols <- c(
  setdiff(attach_vars, c(drop_meta, ffq_raw)),
  "ffq_simple", "feeding_mode"
)

out <- joined %>%
  dplyr::select(dplyr::all_of(id_cols), dplyr::all_of(meta_cols))

## -- write --------------------------------------------------------------------
dir.create("data/metadata_database_export", showWarnings = FALSE)
readr::write_csv(out, "data/metadata_database_export/metadata_database_export.csv")

cat("Wrote", nrow(out), "rows x", ncol(out), "cols to",
    "data/metadata_database_export/metadata_database_export.csv\n")
