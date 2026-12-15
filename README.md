# Early-life antibody repertoires in Lifelines NEXT

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)

Analysis code for the PhIP-Seq study of maternal and infant antibody
repertoires (serum and breast milk, pregnancy to 12 months) in the Lifelines
NEXT cohort. Frozen at publication. The data are not in this repository; see
the paper's Data availability statement. The few participant IDs the code needs
(`R/01`, `R/04`, `R/45`) are read from `data/participant_ids.csv`, which is not
distributed either.

## System requirements

- **Operating system:** Linux x86_64. The demo is run automatically on Ubuntu
  (GitHub Actions); the DELTA results were computed in a container built from
  the `Dockerfile` (`rocker/r-ver:4.3.2`). Installation and demo tested on
  Ubuntu 22.04.4 LTS (`rocker/r-ver:4.3.2`, R 4.3.2).
- **Software:** R 4.3.2 for DELTA, PERMANOVA, and the calibration and leave-one-out
  runs; R 4.5.2 for all other analyses. phiper itself needs R >= 4.1.0 and a C++17
  compiler.
  R packages are listed in the `Dockerfile`. Versions used (`sessionInfo()` in
  the image the DELTA results were computed in):

  ```
  R version 4.3.2 (2023-10-31)
  Platform: x86_64-pc-linux-gnu (64-bit)
  Running under: Ubuntu 22.04.4 LTS

  Matrix products: default
  BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3
  LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.20.so;  LAPACK version 3.10.0

  locale:
   [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C
   [3] LC_TIME=en_US.UTF-8        LC_COLLATE=en_US.UTF-8
   [5] LC_MONETARY=en_US.UTF-8    LC_MESSAGES=en_US.UTF-8
   [7] LC_PAPER=en_US.UTF-8       LC_NAME=C
   [9] LC_ADDRESS=C               LC_TELEPHONE=C
  [11] LC_MEASUREMENT=en_US.UTF-8 LC_IDENTIFICATION=C

  time zone: Etc/UTC
  tzcode source: system (glibc)

  attached base packages:
  [1] stats     graphics  grDevices utils     datasets  methods   base

  other attached packages:
   [1] withr_3.0.2           viridisLite_0.4.3     vegan_2.7-2
   [4] permute_0.9-10        tidyselect_1.2.1      tidyr_1.3.2
   [7] tibble_3.3.1          stringr_1.6.0         scales_1.4.0
  [10] RcppParallel_5.1.11-1 Rtsne_0.17            rlang_1.1.7
  [13] RColorBrewer_1.1-3    purrr_1.2.1           plotly_4.12.0
  [16] openxlsx_4.2.8.1      magrittr_2.0.4        locfdr_1.1-8
  [19] knitr_1.51            htmlwidgets_1.6.4     ggplot2_4.0.2
  [22] future.apply_1.20.1   future_1.69.0         duckdb_1.4.4
  [25] dplyr_1.2.0           digest_0.6.39         dbplyr_2.5.1
  [28] DBI_1.2.3             data.table_1.18.2.1   chk_0.10.0
  [31] Cairo_1.7-0           phiper_0.2.6

  loaded via a namespace (and not attached):
   [1] generics_0.1.4    lattice_0.21-9    stringi_1.8.7     listenv_0.10.0
   [5] evaluate_1.0.5    grid_4.3.2        fastmap_1.2.0     Matrix_1.6-1.1
   [9] jsonlite_2.0.0    zip_2.3.3         mgcv_1.9-0        httr_1.4.7
  [13] codetools_0.2-19  lazyeval_0.2.2    cli_3.6.5         parallelly_1.46.1
  [17] splines_4.3.2     otel_0.2.0        tools_4.3.2       parallel_4.3.2
  [21] globals_0.19.0    vctrs_0.7.1       R6_2.6.1          lifecycle_1.0.5
  [25] MASS_7.3-60       cluster_2.1.4     pkgconfig_2.0.3   pillar_1.11.1
  [29] gtable_0.3.6      glue_1.8.0        Rcpp_1.1.1        xfun_0.56
  [33] farver_2.1.2      nlme_3.1-163      htmltools_0.5.9   compiler_4.3.2
  [37] S7_0.2.1
  ```

- **In-house packages:** phiper 0.2.6, phiper 0.4.2 and phiperio 0.5.0.
- **Hardware:** the demo runs on a standard laptop. The full DELTA analysis was
  run on a Slurm cluster, requesting 16 CPU cores, 45 GB RAM and up to 90 minutes
  per comparison (`slurm/run_phiper_array.slurm`). No other non-standard hardware
  is needed.

## Installation

Run from the repository root. Typical install time on a normal desktop computer:
about 2 minutes (2 min 17 s for both steps below, measured in
`rocker/r-ver:4.3.2` with prebuilt binary packages on 4 CPU cores).

For the demo and the main pipeline (phiper 0.2.6):

```r
install.packages(c("remotes", "withr"))
remotes::install_local("phiper_0.2.6.tar.gz", upgrade = "never")
```

Some scripts need phiper 0.4.2 instead. The two versions cannot be installed side
by side, so use a separate library:

```r
dir.create("lib-phiper-0.4.2")
.libPaths(c("lib-phiper-0.4.2", .libPaths()))
remotes::install_github("Polymerase3/phiperio@cd3f886b5dfed8be36e32ed628cb48c40a7993d0", upgrade = "never") # 0.5.0
remotes::install_github("Polymerase3/phiper@d868da6c78bcd3aded3ba644e34104d2e1d8b8b2", upgrade = "never")   # 0.4.2
```

| phiper | Scripts |
|---|---|
| 0.2.6 | `R/01`–`R/32` except `R/05`; `R/37`, `R/39`, `R/40`, `R/42`, `R/43` |
| 0.4.2 | `R/05`, `R/33`–`R/36`, `R/38`, `R/41`, `R/44`, `R/45` |

`Rscript tools/check_scripts.R static` checks that every script parses and calls
only functions its phiper version has.

## Demo

`demo/early_life_demo.parquet` holds 96 infant serum samples at month 3
(97,866 peptides, pseudonymised IDs). Run from the repository root:

```sh
Rscript demo/demo.R
```

**Expected run time:** under 5 minutes on a standard laptop.

**Expected output:** the plot `demo/demo_richness.png` and this summary of enriched
peptides per sample, printed to the console:

| group_char | n_samples | mean_rich | median_rich | sd_rich |
|---|---|---|---|---|
| kid_serum_T6_feeding_BF (breastfed) | 56 | 560.6 | 556.0 | 276.2 |
| kid_serum_T6_feeding_MF (mixed-fed) | 40 | 509.4 | 558.5 | 235.4 |

## Use with your own data

1. Prepare a long-format Parquet file with one row per sample and peptide, and the
   columns `sample_id`, `peptide_id`, `subject_id`, `group_char`, `exist`
   (1 = enriched, 0 = not enriched) and `fold_change`.
2. Set `demo_path` in `demo/demo.R` to your file. If your column names differ,
   change them in the `phip_convert()` call.
3. Run the script. `phip_convert()` returns the data object that the other phiper
   functions take as input.

The [phiper website](https://polymerase3.github.io/phiper/) has function
documentation and a full tutorial. It describes the current phiper release, so some
function names differ from 0.2.6.

## Run the study pipeline

All scripts run from the repository root.

```sh
Rscript R/01-data-prepare.R              # builds data/phiper_validated_babies_full.parquet
Rscript R/02-qc_counts.R                 # sample counts (results/sample_sizes)
sbatch  slurm/run_phiper_array.slurm     # R/03: POP + DELTA, one task per comparison, B = 150,000
Rscript R/10-fdr.R                       # BH within each comparison -> delta_table_fdr.csv
```

The breast-milk comparisons run the same way from a second root
(`slurm/build_mom_milk_cmp_keys.R`, then `slurm/run_phiper_milk_array.slurm`);
their FDR step is `Rscript R/10-fdr.R results/results_milk`. The figure scripts
below then read `results/`.

## Figures and tables

| Item | Script |
|---|---|
| Fig. 1c–d | `R/12`, `R/02` |
| Fig. 1e | `R/05` |
| Fig. 1f | `R/04` |
| Fig. 1g, 1i; Fig. 2a–c, 2h; Fig. 3a–c, 3h | `R/07-heatmaps.R` |
| Fig. 1h; Fig. 2d–f; Fig. 3d–f; Fig. 6c–h | `R/08` |
| Fig. 2g | `R/11` |
| Fig. 3g | `R/24` |
| Fig. 4d–e | `R/18` → `R/20` → `R/21`, then `R/23` (4d) and `R/22` (4e) |
| Fig. 6a–b | `R/17` |
| Extended Data Fig. 1 | `R/02` |
| Extended Data Fig. 2c, 2e | `R/07-heatmaps.R` |
| Extended Data Fig. 3a–e / 3f–g / 3h | `R/06` / `R/33` / `R/34` |
| Extended Data Fig. 4 | `R/44` |
| Extended Data Fig. 6 | `R/07-heatmaps.R` |
| Extended Data Fig. 9 | `R/30` |
| Extended Data Table 1, multiplicity table | `Rscript R/10-fdr.R --study-wide` |
| Supplementary Table S13 | `Rscript R/10-fdr.R --supp-s13` (after `R/30` and `--study-wide`) |

Not produced here: Fig. 1a–b, Fig. 4a–c, Fig. 5 and Extended Data Figs 7–8
(co-authors' analyses), Extended Data Fig. 2a–b, 2d and 2f, and Extended
Data Fig. 5 (predecessor project).
Scripts that write Source Data or final-size Extended Data panels put them in
`review_round2/`, which is local and not part of this repository.

## Reviewer analyses

| Script | What it does |
|---|---|
| `R/33`, `R/34`, `R/35` | Batch effects: plate anchors, anchor-calibrated rarefaction of DELTA, technical share of richness ratios |
| `R/36`–`R/40` | DELTA validation: anchors, shared settings, effect templates, type-I/FDR, power vs GSEA (SLURM) |
| `R/41` | Vaccination (DKTP-Hib-HepB, pneumococcal) comparisons at M3 and M12 |
| `R/42`, `R/43` | Breast milk with W2/M2 pooled into M1/M3 (Fig. 3 re-run) |
| `R/45` | PCoA coloured by species-level richness |

## License

GPL-3.0, see `LICENSE.md`.
