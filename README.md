# Early Life - Lifelines NEXT Analysis

[![phiper](https://img.shields.io/badge/phiper-Polymerase3%2Fphiper-blue)](https://github.com/Polymerase3/phiper)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![Lifecycle: stable](https://lifecycle.r-lib.org/articles/figures/lifecycle-stable.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)
[![Project Status: inactive](https://www.repostatus.org/badges/latest/inactive.svg)](https://www.repostatus.org/#inactive)

This repository contains a frozen analysis pipeline for PhIP-Seq early-life antibody repertoire data from the Lifelines NEXT cohort.
The goal is reproducibility, not ongoing development.

This repository contains the analysis code written by **Mateusz Franciszek Kolek (MFK)** for a scientific article based on the **Lifelines NEXT** cohort. The study examines the PhIP-Seq antibody repertoires of mothers and their infants using serum and breast milk samples across multiple timepoints.

---

## System Requirements

**Operating system:** Linux (tested on Ubuntu 22.04 / kernel 6.17, x86\_64). The pipeline should run on any modern Linux distribution; macOS is untested but likely compatible. Windows is not supported.

**RAM:** ≥ 64 GB recommended for the full Lifelines NEXT dataset. The demo script runs comfortably in < 8 GB.

**R version:** ≥ 4.2.0 (tested on R 4.4.x).

**Required CRAN / Bioconductor packages:**

| Package | Purpose |
|---------|---------|
| `stringr`, `stringi` | String manipulation |
| `magrittr` | Pipe operator |
| `data.table` | Fast tabular data |
| `MASS` | Statistical methods |
| `ggplot2`, `ggpubr`, `ggExtra`, `ggsignif`, `ggnewscale`, `ggbreak` | Visualisation |
| `dplyr`, `tidyr`, `purrr`, `forcats`, `tibble` | Tidyverse data wrangling |
| `lme4`, `lmerTest`, `multilevelTools`, `JWileymisc` | Mixed-effects modelling |
| `extraoperators` | Extended operators |
| `showtext` | Custom fonts |
| `DBI`, `duckdb`, `dbplyr` | In-process SQL / parquet I/O |
| `knitr`, `kableExtra`, `htmltools`, `webshot2` | Table rendering |
| `magick` | Image processing |
| `mclust` | Gaussian mixture models |
| `readxl`, `readr`, `writexl` | Spreadsheet I/O |
| `glue`, `fs` | String interpolation / filesystem |
| `DescTools`, `corrplot` | Descriptive statistics |
| `wesanderson`, `RColorBrewer`, `randomcoloR` | Colour palettes |
| `tidytext` | Text mining |
| `Rtsne` | t-SNE |
| `Matrix` | Sparse matrices |
| `plotly`, `htmlwidgets`, `rgl` | Interactive graphics |
| `scales` | Scale helpers |
| `withr` | Scoped side effects |
| `pak` | Fast package installation |

**In-house package:** `phiper`. 0.2.6 for the main pipeline (`R/01`–`R/32`, source
tarball included) and 0.4.2 for the review and validation scripts (`R/33` onwards).
See Installation below.

---

## Installation

Estimated time: **< 5 minutes** on a standard internet connection.

### 1. Install phiper: two versions, by design

This repository spans two phiper releases. That is intentional, not drift:

| Scripts | phiper | Why |
|---|---|---|
| `R/01`–`R/32` (main pipeline) | **0.2.6** | written against the 0.2.6 API |
| `R/33`–`R/40` (review, DELTA validation) | **0.4.2** | written later, against the current API |

The main pipeline installs from the tarball in the repository root:

```r
install.packages("phiper_0.2.6.tar.gz", repos = NULL, type = "source")
```

The review and validation scripts need the current release:

```r
# install.packages("remotes")
remotes::install_github("Polymerase3/phiper")   # 0.4.2
```

**The two are not interchangeable, and not co-installable in one library.** 0.4.2
removed 21 exports the main pipeline calls (`phip_convert()`, `add_exist()`,
`get_peptide_library()`, `ph_prevalence_compare()`, `expand_phip_data()`,
`get_peptide_meta()`, `phip_use_montserrat()` and `compute_alpha_diversity()`
renamed to `compute_alpha()`), and added the `compute_alpha()`/`compute_pop()`
pair that `R/33-review-batch-effects.R` uses. Running `R/01`–`R/32` under 0.4.2
fails at the first data-loading call rather than at an obvious point.

To work on both in one checkout, keep the versions in separate libraries and
select one per session:

```r
.libPaths(c("~/R/phiper-0.2.6", .libPaths()))   # main pipeline
.libPaths(c("~/R/phiper-0.4.2", .libPaths()))   # R/33 onwards
```

No script in one generation calls the other generation's API, so the boundary at
`R/33` is clean. `tools/check_scripts.R` enforces it: every `phiper::` call is
resolved against the NAMESPACE of *its own* target version, and it runs in CI on
every push. It needs no phiper installation: 0.2.6 is read from the tarball and
0.4.2 from the snapshot in `tools/phiper_0.4.2_NAMESPACE`.

### 2. Install all CRAN dependencies

```r
# install.packages("pak")   # run once if pak is not available
pak::pkg_install(c(
  "stringr", "magrittr", "data.table", "MASS", "ggplot2",
  "multilevelTools", "dplyr", "ggpubr", "tidyr", "lmerTest",
  "lme4", "extraoperators", "JWileymisc", "showtext",
  "DBI", "duckdb", "dbplyr", "knitr", "kableExtra", "htmltools",
  "webshot2", "magick", "ggExtra", "mclust", "readxl",
  "stringi", "glue", "purrr", "forcats", "DescTools",
  "corrplot", "tibble", "wesanderson", "tidytext", "Rtsne",
  "Matrix", "plotly", "randomcoloR", "scales", "readr",
  "ggsignif", "ggnewscale", "ggbreak", "RColorBrewer",
  "rgl", "htmlwidgets", "writexl", "fs", "withr", "pak"
))
```

---

## Demo

A small simulated PhIP-Seq dataset is provided in `demo/early_life_demo.parquet`. It contains a subset of peptides and samples representative of the full Lifelines NEXT data structure and runs in **< 5 minutes** on a standard laptop.

### Run the demo

```r
source("demo/demo.R")
```

This will:
1. Load `demo/early_life_demo.parquet` into a `phip_data` object using `phip_convert()`.
2. Compute per-sample PhIP-Seq richness.
3. Print a summary table and save a richness plot to `demo/demo_richness.png`.

Expected output: a PNG file `demo/demo_richness.png` and a printed richness summary table in the R console.

---

## Instructions for Use

To run the full analysis on your own PhIP-Seq data:

1. Place your long-format parquet file in `data/`. The expected columns (names are configurable in `phip_convert()`) are: `sampleID` (or `sample_id`), `peptideID` (or `peptide_id`), `exist`, `fold_change`, `input`, `count`.
2. Update the path in `R/01-data-prepare.R` (line 92):
   ```r
   data_long_path = "data/your_file.parquet"
   ```
3. Adjust `subject_id`, `peptide_id`, and other column names in `phip_convert()` to match your dataset.
4. Run the numbered scripts in order (`01-data-prepare.R` → `02-qc_counts.R` → …). Each script sources `R/25-utils.R` and `R/26-zzz.R` for shared utilities and comparison definitions.
5. Outputs (figures, tables) are written to `results/` and `main_figures/`.

Scripts `R/01`–`R/30` are the analysis pipeline behind the manuscript figures.
`R/31` onwards were added afterwards and are described below.

---

## Review and validation scripts (`R/31` onwards)

These scripts are not part of the figure pipeline. They cover data export and the
work done in response to peer review, and they are run on demand rather than in
sequence. `R/33` onwards require phiper 0.4.2 (see [phiper](#phiper)).

### Data export

| Script | Purpose |
|---|---|
| `R/31-save-meta.R` | Rebuilds the `phip_data` object from `data/phiper_validated_babies_full.parquet` under a preserved seed, joins the LLNEXT metadata, and writes the EGA submission artefacts (`data/sample_metadata_ega.csv`, `data/phiper_validated_babies_ega.parquet`). |
| `R/32-curate-metadata-export.R` | Curates per-sample metadata for database export: joins the dyad-level table onto the per-sample table, collapses the timepoint-specific feeding variables, and recodes timepoints back to M/W/P notation. Writes `data/metadata_database_export/`. |

### Batch effects and technical variation

Reviewers noted that compartment (milk vs serum), and to a lesser degree
timepoint, is nearly confounded with sequencing run, so group differences cannot
be cleanly separated from batch and IP efficiency. All three scripts answer this
using the **anchor samples**: the same serum sample IP'd in quadruplicate on
every plate, so variation between anchors is pure technical noise.

| Script | Purpose |
|---|---|
| `R/33-review-batch-effects.R` | Pulls the plate controls for the R25/R26/R27 plates and mirrors the run/plate diagnostics of `R/06-run-plate.R` on the anchors. Richness is the only alpha metric reported. Writes `review/batch_effects/`. |
| `R/34-delta-rarefaction-validation.R` | Rarefies away the anchor-derived technical component of the richness difference and re-runs DELTA, to test whether the reported features survive. Matters because DELTA tests absolute rather than relative differences, so alpha-diversity gaps can drive results. |
| `R/35-anchor-technical-correction.R` | For every comparison in the study, quantifies what percentage of the observed richness ratio is technical rather than biological. Same anchor logic as `R/34` without the rarefaction step. |

### DELTA validation

Reviewer comments 5 and 7 asked for a formal validation of DELTA: type-I and FDR
calibration, power, robustness to unequal richness and small *n*, and a benchmark
against an established method (GSEA). The anchors make an *empirical* null
possible, one that carries the real peptide correlation structure and prevalence
spectrum, which no parametric simulation reproduces. These scripts are built to
run on a SLURM cluster; see `review/DELTA_validation/slurm/DEPLOY.md`.

| Script | Purpose |
|---|---|
| `R/36-delta-validation-fetch-anchors.R` | Fetches every anchor control, builds the presence matrix and per-plate richness index. Produces the resource the other validation scripts draw on. |
| `R/37-delta-validation-common.R` | Shared settings, sourced by `R/39` and `R/40`. Holds the paper's DELTA configuration copied from `R/03-analysis.R`, the annotation to peptide-set construction (identical feature universe), and a standard GSEA implementation with phenotype permutation. |
| `R/38-delta-validation-prepare-templates.R` | Builds the effect templates for the power grid from real comparisons, so effect sizes, prevalence spectrum and wrong-direction fraction are realistic for this assay. |
| `R/39-delta-validation-type1.R` | Type-I error and FDR calibration, in three arms: `balanced` (random split within run), `richness` (split deliberately confounded with anchor richness) and `paired` (plate-matched anchors, `stat_mode = "srlr_paired"`). |
| `R/40-delta-validation-power.R` | Power of DELTA against GSEA over a grid of group sizes and annotation sizes, using the `R/38` templates. |

Results and the written-up methods live in `review/DELTA_validation/`, including
`METHODS_AND_RESULTS_DELTA_validation.qmd`.

---

## phiper

The analyses rely on the in-house R package **phiper**, at two versions:

- **0.2.6**: the main pipeline, `R/01`–`R/32`. Source tarball included in the
  root of this repository: `phiper_0.2.6.tar.gz`.
- **0.4.2**: the review and DELTA validation scripts, `R/33`–`R/40`, written
  after the 0.4.x API change. Installed from GitHub; its export list is vendored
  at `tools/phiper_0.4.2_NAMESPACE` so `tools/check_scripts.R` can verify those
  scripts without installing anything.

See [Installation](#1-install-phiper-two-versions-by-design) for why the two are
not interchangeable and how to keep both in one checkout.

The latest version of phiper is maintained at: https://github.com/Polymerase3/phiper

`R/05-richness-figure1.R` also loads **phiperio**, a companion I/O helper package. It is not required for the demo or any other script in this repository.

---

## R/ - analysis scripts

| File | Description |
|------|-------------|
| `01-data-prepare.R` | Loads packages, imports PhIP-Seq count data from parquet, processes ages and metadata, and exports prepared objects for downstream scripts. |
| `02-qc_counts.R` | Builds QC crosstables counting unique subjects and samples stratified by timepoint, group, sequencing run, and plate. |
| `03-analysis.R` | Main analysis script: implements POP (prevalence) and DELTA (differential abundance) frameworks with permutation testing, forest plots, and scatter plots. |
| `04-tsne-multiple-groups.R` | Computes 2D and 3D t-SNE ordinations on Kulczynski distance matrices; accepts command-line arguments (N_CORES, CMP_INDEX, CMP_KEY) for HPC array job execution. |
| `05-richness-figure1.R` | Generates richness and repertoire-stability plots with time-gradient colour coding per group (mom serum, kid serum, mom milk) using GAM smoothing and bootstrap confidence intervals. |
| `06-run-plate.R` | Counts samples per run/plate/group/timepoint and computes alpha-diversity (richness) stratified by sequencing run and plate with `rstatix` statistical comparisons. |
| `07-heatmaps.R` | Computes full pairwise Kulczynski repertoire similarity across all group × timepoint combinations and exports static ggplot2 similarity heatmaps with dyad-swapped ordering. |
| `07-outlier-detection.R` | Flags per-group richness outliers using Mahalanobis distance; produces histogram, QQ, and Mahalanobis distribution plots (SVG) and outlier CSV tables in `results/outliers/`. |
| `08-custom-scatters.R` | Produces custom scatter plots comparing prevalence percentages between groups. |
| `09-quick-look.R` | Preliminary visualization of DELTA results (forest plots, enrichment summaries) for a single comparison. |
| `10-fdr.R` | Applies Benjamini-Hochberg FDR correction and empirical-null FDR via locfdr on standardized test statistics across all comparisons. |
| `11-pcoa.R` | Performs PCoA (and optional NMDS) on Kulczynski distance matrices with ellipses and centroid plotting. |
| `12-descriptives.R` | Summary statistics for maternal age, gestational age, and categorical metadata variables. |
| `13-breast-milk-meta.R` | Significance counts and locfdr visualization grid for breast milk metadata comparisons. |
| `14-normal-meta.R` | FDR summary for selected kid-serum metadata comparisons (siblings, delivery mode, feeding, preterm status, etc.). |
| `15-replot-snippet.R` | Minimal script to reproduce a specific scatter plot (mom P12 vs. birth) from existing POP output. |
| `16-sankey-meta.R` | Alluvial/Sankey plots and t-SNE visualizations tracking feature significance trajectories across three timepoints. |
| `17-sankey-summary.R` | Heatmap summarizing metadata variable effects with preferential feature ordering and custom colour schemes. |
| `18-alex-flagellins.R` | POP and DELTA analysis of flagellin-specific peptides comparing presence/absence across sample groups. |
| `19-preterm-t2-bh-summary.R` | Focused Benjamini-Hochberg FDR analysis on preterm status at T2 with detailed significance counting. |
| `20-alex-flagellins-analysis.R` | Comprehensive flagellin analysis merged with microbiome data: richness, distance, POP, and DELTA comparisons. |
| `21-alex-fdr.R` | locfdr correction across all flagellin comparisons with summary tables and feature visualizations. |
| `22-alex-bubble.R` | Bubble plot of microbiome feature associations across timepoints (point size = effect magnitude, shape = significance). |
| `23-flags-summary.R` | Summary table of nominal and FDR-corrected significance counts for flagellin analyses by timepoint. |
| `24-sankey-fig2.R` | Sankey/alluvial plots, heatmaps, scatter plots, and t-SNE visualizations comparing feature significance across two specific comparisons. |
| `25-utils.R` | Shared utility functions used across scripts. |
| `26-zzz.R` | Centralised definition of all comparison pairs (group/metadata combinations) and their longitudinal status flags. |
| `27-richness.R` | Exports alpha-diversity tables (peptide to phylum ranks) and enrichment plots for `big_group × timepoint_recoded`; also computes kid_serum subgroup alpha-diversity and enrichment plots for 9 categorical metadata variables; outputs to `results/richness/` for the Shiny app. |
| `28-helpers-plot.R` | Shared helper module: `build_plotly_3d`/`build_plotly_2d` for interactive t-SNE scatter plots and `export_stability_heatmap_html` for exporting Kulczynski similarity matrices as self-contained Plotly HTML heatmaps. |
| `29-heatmaps-html.R` | Iterates over all group × timepoint state pairs, exports each as an interactive Plotly Kulczynski heatmap (with per-subject alpha-diversity tooltips) and a CSV to `results/heatmaps_html/`; sources `28-helpers-plot.R`. |
| `30-stability-meta.R` | Tests associations between kid_serum repertoire stability (Kulczynski, M0/M3/M12 contrasts) and categorical metadata (siblings, delivery mode/place, feeding, preterm, smoking, sex) using bootstrap mean-difference tests; exports an Excel table and violin+boxplots per variable. |

---

## slurm/

SLURM job scripts for running array jobs on the HPC cluster.
