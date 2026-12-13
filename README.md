# Early-life antibody repertoires in Lifelines NEXT

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)

Analysis code for the PhIP-Seq study of maternal and infant antibody
repertoires (serum and breast milk, pregnancy to 12 months) in the Lifelines
NEXT cohort. Frozen at publication. The data are not in this repository; see
the paper's Data availability statement. The few participant IDs the code needs
(`R/01`, `R/04`, `R/45`) are read from `data/participant_ids.csv`, which is not
distributed either.

## Setup

R 4.3.2. Two versions of the in-house package
[phiper](https://github.com/Polymerase3/phiper) are needed, in separate
libraries (they cannot be installed side by side):

| phiper | Scripts | Install |
|---|---|---|
| 0.2.6 | `R/01`–`R/32` except `R/05`; `R/37`, `R/39`, `R/40`, `R/42`, `R/43` | `install.packages("phiper_0.2.6.tar.gz", repos = NULL, type = "source")` |
| 0.4.2 | `R/05`, `R/33`–`R/36`, `R/38`, `R/41`, `R/44`, `R/45` | `remotes::install_github("Polymerase3/phiper")` |

The `Dockerfile` builds the 0.2.6 environment the published results were
computed in. `Rscript tools/check_scripts.R static` checks that every script
parses and calls only functions its phiper version has.

Demo (96 infant serum samples at M3, pseudonymised IDs, under 5 minutes on
0.2.6): `Rscript demo/demo.R`.

## Run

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
| Extended Data Fig. 5 | `R/07-heatmaps.R` |
| Extended Data Fig. 8 | `R/30` |
| Extended Data Fig. 9 | `R/44` |
| Extended Data Table 1, multiplicity table | `Rscript R/10-fdr.R --study-wide` |
| Supplementary Table S13 | `Rscript R/10-fdr.R --supp-s13` (after `R/30` and `--study-wide`) |

Not produced here: Fig. 1a–b, Fig. 4a–c, Fig. 5 and Extended Data Figs 6–7
(co-authors' analyses), Extended Data Fig. 2a–b, 2d and 2f, and Extended
Data Fig. 4 (predecessor project).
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
