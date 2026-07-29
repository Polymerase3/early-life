# Deploying the type-I simulation on LiSC

Target: 13 grid cells x 500 iterations = 6,500 null datasets, each scored by
both DELTA and GSEA. ~2,900 core-hours.

Root: `/lisc/data/scratch/ccr/MFK/delta_validation_natmed`

Everything lives under it, including the conda environment. Every script reads
`PROJECT` and `ENV_PREFIX` from the environment and defaults to the paths below,
so nothing needs editing unless you move the root.

## Layout

```
delta_validation_natmed/
├── R/
│   ├── 37-delta-validation-common.R      sourced by 39
│   └── 39-delta-validation-type1.R       the simulation
├── data/review_validation/
│   ├── anchors_exist.rds                 772 anchors x detected peptides
│   └── anchor_richness.csv               richness + run/plate per anchor
├── results/
│   └── peptide_library.rds               44-col library with the anno_* columns
├── envs/delta-validation/                conda env (~100k files, built in step 4)
└── review/DELTA_validation/
    ├── slurm/                            everything in this directory
    │   ├── logs/                         SLURM stdout/stderr
    │   └── tasklist_{cheap,heavy}.txt    generated in step 5
    └── type1/raw/                        output, one CSV per method per iteration
```

`R/39` uses paths relative to the root (`data/review_validation`,
`results/peptide_library.rds`, `review/DELTA_validation/type1`) and every job
does `cd "$PROJECT"` first, so this layout has to stay as-is.

---

## 1. SLURM settings (already filled in)

All three jobs run as:

```
--account=ccr  --partition=xeon_0384  --qos=normal  --no-requeue
```

`xeon_0384` is the default partition and the largest CPU-only one (16 nodes);
everything with `t4x1`, `l40sx2`, `rtxx2`, `a30x4`, `h200x2` or `l4x3` in the
name carries GPUs this job has no use for. `zen2_1024` is the other CPU-only
option (4 nodes, more memory per node) if `xeon_0384` is congested.

The `ccr` association has no `MaxJobs` and `MaxSubmit` 100100, so the `%60` and
`%40` concurrency caps are ours to choose, not limits being worked around.
Partition `TIMELIMIT` is infinite, so the `--time` values are self-imposed
estimates; a task that overruns is killed but loses only its unfinished
iterations.

## 2. Copy from the local machine

Run **on the laptop**. 23 MB total. Creates the tree shown above.

```bash
LOCAL=~/Documents/ccr_job/early_life_final
DEST=kolek@lisc:/lisc/data/scratch/ccr/MFK/delta_validation_natmed

rsync -av --relative \
  "$LOCAL/./R/" \
  "$LOCAL/./review/DELTA_validation/slurm/" \
  "$LOCAL/./data/review_validation/anchors_exist.rds" \
  "$LOCAL/./data/review_validation/anchor_richness.csv" \
  "$LOCAL/./results/peptide_library.rds" \
  "$DEST/"
```

Never add `--delete`: the conda env lives inside the root and would be wiped.

Deliberately **not** copied: `review/DELTA_validation/type1/raw/`. Those 131
iterations came from a different environment; mixing them with cluster output is
the one outcome to avoid. The cluster generates all 6,500 itself.

Also not needed: anything `R/36` uses (reticulate, arrow, the noxDB venv). It
already ran locally and its output is the two `data/review_validation` files.

## 3. Build the environment (~20-40 min, once)

```bash
cd /lisc/data/scratch/ccr/MFK/delta_validation_natmed
bash review/DELTA_validation/slurm/setup_env.sh
```

Creates `envs/delta-validation` from `environment.yml`, installs `phiperio` then
`phiper` from GitHub with `upgrade = "never"`, and runs `verify_env.R`. Do not
proceed until it prints `environment OK`.

`r-base` is pinned to 4.5 because every `r-*` package on conda-forge is
currently built against r45. Unpinned, the solve takes r-base 4.6.1 and either
fails or quietly mangles the tree.

## 4. Generate the task lists

```bash
cd /lisc/data/scratch/ccr/MFK/delta_validation_natmed
mkdir -p review/DELTA_validation/slurm/logs
N_ITER=500 bash review/DELTA_validation/slurm/make_tasklists.sh
```

Expect `220 tasks` and `100 tasks`. If those differ, update `--array` in the two
sbatch files to match.

## 5. Smoke test one task before submitting 320

```bash
export PROJECT=/lisc/data/scratch/ccr/MFK/delta_validation_natmed
export ENV_PREFIX=$PROJECT/envs/delta-validation
module load Conda
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$ENV_PREFIX"
cd "$PROJECT"

Rscript R/39-delta-validation-type1.R N_CORES=8 N_ITER=500 CELL=1 ITER_FROM=1 ITER_TO=1
```

About a minute. Writes
`review/DELTA_validation/type1/raw/{delta,gsea}_balanced_5_iter01.csv`.
If that works, everything works.

## 6. Submit

```bash
cd /lisc/data/scratch/ccr/MFK/delta_validation_natmed/review/DELTA_validation/slurm
c=$(sbatch --parsable type1_cheap.sbatch)
h=$(sbatch --parsable type1_heavy.sbatch)
sbatch --dependency=afterany:$c:$h type1_aggregate.sbatch
```

Monitor with `squeue -u $USER`; failures land in `slurm/logs/`.

`afterany`, not `afterok`. `afterok` needs *every* array task to exit 0, so one
systematic failure strands the collection pass on work that is sitting complete
on disk, which is exactly what happened on 2026-07-21, when a faceting bug in
the figure section killed 229 tasks *after* they had written their CSVs.
Collection is idempotent and reads whatever `raw/` holds, so it should run and
be judged on its output rather than gated on a clean sweep.

The array tasks pass `AGGREGATE=FALSE`; the collection pass leaves it at its
default of `TRUE`. Without that split every task rebuilds every summary from
every CSV written so far, and ~100 of them race on the same 1.2 GB write.

## 7. Bring the results back

```bash
rsync -av \
  kolek@lisc:/lisc/data/scratch/ccr/MFK/delta_validation_natmed/review/DELTA_validation/type1/ \
  ~/Documents/ccr_job/early_life_final/review/DELTA_validation/type1_cluster/
```

Into `type1_cluster/`, not `type1/`, so the local 30-iteration run stays separate
rather than silently merging with it.

---

## Restarting

Every iteration writes its own CSV and existing ones are skipped, so resubmit the
same arrays after any failure and only the missing work runs. Seeds are
`632961 + cell * 1000 + iteration`, a function of the pair alone, so a restart
reproduces exactly what an uninterrupted run would have produced.

**Never pass `ARMS=` to `R/39` from these jobs.** Subsetting the arms renumbers
the grid (`ARMS=richness` alone shifts cells 6-9 to 1-4) and changes every seed
with it.

**Never run a task with `--cpus-per-task=1`.** `compute_delta` takes a different
code path at one worker, over the ambient RNG instead of per-element L'Ecuyer
streams. It does not error; it just produces numbers that belong to no other run.
`verify_env.R` checks this, the sbatch files pin 8 and 16.

## Power simulation (R/40)

Independent of the type-I run: same environment, same data files, nothing extra
to copy. 416 grid cells (6 templates x 8 group sizes x 8 annotation sizes x 2
methods, filtered to `n_peptides <= template size`), one array task per cell,
`N_SIM=500`. About 500 core-hours.

```bash
cd /lisc/data/scratch/ccr/MFK/delta_validation_natmed/review/DELTA_validation/slurm
p=$(sbatch --parsable power.sbatch)
sbatch --dependency=afterany:$p power_aggregate.sbatch
```

`afterany` for the same reason as the type-I arrays, and `R/40` parallelises
over sims with **furrr**, which is only reachable at the first `future_map`
call. A missing `furrr` does not stop the script from loading, so it surfaces
as 416 tasks failing seconds in. `verify_env.R` checks for it explicitly.

One task per cell, so `--array=1-416` needs no task list. `review/DELTA_validation/power/grid.csv`
maps each array index back to its configuration when something fails; re-run
individual cells with `--array=<comma-separated list>`.

Unlike R/39 there is no seeding trap: `seed_base` is built from `match()` on the
template name and the two grid values, never from the grid row index, so running
any subset of cells is safe. Core count does not affect results either:
`simulate_one` sets its own seed per sim and `furrr_options(seed = NULL)` leaves
it alone.

### N_UNIVERSE

Set to **9025**, the number of peptides detected in at least one anchor: the
exact universe R/39's GSEA ran on. This is not a nuisance parameter. GSEA's
enrichment score depends on set size relative to ranked-list length, so
`N_UNIVERSE` determines GSEA's power and therefore the headline comparison. The
earlier default of 20000 matched nothing in the data (the full library is
357,190) and filled itself by bootstrap-duplicating the 9025-entry prevalence
pool. It also drives ~98% of the compute, being linear in `N_UNIVERSE` and
independent of annotation size.

Change it in both `power.sbatch` and `power_aggregate.sbatch` together, and
delete `power/raw/` first, because cells already computed at a different universe are
not comparable with new ones and skip-existing will silently keep them.

### Why GSEA gets a background and DELTA does not

GSEA's enrichment score walks the ranked list of every peptide, adding on set
members and subtracting on non-members. If the set is the whole list nothing
subtracts, the walk is monotone, and ES takes the same value for the observed
data and for every permutation: a degenerate statistic, not merely a
miscalibrated one. Sample permutation cannot fix this because the statistic
itself is defined relative to the list. DELTA aggregates within the annotation
and has no such requirement. Both methods receive bit-identical target draws;
GSEA additionally receives a signal-free background with `prop1 == prop2`.

## Moving the root

```bash
cd review/DELTA_validation/slurm
sed -i 's|/lisc/data/scratch/ccr/MFK/delta_validation_natmed|/new/path|' \
  setup_env.sh type1_*.sbatch DEPLOY.md
```

Then regenerate the task lists. They hold no paths, but the sbatch files locate
them via `PROJECT`.
