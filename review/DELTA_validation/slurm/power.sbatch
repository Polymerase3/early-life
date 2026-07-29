#!/usr/bin/env bash
#SBATCH --job-name=delta-power
#SBATCH --array=1-416%60
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --account=ccr
#SBATCH --partition=xeon_0384
#SBATCH --qos=normal
#SBATCH --no-requeue
#
# Power simulation. One array task per grid cell: 6 templates x 8 group sizes
# x 8 annotation sizes x 2 methods, filtered to n_peptides <= template size,
# leaves 416 cells. Each writes one CSV holding all N_SIM sims for that cell.
#
# Parallelism here is over sims (furrr), not inside compute_delta as in R/39,
# and simulate_one calls set.seed(seed_base + sim_i) explicitly with
# furrr_options(seed = NULL). Results are therefore independent of core count.
# seed_base is built from match() on the template name and the two grid values,
# never from the grid row index, so running a subset of cells cannot shift a
# seed - there is no equivalent of R/39's ARMS trap.
#
# Cost is dominated by GSEA, which rescores the whole N_UNIVERSE ranked list on
# every permutation and so scales with n_per_group while being independent of
# annotation size. DELTA cells are minutes; only GSEA needs the wall time below.
#
# Timings measured over 68 GSEA cells of array 5539830 (16 cores, N_SIM = 500,
# N_UNIVERSE = 9025), as median (max) minutes: n=30 103 (157), n=60 108 (203),
# n=100 138 (224), n=200 223 (239). That is roughly 53 + 0.85 * n minutes, so
# n = 400 is ~6.5 h typical and ~10 h on the slowest node. The spread is node
# heterogeneity: --partition is advisory here and tasks land anywhere from xeon
# to zen5. An earlier estimate of 0.35 s per unit n per sim was low by 6-10x.
#
# --time must therefore stay well above 4 h for the n >= 200 cells. Note LiSC
# sets OverTimeLimit = 60 min, so a task is actually killed at --time + 1 h;
# under the old --time=03:00:00 that meant a hard 4 h wall, which every n = 400
# cell overran, losing the whole cell (a cell writes its CSV only when done).
set -euo pipefail

PROJECT="${PROJECT:-/lisc/data/scratch/ccr/MFK/delta_validation_natmed}"
ENV_PREFIX="${ENV_PREFIX:-$PROJECT/envs/delta-validation}"

module load Conda
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$ENV_PREFIX"

cd "$PROJECT"

echo "task $SLURM_ARRAY_TASK_ID: grid cell $SLURM_ARRAY_TASK_ID, ${SLURM_CPUS_PER_TASK} cores"

# N_UNIVERSE = 9025 is the number of peptides detected in at least one anchor,
# i.e. exactly the universe R/39's GSEA ran on. It is not a free parameter: the
# enrichment score depends on set size relative to list length, so this value
# determines GSEA's power. The previous default of 20000 matched nothing in the
# data and bootstrap-duplicated the 9025-entry prevalence pool to fill itself.
Rscript R/40-delta-validation-power.R \
  N_CORES="$SLURM_CPUS_PER_TASK" \
  MAX_GB=24 \
  N_SIM=500 \
  N_UNIVERSE=9025 \
  AGGREGATE=FALSE \
  CELL="$SLURM_ARRAY_TASK_ID"
