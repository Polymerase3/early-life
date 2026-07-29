#!/usr/bin/env bash
#SBATCH --job-name=delta-t1-heavy
#SBATCH --array=1-100%40
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=05:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --account=ccr
#SBATCH --partition=xeon_0384
#SBATCH --qos=normal
#SBATCH --no-requeue
#
# Type-I simulation, the two cells that use every anchor (balanced_all,
# paired_all). Same core-count caveat as the cheap array: never drop below 2.
#
# paired_all is the one cell whose cost is not yet measured - it depends on how
# many anchors pair up across plates. The 5h walltime assumes it costs up to
# twice balanced_all. If tasks time out, halve HEAVY_CHUNK in make_tasklists.sh
# and resubmit; finished iterations are skipped on restart, nothing is redone.
set -euo pipefail

PROJECT="${PROJECT:-/lisc/data/scratch/ccr/MFK/delta_validation_natmed}"
ENV_PREFIX="${ENV_PREFIX:-$PROJECT/envs/delta-validation}"
TASKLIST="$PROJECT/review/DELTA_validation/slurm/tasklist_heavy.txt"

module load Conda
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$ENV_PREFIX"

cd "$PROJECT"

read -r CELL ITER_FROM ITER_TO < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$TASKLIST")
if [[ -z "${CELL:-}" ]]; then
  echo "no task on line $SLURM_ARRAY_TASK_ID of $TASKLIST" >&2
  exit 1
fi

echo "task $SLURM_ARRAY_TASK_ID: cell $CELL, iterations $ITER_FROM-$ITER_TO, ${SLURM_CPUS_PER_TASK} cores"

Rscript R/39-delta-validation-type1.R \
  N_CORES="$SLURM_CPUS_PER_TASK" \
  MAX_GB=48 \
  N_ITER=500 \
  AGGREGATE=FALSE \
  CELL="$CELL" \
  ITER_FROM="$ITER_FROM" \
  ITER_TO="$ITER_TO"
