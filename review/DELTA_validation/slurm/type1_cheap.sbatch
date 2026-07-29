#!/usr/bin/env bash
#SBATCH --job-name=delta-t1-cheap
#SBATCH --array=1-220%60
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --account=ccr
#SBATCH --partition=xeon_0384
#SBATCH --qos=normal
#SBATCH --no-requeue
#
# Type-I simulation, the eleven cells with <= 80 samples.
#
# cpus-per-task must stay >= 2. compute_delta branches on nbrOfWorkers(): with
# two or more workers every work unit gets its own L'Ecuyer stream via
# future.seed with chunk.size = 1, so results are identical at any core count
# >= 2. With exactly one worker it falls back to a plain loop over the ambient
# RNG and produces different numbers that must not be pooled with the rest.
set -euo pipefail

PROJECT="${PROJECT:-/lisc/data/scratch/ccr/MFK/delta_validation_natmed}"
ENV_PREFIX="${ENV_PREFIX:-$PROJECT/envs/delta-validation}"
TASKLIST="$PROJECT/review/DELTA_validation/slurm/tasklist_cheap.txt"

# Conda only - LiSC documents that conda environments are not to be combined
# with environment modules, so there is deliberately no `module load R` here.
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
  MAX_GB=24 \
  N_ITER=500 \
  AGGREGATE=FALSE \
  CELL="$CELL" \
  ITER_FROM="$ITER_FROM" \
  ITER_TO="$ITER_TO"
