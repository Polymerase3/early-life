#!/usr/bin/env bash
#SBATCH --job-name=delta-power-agg
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --account=ccr
#SBATCH --partition=xeon_0384
#SBATCH --qos=normal
#SBATCH --no-requeue
#
# Collection pass for the power grid. RUN_SIMULATION=FALSE skips the simulation
# loop and rebuilds power_summary.csv and the figures from whatever is in
# power/raw, so it also gives an interim read while the array is still running.
#
# N_UNIVERSE must match what the array ran with - it is recorded in the outputs
# and used when the summaries are labelled.
set -euo pipefail

PROJECT="${PROJECT:-/lisc/data/scratch/ccr/MFK/delta_validation_natmed}"
ENV_PREFIX="${ENV_PREFIX:-$PROJECT/envs/delta-validation}"

module load Conda
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$ENV_PREFIX"

cd "$PROJECT"

Rscript R/40-delta-validation-power.R \
  N_SIM=500 N_UNIVERSE=9025 RUN_SIMULATION=FALSE
