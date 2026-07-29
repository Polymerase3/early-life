#!/usr/bin/env bash
#SBATCH --job-name=delta-t1-agg
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --account=ccr
#SBATCH --partition=xeon_0384
#SBATCH --qos=normal
#SBATCH --no-requeue
#
# Collection pass. RUN_SIMULATION=FALSE skips the simulation loop entirely and
# rebuilds every summary and figure from whatever is in type1/raw, so this is
# also how to get an interim read while the arrays are still running. This is
# the only job that aggregates - the array tasks pass AGGREGATE=FALSE.
#
# The limits are sized for the full run, not a slice: 13,000 CSVs collapse into
# a ~1.2 GB combined frame, and the QQ figure draws every one of its ~30M rows.
set -euo pipefail

PROJECT="${PROJECT:-/lisc/data/scratch/ccr/MFK/delta_validation_natmed}"
ENV_PREFIX="${ENV_PREFIX:-$PROJECT/envs/delta-validation}"

module load Conda
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$ENV_PREFIX"

cd "$PROJECT"

Rscript R/39-delta-validation-type1.R N_ITER=500 RUN_SIMULATION=FALSE
