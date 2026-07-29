#!/usr/bin/env bash
# Builds the conda environment and installs phiper + phiperio into it.
# Run once, on the LiSC login node. Takes roughly 20-40 minutes.
#
#   bash review/DELTA_validation/slurm/setup_env.sh
#
# The env lives at <root>/envs/delta-validation. The central envs under
# /lisc/opt/sw/... are not user-writable and none of them is an R environment,
# so a private one is unavoidable; keeping it on scratch matches the pattern
# already in use for beer_env and keeps ~100k files out of the home quota.
set -euo pipefail

PROJECT="${PROJECT:-/lisc/data/scratch/ccr/MFK/delta_validation_natmed}"
ENV_PREFIX="${ENV_PREFIX:-$PROJECT/envs/delta-validation}"

module load Conda

echo "== creating $ENV_PREFIX =="
mkdir -p "$(dirname "$ENV_PREFIX")"
conda env create -p "$ENV_PREFIX" -f "$PROJECT/review/DELTA_validation/slurm/environment.yml"

echo "== activating =="
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$ENV_PREFIX"

echo "== installing phiperio + phiper from GitHub =="
# upgrade = "never" is load-bearing. Without it remotes reaches past conda and
# updates dependencies from CRAN, which mixes CRAN binaries into a conda tree
# and breaks it. Everything phiper needs is already in the env.
Rscript -e '
  remotes::install_github("Polymerase3/phiperio", upgrade = "never", build_vignettes = FALSE)
  remotes::install_github("Polymerase3/phiper",   upgrade = "never", build_vignettes = FALSE)
'

echo
echo "== verifying =="
Rscript "$PROJECT/review/DELTA_validation/slurm/verify_env.R"

cat <<EOF

Environment ready at:
  $ENV_PREFIX

Put this in the sbatch scripts (they already read ENV_PREFIX):
  export ENV_PREFIX=$ENV_PREFIX
EOF
