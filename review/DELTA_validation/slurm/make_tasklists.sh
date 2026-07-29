#!/usr/bin/env bash
# Generates the SLURM array task lists for the type-I simulation.
#
# Each line is "<cell> <iter_from> <iter_to>", consumed by the array scripts via
# $SLURM_ARRAY_TASK_ID. Splitting the work by iteration range is safe because
# the seed in R/39 is 632961 + cell * 1000 + iteration: it depends on the pair
# only, never on execution order or on how the range was carved up. A slice
# therefore computes exactly what one long serial run would have computed.
set -euo pipefail

N_ITER=${N_ITER:-500}
OUT="$(cd "$(dirname "$0")" && pwd)"

# Cell indices are fixed by the order R/39 builds `grid`, which is always
# constructed whole (balanced, then richness, then paired) regardless of what
# this script runs:
#   1-5    balanced   n/group = 5, 10, 20, 40, all
#   6-9    richness   lambda  = 0.5, 0.75, 0.9, 1.0
#   10-13  paired     pairs   = 5, 10, 20, all
#
# Never pass ARMS= to R/39 from these jobs. Subsetting the arms renumbers the
# grid - ARMS=richness alone would shift cells 6-9 to 1-4 - and every seed with
# it, silently producing iterations that do not belong with the rest.
#
# Cells 5 and 13 use every anchor and cost roughly 3.5x the others per
# iteration, so they get more cores and smaller chunks to keep walltime even.
CHEAP_CELLS="1 2 3 4 6 7 8 9 10 11 12"
HEAVY_CELLS="5 13"
CHEAP_CHUNK=${CHEAP_CHUNK:-25}
HEAVY_CHUNK=${HEAVY_CHUNK:-10}

emit () {
  local cells="$1" chunk="$2" file="$3"
  : > "$file"
  for g in $cells; do
    for (( from=1; from<=N_ITER; from+=chunk )); do
      to=$(( from + chunk - 1 ))
      (( to > N_ITER )) && to=$N_ITER
      printf '%s %s %s\n' "$g" "$from" "$to" >> "$file"
    done
  done
  printf '%6d tasks -> %s\n' "$(wc -l < "$file")" "$file"
}

emit "$CHEAP_CELLS" "$CHEAP_CHUNK" "$OUT/tasklist_cheap.txt"
emit "$HEAVY_CELLS" "$HEAVY_CHUNK" "$OUT/tasklist_heavy.txt"

cat <<EOF

Set --array to match the counts above:
  cheap: --array=1-$(wc -l < "$OUT/tasklist_cheap.txt")%60
  heavy: --array=1-$(wc -l < "$OUT/tasklist_heavy.txt")%40
EOF
