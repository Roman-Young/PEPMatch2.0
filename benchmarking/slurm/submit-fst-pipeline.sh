#!/bin/bash
# Submit the final-branch timing as two chained SLURM steps:
#
#   fst-build (old + new)  --afterok-->  fst-timing (one node, 64 threads)
#
# old = feature/short-targets as it was (one k per batch, its own reversed k rule).
# new = feature/per-length-k-short-targets (every query and every short entry at its own k,
#       at most 5; one engine call for every k).
# Logs go to ~/projects/pepmatch/slurm-logs/ and results to
# ~/projects/pepmatch/results/final-short-targets-<stamp>/, both outside the repo.
#
# Usage (from the repo root, on branch bench/per-length-k-short-targets, after `git fetch origin`):
#     SMOKE=1 bash benchmarking/slurm/submit-fst-pipeline.sh    # FIRST: minutes, tiny sizes
#     bash benchmarking/slurm/submit-fst-pipeline.sh            # the real run
# Env overrides: OLD_COMMIT, NEW_COMMIT, EXTRA (more script flags, e.g. EXTRA="--tiers A,B").
set -euo pipefail

SLURM_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE="$HOME/projects/pepmatch"
LOGS="$BASE/slurm-logs"
STAMP="$(date +%Y%m%d-%H%M%S)"
export OLD_COMMIT="${OLD_COMMIT:-c23095c}"
export NEW_COMMIT="${NEW_COMMIT:-b461095}"
if [[ "${SMOKE:-0}" == "1" ]]; then
  export RUN_DIR="$BASE/results/final-short-targets-smoke-$STAMP"
  export EXTRA="--smoke ${EXTRA:-}"
  TIME=(--time=02:00:00)
else
  export RUN_DIR="$BASE/results/final-short-targets-$STAMP"
  export EXTRA="${EXTRA:-}"
  TIME=()
fi
mkdir -p "$LOGS" "$RUN_DIR"

build=$(sbatch --parsable --export=ALL --output="$LOGS/%x-%j.out" --error="$LOGS/%x-%j.err" \
        "$SLURM_DIR/run-fst-build.sbatch")
timing=$(sbatch --parsable --export=ALL --dependency=afterok:"$build" ${TIME[@]+"${TIME[@]}"} \
         --output="$LOGS/%x-%j.out" --error="$LOGS/%x-%j.err" "$SLURM_DIR/run-fst-timing.sbatch")

[[ "${SMOKE:-0}" == "1" ]] && MODE=" (SMOKE)" || MODE=""
echo "final branch timing${MODE}: old $OLD_COMMIT vs new $NEW_COMMIT"
echo "  build   = $build"
echo "  timing  = $timing  (held on $build)"
echo "  results = $RUN_DIR"
echo
echo "Queue:  squeue -u \$USER -o '%.12i %.12j %.8T %.10M %.20E'"
echo "Logs:   $LOGS/fst-build-$build.out   $LOGS/fst-timing-$timing.out"
