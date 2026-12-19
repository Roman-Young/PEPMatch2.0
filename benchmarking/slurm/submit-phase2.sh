#!/bin/bash
# Submit phase 2 (whole-branch checks against master) as two chained SLURM steps:
#
#   p2-build (master + branch)  --afterok-->  p2-check (one node, 64 threads)
#
# master = upstream master, the commit the integration branch is built on.
# branch = integration/perlenk-bestmatch-reversal (per-length k, best match with indels,
#          the reverse (Short Targets) search, counts with Forward / Reverse).
# Logs go to ~/projects/pepmatch/slurm-logs/ and results to
# ~/projects/pepmatch/results/phase2-<stamp>/, both outside the repo.
#
# Usage (from the repo root, on branch bench/phase2, after `git fetch origin`):
#     BRANCH_COMMIT=<sha> SMOKE=1 bash benchmarking/slurm/submit-phase2.sh    # FIRST: minutes, tiny sizes
#     BRANCH_COMMIT=<sha> bash benchmarking/slurm/submit-phase2.sh            # the real run
# BRANCH_COMMIT is required (no default, so a rerun never checks a stale commit).
# Env overrides: MASTER_COMMIT, HARNESS_REF (default origin/bench/phase2), EXTRA (more script flags, e.g.
#                EXTRA="--parts oracles" or EXTRA="--sets mixed --modes mm2").
set -euo pipefail

SLURM_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE="$HOME/projects/pepmatch"
LOGS="$BASE/slurm-logs"
STAMP="$(date +%Y%m%d-%H%M%S)"
export MASTER_COMMIT="${MASTER_COMMIT:-a24ddd6}"
: "${BRANCH_COMMIT:?set BRANCH_COMMIT to the integration commit to check}"; export BRANCH_COMMIT
if [[ "${SMOKE:-0}" == "1" ]]; then
  export RUN_DIR="$BASE/results/phase2-smoke-$STAMP"
  export EXTRA="--smoke ${EXTRA:-}"
  TIME=(--time=02:00:00)
else
  export RUN_DIR="$BASE/results/phase2-$STAMP"
  export EXTRA="${EXTRA:-}"
  TIME=()
fi
mkdir -p "$LOGS" "$RUN_DIR"
# A frozen copy of the harness (script, query sets, oracles) in the run folder, so a later
# checkout or pull in the repo cannot change it while the job runs.
export HARNESS_REF="${HARNESS_REF:-origin/bench/phase2}"
mkdir -p "$RUN_DIR/harness"
git -C "$SLURM_DIR/../.." archive "$HARNESS_REF" benchmarking/scripts/phase2-check.py benchmarking/queries \
  benchmarking/proteomes/betacoronaviruses.fasta pepmatch/tests/indel2_brute_force.py | tar -x -C "$RUN_DIR/harness"

build=$(sbatch --parsable --export=ALL --output="$LOGS/%x-%j.out" --error="$LOGS/%x-%j.err" \
        "$SLURM_DIR/run-p2-build.sbatch")
check=$(sbatch --parsable --export=ALL --dependency=afterok:"$build" ${TIME[@]+"${TIME[@]}"} \
        --output="$LOGS/%x-%j.out" --error="$LOGS/%x-%j.err" "$SLURM_DIR/run-p2-check.sbatch")

[[ "${SMOKE:-0}" == "1" ]] && MODE=" (SMOKE)" || MODE=""
echo "phase 2${MODE}: master $MASTER_COMMIT vs branch $BRANCH_COMMIT (harness $(git -C "$SLURM_DIR/../.." rev-parse --short "$HARNESS_REF"))"
echo "  build   = $build"
echo "  check   = $check  (held on $build)"
echo "  results = $RUN_DIR"
echo
echo "Queue:  squeue -u \$USER -o '%.12i %.12j %.8T %.10M %.20E'"
echo "Logs:   $LOGS/p2-build-$build.out   $LOGS/p2-check-$check.out"
