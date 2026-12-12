#!/bin/bash
# Submit the forward-only A/B (benchmarking/scripts/fwd-only-ab.py) as one SLURM job: master vs
# the branch with the reverse (Short Targets) search off vs the branch as users get it.
# It reuses the builds of an earlier phase 2 run (its site-master and site-branch folders), so no
# build step is needed. Logs go to ~/projects/pepmatch/slurm-logs/, results to
# ~/projects/pepmatch/results/fwd-ab-<stamp>/.
#
# Usage (from the repo root, on branch bench/phase2, after `git fetch origin` and `git pull`):
#     SMOKE=1 bash benchmarking/slurm/submit-fwd-ab.sh    # FIRST: minutes, tiny sets
#     bash benchmarking/slurm/submit-fwd-ab.sh            # the real run
# Env overrides: P2_RUN (the phase 2 run folder holding site-master and site-branch),
#                HARNESS_REF (default origin/bench/phase2), EXTRA (more script flags,
#                e.g. EXTRA="--threads 64 --sets mixed-100000").
set -euo pipefail

SLURM_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE="$HOME/projects/pepmatch"
LOGS="$BASE/slurm-logs"
STAMP="$(date +%Y%m%d-%H%M%S)"
export P2_RUN="${P2_RUN:-$BASE/results/phase2-20261207-141046}"
for site in site-master site-branch; do
  [[ -d "$P2_RUN/$site/pepmatch" ]] || { echo "FATAL: $P2_RUN/$site/pepmatch not found; set P2_RUN to a phase 2 run folder." >&2; exit 1; }
done
if [[ "${SMOKE:-0}" == "1" ]]; then
  export RUN_DIR="$BASE/results/fwd-ab-smoke-$STAMP"
  export EXTRA="--smoke ${EXTRA:-}"
  TIME=(--time=01:00:00)
else
  export RUN_DIR="$BASE/results/fwd-ab-$STAMP"
  export EXTRA="${EXTRA:-}"
  TIME=()
fi
mkdir -p "$LOGS" "$RUN_DIR"
# A frozen copy of the scripts in the run folder, so a later checkout or pull in the repo cannot
# change them while the job waits in the queue or runs.
export HARNESS_REF="${HARNESS_REF:-origin/bench/phase2}"
mkdir -p "$RUN_DIR/harness"
git -C "$SLURM_DIR/../.." archive "$HARNESS_REF" benchmarking/scripts/phase2-check.py benchmarking/scripts/fwd-only-ab.py \
  | tar -x -C "$RUN_DIR/harness"
grep -q -- '--no-reverse' "$RUN_DIR/harness/benchmarking/scripts/phase2-check.py" \
  || { echo "FATAL: $HARNESS_REF has no --no-reverse in phase2-check.py; push the newest bench/phase2 and git fetch." >&2; exit 1; }

job=$(sbatch --parsable --export=ALL ${TIME[@]+"${TIME[@]}"} \
      --output="$LOGS/%x-%j.out" --error="$LOGS/%x-%j.err" "$SLURM_DIR/run-fwd-ab.sbatch")

[[ "${SMOKE:-0}" == "1" ]] && MODE=" (SMOKE)" || MODE=""
echo "forward-only A/B${MODE}: builds from $P2_RUN (harness $(git -C "$SLURM_DIR/../.." rev-parse --short "$HARNESS_REF"))"
echo "  job     = $job"
echo "  results = $RUN_DIR"
echo
echo "Queue:  squeue -u \$USER -o '%.12i %.12j %.8T %.10M'"
echo "Log:    $LOGS/fwd-ab-$job.out"
