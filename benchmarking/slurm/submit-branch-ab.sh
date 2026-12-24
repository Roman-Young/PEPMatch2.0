#!/bin/bash
# Check and time a new commit of the branch in one go, from one build:
#
#   p2-build (master + new branch)  --afterok-->  p2-check  (phase 2: rows vs master, oracles, timing)
#                                   --afterok-->  fwd-ab    (A/B: master, branch forward-only, branch,
#                                                            and the branch BEFORE the change)
#
#                                   --afterok-->  p2-check  (t8: the same comparison at 8 threads, mixed and
#                                                            paper sets, no oracles)
#                                   --afterok-->  fwd-ab    (epitopes: databases of 10k, 100k and 1M epitopes,
#                                                            the cost and recall of the reverse search)
#
# The "before" arm is an earlier phase 2 run's branch build (BEFORE_SITE), so the change is timed
# against what it replaces on the same node, interleaved. Logs go to ~/projects/pepmatch/slurm-logs/,
# results to ~/projects/pepmatch/results/{phase2,fwd-ab,phase2-t8,epitopes}-<stamp>/.
#
# Usage (from the repo root, on branch bench/phase2, after `git fetch origin` and `git pull`):
#     BRANCH_COMMIT=<sha> SMOKE=1 bash benchmarking/slurm/submit-branch-ab.sh   # FIRST: tiny sizes
#     BRANCH_COMMIT=<sha> bash benchmarking/slurm/submit-branch-ab.sh           # the real run
# Env overrides: MASTER_COMMIT (default fe20c0d), BEFORE_SITE, HARNESS_REF (default
#                origin/bench/phase2), EXTRA (more flags for both scripts' --smoke etc.).
set -euo pipefail

SLURM_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$SLURM_DIR/../.."
BASE="$HOME/projects/pepmatch"
LOGS="$BASE/slurm-logs"
STAMP="$(date +%Y%m%d-%H%M%S)"
: "${BRANCH_COMMIT:?set BRANCH_COMMIT to the new branch commit}"
export MASTER_COMMIT="${MASTER_COMMIT:-fe20c0d}" BRANCH_COMMIT
export BEFORE_SITE="${BEFORE_SITE:-$BASE/results/phase2-20261216-172101/site-branch}"
[[ -d "$BEFORE_SITE/pepmatch" ]] || { echo "FATAL: $BEFORE_SITE/pepmatch not found; set BEFORE_SITE to an earlier site-branch folder." >&2; exit 1; }
git -C "$REPO_DIR" rev-parse --verify "$BRANCH_COMMIT^{commit}" >/dev/null \
  || { echo "FATAL: commit $BRANCH_COMMIT not found; run 'git fetch origin' first." >&2; exit 1; }
if [[ "${SMOKE:-0}" == "1" ]]; then
  TAG="smoke-$STAMP"
  export EXTRA="--smoke ${EXTRA:-}"
  CHECK_TIME=(--time=02:00:00); AB_TIME=(--time=01:00:00)
else
  TAG="$STAMP"
  export EXTRA="${EXTRA:-}"
  CHECK_TIME=(); AB_TIME=()
fi
P2_DIR="$BASE/results/phase2-$TAG"; AB_DIR="$BASE/results/fwd-ab-$TAG"
T8_DIR="$BASE/results/phase2-t8-$TAG"; EPI_DIR="$BASE/results/epitopes-$TAG"
mkdir -p "$LOGS" "$P2_DIR/harness" "$AB_DIR/harness" "$T8_DIR" "$EPI_DIR"
# Frozen copies of the scripts, so a later checkout or pull cannot change them while jobs wait.
export HARNESS_REF="${HARNESS_REF:-origin/bench/phase2}"
git -C "$REPO_DIR" archive "$HARNESS_REF" benchmarking/scripts/phase2-check.py benchmarking/queries \
  benchmarking/proteomes/betacoronaviruses.fasta pepmatch/tests/indel2_brute_force.py | tar -x -C "$P2_DIR/harness"
git -C "$REPO_DIR" archive "$HARNESS_REF" benchmarking/scripts/phase2-check.py benchmarking/scripts/fwd-only-ab.py \
  | tar -x -C "$AB_DIR/harness"
grep -q -- 'before-full' "$AB_DIR/harness/benchmarking/scripts/fwd-only-ab.py" \
  || { echo "FATAL: $HARNESS_REF has no before arm in fwd-only-ab.py; push the newest bench/phase2 and git fetch." >&2; exit 1; }
grep -q -- 'epitope_set' "$AB_DIR/harness/benchmarking/scripts/fwd-only-ab.py" \
  || { echo "FATAL: $HARNESS_REF has no epitope sets in fwd-only-ab.py; push the newest bench/phase2 and git fetch." >&2; exit 1; }
cp -r "$P2_DIR/harness" "$T8_DIR/"
cp -r "$AB_DIR/harness" "$EPI_DIR/"
ln -s "$P2_DIR/site-master" "$P2_DIR/site-branch" "$T8_DIR/"   # the build job fills these in

build=$(RUN_DIR="$P2_DIR" sbatch --parsable --export=ALL --output="$LOGS/%x-%j.out" --error="$LOGS/%x-%j.err" \
        "$SLURM_DIR/run-p2-build.sbatch")
check=$(RUN_DIR="$P2_DIR" sbatch --parsable --export=ALL --dependency=afterok:"$build" ${CHECK_TIME[@]+"${CHECK_TIME[@]}"} \
        --output="$LOGS/%x-%j.out" --error="$LOGS/%x-%j.err" "$SLURM_DIR/run-p2-check.sbatch")
ab=$(RUN_DIR="$AB_DIR" P2_RUN="$P2_DIR" sbatch --parsable --export=ALL --dependency=afterok:"$build" ${AB_TIME[@]+"${AB_TIME[@]}"} \
     --output="$LOGS/%x-%j.out" --error="$LOGS/%x-%j.err" "$SLURM_DIR/run-fwd-ab.sbatch")
t8=$(RUN_DIR="$T8_DIR" EXTRA="$EXTRA --threads 8 --parts compare --sets mixed,mhc-ligands,neoepitopes,milk-peptides,coronavirus" \
     sbatch --parsable --export=ALL --dependency=afterok:"$build" ${CHECK_TIME[@]+"${CHECK_TIME[@]}"} \
     --output="$LOGS/%x-%j.out" --error="$LOGS/%x-%j.err" "$SLURM_DIR/run-p2-check.sbatch")
epi=$(RUN_DIR="$EPI_DIR" P2_RUN="$P2_DIR" BEFORE_SITE="" \
      EXTRA="$EXTRA --threads 64 --sets epitopes-10000,epitopes-100000,epitopes-1000000 --modes exact,mm1,mm2,indel1,indel2" \
      sbatch --parsable --export=ALL --dependency=afterok:"$build" ${AB_TIME[@]+"${AB_TIME[@]}"} \
      --output="$LOGS/%x-%j.out" --error="$LOGS/%x-%j.err" "$SLURM_DIR/run-fwd-ab.sbatch")

[[ "${SMOKE:-0}" == "1" ]] && MODE=" (SMOKE)" || MODE=""
echo "branch check + A/B${MODE}: master $MASTER_COMMIT vs branch $BRANCH_COMMIT, before = $BEFORE_SITE"
echo "  build  = $build"
echo "  check  = $check  (held on $build)   results $P2_DIR"
echo "  A/B    = $ab  (held on $build)   results $AB_DIR"
echo "  8 thr  = $t8  (held on $build)   results $T8_DIR"
echo "  epit.  = $epi  (held on $build)   results $EPI_DIR"
echo
echo "Queue:   squeue -u \$USER"
echo "Verdict: grep 'exit code' $LOGS/p2-check-$check.out $LOGS/fwd-ab-$ab.out $LOGS/p2-check-$t8.out $LOGS/fwd-ab-$epi.out"
