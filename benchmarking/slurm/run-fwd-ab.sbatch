#!/bin/bash
#SBATCH --job-name=fwd-ab
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=128G
#SBATCH --time=08:00:00
#
# The forward-only A/B (submit-fwd-ab.sh): master vs the branch with the reverse search off vs the
# branch as users get it, every config on ONE node, one process at a time, the three arms
# interleaved so node-to-node variance (about 2x between identical runs) stays out of the
# comparison. All logic is in benchmarking/scripts/fwd-only-ab.py (see its docstring); this
# runs the copy submit-fwd-ab.sh froze into $RUN_DIR/harness.

set -euo pipefail
REPO="$HOME/projects/pepmatch/PEPMatch2.0"
: "${RUN_DIR:?submit through submit-fwd-ab.sh, which sets RUN_DIR}"
: "${P2_RUN:?submit through submit-fwd-ab.sh, which sets P2_RUN}"
EXTRA="${EXTRA:-}"
BEFORE=()   # optional: an earlier branch build (a site folder), timed as a fourth arm
[[ -n "${BEFORE_SITE:-}" ]] && BEFORE=(--variant "before=$BEFORE_SITE")

echo "=== forward-only A/B: master vs branch (reverse search off) vs branch (as shipped) ==="
echo "job     : ${SLURM_JOB_ID:-manual}"
echo "host    : $(hostname)"
echo "run dir : $RUN_DIR"
echo "builds  : $P2_RUN  (master $(cat "$P2_RUN/site-master/COMMIT")  branch $(cat "$P2_RUN/site-branch/COMMIT"))"
[[ -n "${BEFORE_SITE:-}" ]] && echo "before  : $BEFORE_SITE  (branch $(cat "$BEFORE_SITE/COMMIT"))"
echo "started : $(date -Is)"
source "$HOME/projects/pepmatch/env.sh"
python3 -c 'import polars, numpy' || { echo "FATAL: polars or numpy missing from the venv." >&2; exit 1; }
unset PYTHONPATH   # the environment's own pepmatch must not be what gets timed

SCRATCH="/mnt/hpcscratch/ryoung/fwd-ab-${SLURM_JOB_ID:-manual}"
mkdir -p "$SCRATCH"
cp "$REPO/benchmarking/proteomes/human.fasta" "$SCRATCH/"

rc=0
python3 "$RUN_DIR/harness/benchmarking/scripts/fwd-only-ab.py" \
  --workdir "$SCRATCH" --outdir "$RUN_DIR" --proteome "$SCRATCH/human.fasta" \
  --variant "master=$P2_RUN/site-master" --variant "branch=$P2_RUN/site-branch" \
  ${BEFORE[@]+"${BEFORE[@]}"} --threads "${SLURM_CPUS_PER_TASK:-1},4" $EXTRA || rc=$?
echo "A/B exit code: $rc  (0 = every config ran and the forward-only branch matched master's row counts)"

echo
echo "=== results summary (paste back) ==="
for f in run-info.txt fwd-only-ab.tsv; do
  [[ -f "$RUN_DIR/$f" ]] && { echo "----- $f"; cat "$RUN_DIR/$f"; }
done
tar -czf "$RUN_DIR.tgz" -C "$(dirname "$RUN_DIR")" --exclude='harness' "$(basename "$RUN_DIR")"
echo
echo "full results: $RUN_DIR.tgz"
echo "finished    : $(date -Is)"
echo "scratch     : $SCRATCH  (auto-purges after 5 days)"
exit "$rc"
