#!/bin/bash
#SBATCH --job-name=p2-check
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=128G
#SBATCH --time=48:00:00
#
# Step 2 of phase 2 (runs the harness copy submit-phase2.sh froze into $RUN_DIR/harness): every config for both builds in ONE job on ONE node, one process at a
# time, so node-to-node variance (about 2x between identical runs) stays out of the
# comparison; then the branch-only oracles. All logic is in
# benchmarking/scripts/phase2-check.py (see its docstring). Generous wall: the job ends when
# it finishes, and each process is capped (--cap-min) inside the script.

set -euo pipefail
REPO="$HOME/projects/pepmatch/PEPMatch2.0"
: "${RUN_DIR:?submit through submit-phase2.sh, which sets RUN_DIR}"
EXTRA="${EXTRA:-}"

echo "=== phase 2: integration branch vs master ==="
echo "job     : ${SLURM_JOB_ID:-manual}"
echo "host    : $(hostname)"
echo "run dir : $RUN_DIR"
echo "started : $(date -Is)"
source "$HOME/projects/pepmatch/env.sh"
python3 -c 'import polars, numpy' || { echo "FATAL: polars or numpy missing from the venv." >&2; exit 1; }
# The environment's own pepmatch must not be what gets checked: each worker puts its build's
# folder first on sys.path and checks where pepmatch came from.
unset PYTHONPATH

SCRATCH="/mnt/hpcscratch/ryoung/phase2-${SLURM_JOB_ID:-manual}"
mkdir -p "$SCRATCH"
cp "$REPO/benchmarking/proteomes/human.fasta" "$SCRATCH/"

# The 10k / 100k synthetic indel sets are gitignored: they exist where they were generated.
rc=0
python3 "$RUN_DIR/harness/benchmarking/scripts/phase2-check.py" \
  --workdir "$SCRATCH" --outdir "$RUN_DIR" --proteome "$SCRATCH/human.fasta" \
  --variant "master=$RUN_DIR/site-master" --variant "branch=$RUN_DIR/site-branch" \
  --labels "master $(cat "$RUN_DIR/site-master/COMMIT") branch $(cat "$RUN_DIR/site-branch/COMMIT")" \
  --synth-dir "$REPO/benchmarking/queries" \
  --threads "${SLURM_CPUS_PER_TASK:-1}" $EXTRA || rc=$?
echo "check exit code: $rc  (0 = every check passed)"

echo
echo "=== results summary (paste back) ==="
for f in run-info.txt phase2-summary.tsv phase2-oracles.tsv; do
  [[ -f "$RUN_DIR/$f" ]] && { echo "----- $f"; cat "$RUN_DIR/$f"; }
done
tar -czf "$RUN_DIR.tgz" -C "$(dirname "$RUN_DIR")" --exclude='src-*' --exclude='wheel-*' --exclude='site-*' "$(basename "$RUN_DIR")"
echo
echo "full results: $RUN_DIR.tgz"
echo "finished    : $(date -Is)"
echo "scratch     : $SCRATCH  (auto-purges after 5 days)"
exit "$rc"
