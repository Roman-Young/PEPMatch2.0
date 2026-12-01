#!/bin/bash
#SBATCH --job-name=fst-timing
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=128G
#SBATCH --time=48:00:00
#
# Step 2: every config for both builds in ONE job on ONE node, one process at a time, 64
# threads, so node to node variance (about 2x between identical runs) stays out of the
# comparison. All logic is in benchmarking/scripts/time-final-short-targets.py (see its
# docstring). Generous wall: the job ends when it finishes, and each config is capped
# (--cap-min) inside the script.

set -euo pipefail
REPO="$HOME/projects/pepmatch/PEPMatch2.0"
: "${RUN_DIR:?submit through submit-fst-pipeline.sh, which sets RUN_DIR}"
EXTRA="${EXTRA:-}"

echo "=== final branch vs the short-target branch ==="
echo "job     : ${SLURM_JOB_ID:-manual}"
echo "host    : $(hostname)"
echo "run dir : $RUN_DIR"
echo "started : $(date -Is)"
source "$HOME/projects/pepmatch/env.sh"
python3 -c 'import polars' || { echo "FATAL: polars missing from the venv." >&2; exit 1; }
# The environment's own pepmatch must not be what gets timed: each worker puts its variant's
# folder first on sys.path and checks where pepmatch came from.
unset PYTHONPATH

SCRATCH="/mnt/hpcscratch/ryoung/final-short-targets-${SLURM_JOB_ID:-manual}"
mkdir -p "$SCRATCH"
cp "$REPO/benchmarking/proteomes/human.fasta" "$SCRATCH/"

python3 "$REPO/benchmarking/scripts/time-final-short-targets.py" \
  --workdir "$SCRATCH" --outdir "$RUN_DIR" --proteome "$SCRATCH/human.fasta" \
  --variant "old=$RUN_DIR/site-old" --variant "new=$RUN_DIR/site-new" \
  --threads "${SLURM_CPUS_PER_TASK:-1}" $EXTRA

echo
echo "=== paste these back to Kairo ==="
for f in run-info.txt final-summary.tsv final-oracle.tsv; do
  [[ -f "$RUN_DIR/$f" ]] && { echo "----- $f"; cat "$RUN_DIR/$f"; }
done
tar -czf "$RUN_DIR.tgz" -C "$(dirname "$RUN_DIR")" --exclude='src-*' --exclude='wheel-*' --exclude='site-*' "$(basename "$RUN_DIR")"
echo
echo "full results: $RUN_DIR.tgz"
echo "finished    : $(date -Is)"
echo "scratch     : $SCRATCH  (auto-purges after 5 days)"
