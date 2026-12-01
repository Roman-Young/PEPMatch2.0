#!/bin/bash
#SBATCH --job-name=fst-build
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#
# Step 1 of the final-branch timing (submit-fst-pipeline.sh): build OLD (the short-target
# branch as it was) and NEW (per-length k with the short-target search) once each, from a
# clean export of each commit, and unpack each wheel into its own folder in the run directory
# with its commit and engine sha256. The timing job puts one folder at a time on sys.path, so
# the builds share the environment's Python and polars and differ only in pepmatch. Nothing is
# installed into the environment and the repo's working tree is not touched.

set -euo pipefail
REPO="$HOME/projects/pepmatch/PEPMatch2.0"
: "${RUN_DIR:?submit through submit-fst-pipeline.sh, which sets RUN_DIR}"
: "${OLD_COMMIT:?}" "${NEW_COMMIT:?}"
cd "$REPO"
source "$HOME/projects/pepmatch/env.sh"

echo "=== engine builds for the final-branch timing ==="
echo "host : $(hostname)"
python3 -c 'import polars, Bio; print("polars", polars.__version__)'

build() {   # build <commit> <name>
  local full src site
  full=$(git rev-parse --verify "$1^{commit}") || { echo "FATAL: commit $1 not found; run 'git fetch origin' first." >&2; exit 1; }
  src="$RUN_DIR/src-$2"; site="$RUN_DIR/site-$2"
  mkdir -p "$src" "$site"
  git archive "$full" | tar -x -C "$src"
  ( cd "$src" && maturin build --release --interpreter "$(command -v python3)" --out "$RUN_DIR/wheel-$2" ) \
    || { echo "FATAL: $2 build failed" >&2; exit 1; }
  python3 -m zipfile -e "$RUN_DIR"/wheel-$2/*.whl "$site"
  echo "$full" > "$site/COMMIT"
  sha256sum "$site"/pepmatch/_rs*.so | awk '{print $1}' > "$site/ENGINE_SHA256"
  echo "$2 : $full  $(git log -1 --format=%s "$full")"
  echo "       engine sha256 $(cat "$site/ENGINE_SHA256")"
  # Run from inside the copy: python -c looks in the current folder first, and the repo root
  # (where this job starts) has its own pepmatch/.
  (cd "$site" && PYTHONPATH="$site" python3 -c "
import pepmatch, pepmatch.matcher as m
from pepmatch import _rs
assert pepmatch.__file__.startswith('$site'), pepmatch.__file__
assert hasattr(_rs, 'rs_short_target_match'), 'no short-target search in this build'
print('       per-length k_for:', hasattr(m, 'k_for'))")
}
build "$OLD_COMMIT" old
build "$NEW_COMMIT" new
grep -q "^def k_for" "$RUN_DIR/site-new/pepmatch/matcher.py" || { echo "FATAL: NEW has no per-length k_for; wrong NEW_COMMIT." >&2; exit 1; }
grep -q "k=0" "$RUN_DIR/site-old/pepmatch/matcher.py" || { echo "FATAL: OLD has no k option; wrong OLD_COMMIT." >&2; exit 1; }
echo "builds ready in $RUN_DIR"
