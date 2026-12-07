#!/bin/bash
#SBATCH --job-name=p2-build
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#
# Step 1 of phase 2 (submit-phase2.sh): build master and the integration branch once each,
# from a clean export of each commit, and unpack each wheel into its own folder in the run
# directory with its commit and engine sha256. The check job puts one folder at a time on
# sys.path, so the builds share the environment's Python and polars and differ only in
# pepmatch. Nothing is installed into the environment and the working tree is not touched.

set -euo pipefail
REPO="$HOME/projects/pepmatch/PEPMatch2.0"
: "${RUN_DIR:?submit through submit-phase2.sh, which sets RUN_DIR}"
: "${MASTER_COMMIT:?}" "${BRANCH_COMMIT:?}"
cd "$REPO"
source "$HOME/projects/pepmatch/env.sh"

echo "=== phase 2 builds ==="
echo "host : $(hostname)"
python3 -c 'import polars, numpy; print("polars", polars.__version__, " numpy", numpy.__version__)'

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
  (cd "$site" && PYTHONPATH="$site" python3 -c "
import pepmatch
assert pepmatch.__file__.startswith('$site'), pepmatch.__file__
print('       imports from', pepmatch.__file__)")
}
build "$MASTER_COMMIT" master
build "$BRANCH_COMMIT" branch
grep -q "rs_queries_index" "$RUN_DIR/site-branch/pepmatch/matcher.py" || { echo "FATAL: BRANCH_COMMIT is not the integration branch." >&2; exit 1; }
grep -q "k=0" "$RUN_DIR/site-master/pepmatch/matcher.py" || { echo "FATAL: MASTER_COMMIT has no k option; not master." >&2; exit 1; }
echo "builds ready in $RUN_DIR"
