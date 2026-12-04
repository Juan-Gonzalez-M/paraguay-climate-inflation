#!/usr/bin/env bash
# Build the note and the slides from the versioned tables in results/tables/.
# Usage (from anywhere):  paper/build.sh
#   Reads results/tables/ (each file is first checked against results/tables/MANIFEST.csv by
#   SHA-256) and the constant TargetStart from code/preparar.R (via make_numbers.py), and never results/_runs/, which git does not track, so it works from a clean clone.
#   run_all.sh --paper calls it only after code/check_outputs.py has shown that the tables regenerated
#   by the new run are identical to these. To rebuild results/tables/ from a run (maintainers), use
#   code/collect_tables.py <run> and code/collect_robustness.py --run <run> before this script.
#   Compilation logs go to $LOGDIR (default: a fresh temporary directory); auxiliary files are removed.
#   Needs Python 3 with numpy, pandas and matplotlib, latexmk and a TeX distribution with Beamer.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(dirname "$here")"
logdir="${LOGDIR:-$(mktemp -d)}"
mkdir -p "$logdir"
logdir="$(cd "$logdir" && pwd)"  # absolute: build() changes directory before writing logs

if [ "$#" -ge 1 ]; then echo "paper/build.sh takes no arguments (it builds from results/tables/)" >&2; exit 2; fi
python3 - "$repo/results/tables" <<'PY'
import csv, hashlib, sys
from pathlib import Path
t = Path(sys.argv[1]); bad = []
rows = list(csv.DictReader(open(t / "MANIFEST.csv", newline="")))
for r in rows:
    f = t / r["file"]
    if not f.exists() or hashlib.sha256(f.read_bytes()).hexdigest() != r["sha256"]:
        bad.append(r["file"])
if bad:
    sys.exit("results/tables files differ from MANIFEST.csv: " + ", ".join(bad))
print(f"results/tables: {len(rows)} files match MANIFEST.csv")
PY
python3 "$here/make_numbers.py" "$repo/results/tables"
python3 "$here/make_figures.py" "$repo/results/tables"

build() {  # $1 = directory, $2 = basename
  ( cd "$1" && latexmk -pdf -interaction=nonstopmode -halt-on-error "$2.tex" > "$logdir/$2.latexmk.log" 2>&1 ) || {
    echo "LaTeX build of $2 failed; see $logdir/$2.latexmk.log and $1/$2.log" >&2; exit 1; }
  cp "$1/$2.log" "$logdir/$2.log"
  if grep -E "undefined|Undefined" "$1/$2.log" > /dev/null; then
    echo "Undefined references or citations in $2; see $logdir/$2.log" >&2; exit 1; fi
  ( cd "$1" && latexmk -c "$2.tex" > /dev/null 2>&1 && rm -f "$2.bbl" "$2.nav" "$2.snm" "$2.vrb" )
}
build "$here" note
build "$repo/slides" slides
echo "Built $here/note.pdf and $repo/slides/slides.pdf (logs: $logdir)"
