#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.."
d="${1:-mock_test}"
if [[ -e "$d" ]]; then echo "Choose a new test output directory: $d" >&2; exit 2; fi
python tests/make_mock.py "$d"
python workflow/scripts/manifest.py "$d" --profile zimbabwe --output "$d/samples.tsv"
python - "$d/samples.tsv" <<'PY'
import csv,sys
from pathlib import Path
p=Path(sys.argv[1]); rows=list(csv.DictReader(p.open(),delimiter="\t"))
for row in rows: row["role"]="negative" if row["sample"]=="negative" else "mock"
with p.open("w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t");w.writeheader();w.writerows(rows)
PY
./run_pipeline.sh --config samples="$d/samples.tsv" reference_fasta="$d/reference.fasta" reference_taxonomy="$d/taxonomy.tsv" outdir="$d/results"
python tests/assert_mock.py "$d/results"
python tests/assert_diagnostic.py "$d/results"
