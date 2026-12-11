#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
usage() {
  printf '%s\n' 'Usage:' '  bash Run.sh --example [new-output-directory]' '  bash Run.sh --samples samples.tsv [--out results]' 'Set CORES to choose the number of CPU threads.'
}
case "${1:-}" in
  --help|-h|'') usage; exit 0 ;;
  --example)
    [[ $# -le 2 ]] || { usage >&2; exit 2; }
    dest="$(realpath -m -- "${2:-example_test}")"
    cd "$ROOT"
    exec bash tests/run_mock.sh "$dest"
    ;;
  --samples)
    [[ $# -eq 2 || $# -eq 4 ]] || { usage >&2; exit 2; }
    sheet="$(realpath -- "$2")"
    [[ -f "$sheet" ]] || { echo "Sample sheet not found: $sheet" >&2; exit 2; }
    out="$(realpath -m -- results)"
    if [[ $# -eq 4 ]]; then
      [[ "$3" == --out ]] || { usage >&2; exit 2; }
      out="$(realpath -m -- "$4")"
    fi
    for tool in python fastp cutadapt vsearch blastn makeblastdb snakemake; do
      command -v "$tool" >/dev/null || { echo "Missing tool: $tool. Activate the trypits environment." >&2; exit 1; }
    done
    "${ITS_RSCRIPT:-Rscript}" --vanilla -e 'stopifnot(requireNamespace("lulu", quietly=TRUE))'
    # Resolve relative read paths against the sample sheet, not the software directory.
    # Existing sample sheets should use absolute paths until relative-path support is validated.
    python - "$sheet" <<'PY'
import csv,sys
from pathlib import Path
with open(sys.argv[1],newline="") as f:
    rows=list(csv.DictReader(f,delimiter="\t"))
if not rows:
    raise SystemExit("Sample sheet is empty")
for row in rows:
    for key in ("r1","r2"):
        p=Path(row[key])
        if not p.is_absolute() or not p.is_file():
            raise SystemExit(f"Use an existing absolute FASTQ path: {p}")
PY
    cd "$ROOT"
    exec bash run_pipeline.sh --config "samples=$sheet" "outdir=$out"
    ;;
  *) usage >&2; exit 2 ;;
esac
