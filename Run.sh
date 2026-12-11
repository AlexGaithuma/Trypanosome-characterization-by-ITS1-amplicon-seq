#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
usage() {
  printf '%s\n' 'Usage:' '  bash Run.sh --example [output-directory]' '  bash Run.sh --mock [new-output-directory]' '  bash Run.sh --reads DIRECTORY [--profile PROFILE] [--forward SEQ --reverse SEQ --spacer N] [--out DIRECTORY]' '  bash Run.sh --samples samples.tsv [--out results]' 'Set CORES to choose the number of CPU threads.'
}
case "${1:-}" in
  --report-only)
    [[ $# -eq 2 ]] || { echo "Usage: bash Run.sh --report-only RESULTS_DIRECTORY" >&2; exit 2; }
    dest="$(realpath -- "$2")"
    [[ -f "$dest/qc.tsv" ]] || { echo "No completed results: $dest" >&2; exit 2; }
    python "$ROOT/workflow/scripts/visual_report.py" --input "$dest" --output "$dest/visual_results/report.html"
    ;;
  --help|-h|'') usage; exit 0 ;;
  --mock)
    [[ $# -le 2 ]] || { usage >&2; exit 2; }
    dest="$(realpath -m -- "${2:-example_test}")"
    cd "$ROOT"
    exec bash tests/run_mock.sh "$dest"
    ;;
  --example)
    [[ $# -le 2 ]] || { usage >&2; exit 2; }
    dest="$(realpath -m -- "${2:-example_results}")"
    mkdir -p "$dest"
    command -v unrar >/dev/null || { echo "Activate trypits; update the environment with conda env update -f environment.yml." >&2; exit 1; }
    [[ -f "$ROOT/Sample_Reads.rar" ]] || { echo "Bundled Sample_Reads.rar is missing." >&2; exit 1; }
    mkdir -p "$dest/reads"
    unrar x -o- "$ROOT/Sample_Reads.rar" "$dest/reads/"
    exec bash "$ROOT/Run.sh" --reads "$dest/reads" --profile zimbabwe --out "$dest/results"
    ;;
  --reads)
    [[ $# -ge 2 ]] || { usage >&2; exit 2; }
    reads="$(realpath -- "$2")"; shift 2
    [[ -d "$reads" ]] || { echo "Read directory not found: $reads" >&2; exit 2; }
    out="$(realpath -m -- results)"
    args=()
    profile=""
    while [[ $# -gt 0 ]]; do
      [[ $# -ge 2 ]] || { usage >&2; exit 2; }
      case "$1" in
        --out) out="$(realpath -m -- "$2")" ;;
        --profile) profile="$2" ;;
        --forward|--reverse|--spacer) args+=("$1" "$2") ;;
        *) usage >&2; exit 2 ;;
      esac
      shift 2
    done
    if [[ -z "$profile" ]]; then
      [[ -t 0 ]] || { echo "Specify --profile AITSF_AITSR or --profile custom with actual primers and spacer." >&2; exit 2; }
      read -r -p "Primer profile (AITSF_AITSR, AITSF_variant_AITSR, ITS3_AITSR, custom): " profile
      if [[ "$profile" == custom ]]; then
        read -r -p "Forward primer (5'-3'): " forward
        read -r -p "Reverse primer (5'-3'): " reverse
        read -r -p "Leading spacer bases (0-8): " spacer
        args+=(--forward "$forward" --reverse "$reverse" --spacer "$spacer")
      else
        read -r -p "Leading spacer bases (0-8): " spacer
        args+=(--spacer "$spacer")
      fi
    fi
    mkdir -p "$out"
    sheet="$out/samples.tsv"
    tmp="$(mktemp -d "$out/.manifest.XXXXXX")"
    trap 'rm -rf -- "$tmp"' EXIT
    python "$ROOT/workflow/scripts/manifest.py" "$reads" --profile "$profile" "${args[@]}" --output "$tmp/samples.tsv"
    if [[ -e "$sheet" ]]; then
      cmp -s "$sheet" "$tmp/samples.tsv" || { echo "Existing sample sheet differs; choose a new --out directory." >&2; exit 2; }
    else
      mv "$tmp/samples.tsv" "$sheet"
    fi
    bash "$ROOT/Run.sh" --samples "$sheet" --out "$out"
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
    bash run_pipeline.sh --config "samples=$sheet" "outdir=$out"
    for file in visual_results/report.html visual_results/report_tables/01_sample_summary.tsv report.html qc.tsv sample_detection.tsv curated_asv_counts.tsv curated_asvs.fasta lulu_comparison.tsv fragment_evidence_refined/taxon_evidence.tsv fragment_evidence_sensitive/taxon_evidence.tsv fragment_evidence_sensitive/summary.tsv fragment_evidence_sensitive/rescued_fragments.tsv; do
      [[ -f "$out/$file" ]] || { echo "Missing output: $out/$file" >&2; exit 1; }
    done
    printf '\nCOMPLETE: %s/visual_results/report.html\n' "$out"
    ;;
  *) usage >&2; exit 2 ;;
esac
