#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$(realpath "$0")")"
[[ ! -f .rc5_reuse ]] || { echo "This directory reuses previous results; run Upgrade.sh, not the full workflow." >&2; exit 1; }
ROOT=$(realpath ..)
export CORES="${CORES:-16}"
export ITS_RSCRIPT="${ITS_RSCRIPT:-/data2/Alex_MulengaLab/envs/R-env/bin/Rscript}"
if [[ ! -x "$ITS_RSCRIPT" ]]; then export ITS_RSCRIPT=Rscript; fi
for x in python fastp cutadapt vsearch blastn makeblastdb snakemake curl; do command -v "$x" >/dev/null || { echo "Missing required tool: $x" >&2; exit 1; }; done
"$ITS_RSCRIPT" --vanilla -e 'stopifnot(requireNamespace("lulu",quietly=TRUE))'
python workflow/scripts/study_inputs.py "$ROOT" "$PWD"
# Get complete metadata where deposited, no raw-read reprocessing to join attributes.
if [[ ! -s "$ROOT/SRP159480_metadata_full.tsv" ]]; then
  curl -fsSL --retry 2 --connect-timeout 10 --max-time 60     'https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRP159480&result=read_run&format=tsv&limit=0'     -o "$ROOT/SRP159480_metadata_full.tsv.part" && mv "$ROOT/SRP159480_metadata_full.tsv.part" "$ROOT/SRP159480_metadata_full.tsv" || rm -f "$ROOT/SRP159480_metadata_full.tsv.part"
fi
if [[ ! -s "$ROOT/SRP159480_samples.xml" ]]; then
  IDS=$(awk -F '\t' 'NR>1{print $2}' "$ROOT/SRP159480_runs.tsv" | sort -u | paste -sd, -)
  curl -fsSL --retry 2 --connect-timeout 10 --max-time 60     "https://www.ebi.ac.uk/ena/browser/api/xml/$IDS" -o "$ROOT/SRP159480_samples.xml.part" && mv "$ROOT/SRP159480_samples.xml.part" "$ROOT/SRP159480_samples.xml" || rm -f "$ROOT/SRP159480_samples.xml.part"
fi
for c in hurungwe kafue rufunsa; do
  if awk -F '\t' -v c="$c" 'NR>1 && tolower($2)==c{ok=1} END{exit !ok}' available_samples.tsv; then
    bash run_pipeline.sh --config samples="samples_$c.tsv" outdir="results_$c"
  fi
done
python workflow/scripts/available_review.py "$PWD"
python workflow/scripts/metadata_review.py "$ROOT" "$PWD"
printf '\nCOMPLETE: available_study_results/scientific_report.html\a\n'
