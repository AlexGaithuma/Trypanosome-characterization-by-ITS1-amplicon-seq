#!/usr/bin/env bash
# Reclassify existing RC6 evidence against three additional independent references.
set -euo pipefail
if [[ $# -gt 0 ]]; then OLD=$(realpath "$1"); fi
cd "$(dirname "$(realpath "$0")")"
ROOT=$(realpath ..)
OLD=${OLD:-$(realpath ../ITS1_v3.0.0-rc6)}
CORES=${CORES:-8}
export ITS_RSCRIPT="${ITS_RSCRIPT:-/data2/Alex_MulengaLab/envs/R-env/bin/Rscript}"
if [[ ! -x "$ITS_RSCRIPT" ]]; then export ITS_RSCRIPT=Rscript; fi
[[ -d "$OLD" && "$OLD" != "$PWD" ]] || exit 1
if [[ -f .rc5_reuse ]]; then [[ $(cat .rc5_reuse) == "$OLD" ]] || exit 1; fi
# Guard against accidentally overwriting outputs linked to the source run.
printf "%s\n" "$OLD" > .rc5_reuse
for f in available_samples.tsv data_availability.tsv; do [[ -f "$f" ]] || cp "$OLD/$f" .; cmp "$OLD/$f" "$f"; done
for c in hurungwe kafue rufunsa; do
    [[ -f "$OLD/samples_$c.tsv" ]] || continue
    [[ -f "samples_$c.tsv" ]] || cp "$OLD/samples_$c.tsv" .; cmp "$OLD/samples_$c.tsv" "samples_$c.tsv"
    d="results_$c"
    [[ -s "$OLD/$d/fragment_evidence_refined/taxon_evidence.tsv" ]] || { echo "Need completed RC6 evidence: $c" >&2; exit 1; }
    python workflow/scripts/upgrade_reference.py --source "$OLD/$d" --out "$d" --oldref "$OLD/references/its1.fasta" --ref references/its1.fasta --tax references/taxonomy.tsv --threads "$CORES"
    if [[ ! -d "$d/fragment_evidence_refined" ]]; then
        python workflow/scripts/refine_fragments.py --sheet "samples_$c.tsv" --source "$d/fragment_evidence" --out "$d/fragment_evidence_refined" --ref references/its1.fasta --tax references/taxonomy.tsv --threads "$CORES"
    fi
    python workflow/scripts/finalize.py "$d"
done
python workflow/scripts/available_review.py "$PWD"
python workflow/scripts/metadata_review.py "$ROOT" "$PWD"
python - "$OLD" <<'PY'
import csv,sys,html
from collections import Counter
from pathlib import Path
old=Path(sys.argv[1]);out=Path("available_study_results")
def evidence(p):
    c=Counter()
    with p.open() as f:
        for r in csv.DictReader(f,delimiter="\t"):c[r["sample"],r["taxon"]]+=int(r["fragments"])
    return c
summary=[]
with (out/"reference_comparison.tsv").open("w") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n");w.writerow(["cohort","sample","taxon","RC6_fragments","RC7_fragments"])
    for co in ("hurungwe","kafue","rufunsa"):
        rel=Path("results_"+co)/"fragment_evidence_refined/taxon_evidence.tsv"
        if not rel.exists():continue
        a,b=evidence(old/rel),evidence(rel)
        assert sum(a.values())==sum(b.values())
        for s,t in sorted(a.keys()|b.keys()):w.writerow([co,s,t,a[s,t],b[s,t]])
        target=lambda t:t.startswith("Trypanosoma ") or t=="Trypanozoon"
        summary.append((co,sum(n for (s,t),n in a.items() if target(t)),sum(n for (s,t),n in b.items() if target(t)),len({s for (s,t),n in a.items() if target(t) and n>=10}),len({s for (s,t),n in b.items() if target(t) and n>=10})))
with (out/"scientific_report.html").open("a") as f:
    f.write('<h2>RC6 versus RC7 reference extension</h2><p>Independent reference additions selected using the study data; candidate counts are not validated diagnoses. <a href="reference_comparison.tsv">Sample-by-taxon comparison</a></p><table><tr><th>Cohort</th><th>RC6 target fragments</th><th>RC7 target fragments</th><th>RC6 candidate samples</th><th>RC7 candidate samples</th></tr>'+''.join('<tr>'+''.join('<td>'+html.escape(str(x))+'</td>' for x in r)+'</tr>' for r in summary)+'</table>')
print("PASS: RC6/RC7 comparison conserves fragment totals")
PY
printf '\nCOMPLETE: %s/available_study_results/scientific_report.html\a\n' "$PWD"
