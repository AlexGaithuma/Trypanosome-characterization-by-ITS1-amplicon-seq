#!/usr/bin/env python3
"""Checks the reproducible reference-holdout challenge; not a clinical validation."""
import csv,sys
from pathlib import Path
p=Path(sys.argv[1])
tax=list(csv.DictReader(open(p/"taxon_counts.tsv"),delimiter="\t"))
qc={r["sample"]:r for r in csv.DictReader(open(p/"qc.tsv"),delimiter="\t")}
expected={"Trypanosoma congolense":100,"Trypanosoma vivax":100,"Trypanosoma godfreyi":100,"Trypanozoon":100}
observed={r["taxon"]:int(r["total_fragments"]) for r in tax if r["sample"]=="mock"}
assert expected==observed,(expected,observed)
assert int(qc["mock"]["input_pairs"])==420
assert int(qc["mock"]["total_assigned"])==400
assert int(qc["mock"]["assigned_partial"])==100
assert int(qc["mock"]["fastp_discarded_pairs"])==20
assert all(not(r["taxon"].startswith("Trypanosoma ") or r["taxon"]=="Trypanozoon") for r in tax if r["sample"]=="negative")
assert int(qc["negative"]["input_pairs"])==50
print("PASS: four withheld taxa, 400/400 target pairs, long-amplicon rescue, 20 dimers rejected, no target call in simulated decoy/negative.")
