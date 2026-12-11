#!/usr/bin/env python3
"""Generate a sample sheet from demultiplexed paired FASTQ files."""
import argparse, csv, re
from pathlib import Path

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("directory", type=Path)
aliases = {"aits_table1": "AITSF_AITSR", "aits": "AITSF_variant_AITSR", "zimbabwe": "ITS3_AITSR"}
p.add_argument("--profile", type=lambda name: aliases.get(name, name),
               choices=["AITSF_AITSR", "AITSF_variant_AITSR", "ITS3_AITSR", "custom"],
               required=True, help="Published AITSF/AITSR, historical read configurations, or custom primers.")
p.add_argument("--forward")
p.add_argument("--reverse")
p.add_argument("--spacer", type=int)
p.add_argument("--output", type=Path, default=Path("samples.tsv"))
a = p.parse_args()
profiles = {"AITSF_variant_AITSR": ("CGAAAGTTCACCGATATTGC", "AGGAAGCCAAGTCATCCATC", 2),
            "AITSF_AITSR": ("CGGAAGTTCACCGATATTGC", "AGGAAGCCAAGTCATCCATC", 2),
            "ITS3_AITSR": ("GGAAGCAAAAGTCGTAACAAGG", "AGGAAGCCAAGTCATCCATC", 2)}
f, r, spacer = profiles.get(a.profile, (None, None, None))
f, r = a.forward or f, a.reverse or r
spacer = a.spacer if a.spacer is not None else spacer
if not f or not r or spacer is None or spacer < 0 or not re.fullmatch("[ACGT]+", f.upper()) or not re.fullmatch("[ACGT]+", r.upper()):
    p.error("Specify actual 5'-3' nondegenerate forward/reverse primers and spacer length.")
pattern = re.compile(r"^(.+?)[_.-]R?([12])(?:_001)?\.(?:fastq|fq)(?:\.gz)?$", re.I)
pairs = {}
for path in sorted(a.directory.rglob("*")):
    m = pattern.match(path.name)
    if path.is_file() and m:
        name, mate = m.groups()
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", name) or name in (".", ".."):
            p.error(f"Unsafe sample ID: {name}")
        pair = pairs.setdefault(name, {})
        if mate in pair:
            p.error(f"Duplicate mate for {name}; concatenate sequencing lanes explicitly before running.")
        pair[mate] = str(path.resolve())
if not pairs or any(set(x) != {"1", "2"} for x in pairs.values()):
    p.error("No complete pairs or missing mates; check filenames.")
with a.output.open("x", newline="") as out:
    w = csv.writer(out, delimiter="\t",lineterminator="\n")
    w.writerow(["sample", "r1", "r2", "forward", "reverse", "spacer", "role"])
    for sample, mates in sorted(pairs.items()):
        w.writerow([sample, mates["1"], mates["2"], f.upper(), r.upper(), spacer, "unknown"])
print(f"Wrote {len(pairs)} pairs to {a.output}. Annotate role as sample, negative, positive, or mock.")
