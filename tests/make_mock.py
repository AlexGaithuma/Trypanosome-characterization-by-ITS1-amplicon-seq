#!/usr/bin/env python3
"""Generate a small deterministic mixed-species challenge from four independent GenBank records.
The exact source sequences are excluded from the test reference. This is an in-silico challenge,
not a laboratory sensitivity/specificity estimate.
"""
from pathlib import Path
import csv,random,argparse,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"workflow/scripts"))
from analyse import fasta,rc
p=argparse.ArgumentParser(description=__doc__);p.add_argument("out",type=Path);a=p.parse_args()
a.out.mkdir(parents=True,exist_ok=True)
root=Path(__file__).resolve().parents[1]
refs=dict(fasta(root/"references/its1.fasta"))
tax=list(csv.DictReader(open(root/"references/taxonomy.tsv"),delimiter="\t"))
# Use an AITS-flanked GenBank parent or a partial-forward reference trimmed to the alternate forward primer.
parents={"U22315.1":"Trypanosoma congolense","AF306774.1":"Trypanozoon",
         "JN673394.1":"Trypanosoma vivax","JN673385.1":"Trypanosoma godfreyi"}
for x in parents: assert x in refs
with (a.out/"reference.fasta").open("w") as f,(a.out/"taxonomy.tsv").open("w",newline="") as t:
    w=csv.DictWriter(t,fieldnames=list(tax[0]),delimiter="\t");w.writeheader()
    for row in tax:
        if row["accession"] not in parents:
            w.writerow(row);f.write(f">{row['accession']}\n{refs[row['accession']]}\n")
# Use a reference-anchored region, excluding the alternate primer if present.
F="GGAAGCAAAAGTCGTAACAAGG"; R="AGGAAGCCAAGTCATCCATC"
rng=random.Random(1927)
with (a.out/"mock_R1.fastq").open("w") as l,(a.out/"mock_R2.fastq").open("w") as r:
    n=0
    for acc,taxon in parents.items():
        seq=refs[acc]; at=seq.find(F)
        if at>=0:seq=seq[at+len(F):]
        if len(seq)<100:raise ValueError(acc)
        for i in range(100):
            n+=1
            amplicon="AC"+F+seq+rc(R)+"GT"
            for mate,read,fh in [(1,amplicon[:300],l),(2,rc(amplicon[-300:]),r)]:
                # Three deterministic single-base errors across each taxon's 100 pairs.
                if i in (17,32,76) and len(read)>110:
                    k=70+mate
                    read=read[:k]+rng.choice([b for b in "ACGT" if b!=read[k]])+read[k+1:]
                fh.write(f"@mock{n}/{mate}\n{read}\n+\n{'I'*len(read)}\n")
    # 20 short primer-dimer-like fragments, not targets.
    for i in range(20):
        n+=1;seq="AC"+F+"ACGTACGT"+rc(R)+"GT"
        l.write(f"@mock{n}/1\n{seq}\n+\n{'I'*len(seq)}\n")
        r.write(f"@mock{n}/2\n{rc(seq)}\n+\n{'I'*len(seq)}\n")
with (a.out/"truth.tsv").open("w") as f:
    f.write("taxon\tinput_fragments\n")
    for t in parents.values():f.write(f"{t}\t100\n")
# Independent negative/decoy sample: expected no Trypanosoma signal.
decoy=refs["AY028450.1"]; at=decoy.find(F)
if at>=0: decoy=decoy[at+len(F):]
with (a.out/"negative_R1.fastq").open("w") as l,(a.out/"negative_R2.fastq").open("w") as r:
    for i in range(50):
        seq="AC"+F+(decoy if i<30 else "ACGTACGT")+rc(R)+"GT"
        for mate,read,fh in [(1,seq[:300],l),(2,rc(seq[-300:]),r)]:
            fh.write(f"@negative{i}/{mate}\n{read}\n+\n{'I'*len(read)}\n")
print(a.out)
