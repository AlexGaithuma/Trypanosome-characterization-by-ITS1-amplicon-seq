#!/usr/bin/env python3
"""Build the limited, accession-versioned starter reference from saved GenBank FASTA records."""
import argparse,csv,re
from pathlib import Path

def fasta(path):
    for rec in Path(path).read_text().split(">")[1:]:
        h,*seq=rec.splitlines()
        yield h,"".join(seq).upper()

def rc(s): return s.translate(str.maketrans("ACGT","TGCA"))[::-1]
def locate(s,p,limit=2):
    candidates=[(sum(a!=b for a,b in zip(s[i:i+len(p)],p)),i) for i in range(len(s)-len(p)+1)]
    best=min(candidates,default=(999,-1))
    return best[1] if best[0]<=limit else None

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("raw_fasta",type=Path)
p.add_argument("--out",default=Path(__file__).resolve().parent,type=Path)
a=p.parse_args()
with (a.out/"its1.fasta").open("w") as fa,(a.out/"taxonomy.tsv").open("w",newline="") as tx:
    w=csv.writer(tx,delimiter="\t",lineterminator="\n");w.writerow(["accession","taxon","source_header","start_1based","end_1based","orientation","region"])
    seen=set()
    for heading,s in fasta(a.raw_fasta):
        acc=heading.split()[0]
        if acc in seen: continue
        seen.add(acc)
        m=re.match(r"\S+ ((?:Trypanosoma|Leishmania|Bodo) \w+)",heading)
        if not m: raise ValueError(heading)
        tax=m.group(1)
        if tax in ("Trypanosoma brucei","Trypanosoma evansi","Trypanosoma equiperdum"):
            tax="Trypanozoon"
        if acc=="U22318.1": tax="Trypanosoma Tsavo complex"
        # Keep the region of the AITS1 amplicon where flanks are present.
        # Partial ITS records may lack one or both flanks; retain their original sequence and flag.
        orientation="+"
        for oriented,orient in [(s,"+"),(rc(s),"-")]:
            f=locate(oriented,"CGGAAGTTCACCGATATTGC")
            alternate=locate(oriented,"GGAAGCAAAAGTCGTAACAAGG")
            r=locate(oriented,rc("AGGAAGCCAAGTCATCCATC"))
            if r is not None and ((f is not None and 100<r-f<1000) or (alternate is not None and 100<r-alternate<1000)):
                s=oriented; orientation=orient; break
        else:
            f=locate(s,"CGGAAGTTCACCGATATTGC"); alternate=locate(s,"GGAAGCAAAAGTCGTAACAAGG"); r=locate(s,rc("AGGAAGCCAAGTCATCCATC"))
        if r is not None and f is not None and 100<r-f<1000:
            start,end,region=f+20,r,"AITS_flanks"
        elif r is not None and alternate is not None and 100<r-alternate<1000:
            start,end,region=max(0,alternate-9),r,"alternate_forward_flank"
        elif r is not None and 100<=r<=1000:
            start,end,region=0,r,"partial_5prime"
        else:
            start,end,region=0,len(s),"untrimmed_reference"
        seq=s[start:end]
        if len(seq)<100: continue
        fa.write(f">{acc}\n{seq}\n")
        w.writerow([acc,tax,heading,start+1,end,orientation,region])
