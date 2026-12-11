#!/usr/bin/env python3
"""Refine fragment calls using validated weak-mate rules and adaptive R2-only EE<=2."""
import argparse
import csv
import sys
import tempfile
import math
from collections import Counter
from functools import lru_cache
from pathlib import Path

def target(t):
    return t.startswith("Trypanosoma ") or t == "Trypanozoon"

def classify(a,b,t,mode,h1,h2,meta):
    """Narrow candidate change: examine previously ambiguous fragments only.
    A weak mate may not veto a high-confidence, correctly oriented mate.
    Any credible hit in the weak mate prevents automatic rescue.
    """
    if t != "Ambiguous":
        return t,mode
    if a == b == "Unresolved":
        return "Unresolved","both_weak"
    if a == b and a not in ("Unresolved","Ambiguous"):
        return "Ambiguous","placement_review"
    if a == "Unresolved" and b not in ("Unresolved","Ambiguous"):
        accepted,weak,taxon,reverse = h2,h1,b,True
    elif b == "Unresolved" and a not in ("Unresolved","Ambiguous"):
        accepted,weak,taxon,reverse = h1,h2,a,False
    else:
        return "Ambiguous","taxonomic_review"
    # 95% identity is RC5's non-divergent tier. Require 90% query coverage,
    # expected orientation, and unique taxon in the 95%-of-best score window.
    if not accepted:
        return "Ambiguous","weak_mate_review"
    best=max(h[1] for h in accepted)
    top=[h for h in accepted if h[1] >= .95*best]
    if {meta[h[0]] for h in top} != {taxon}:
        return "Ambiguous","weak_mate_review"
    def expected(h): return h[2]>h[3] if reverse else h[2]<h[3]
    if not any(h[1]==best and h[4]>=95 and h[5]>=90 and expected(h) for h in top):
        return "Ambiguous","weak_mate_review"
    # Keep placement failures with other potentially credible hits in review;
    # use the same 85%-of-best score envelope as RC5's joint search.
    if weak:
        wbest=max(h[1] for h in weak)
        if any(h[4]>=90 and h[1]>=.85*wbest for h in weak):
            return "Ambiguous","weak_mate_review"
    return taxon, "R2_weak_R1" if reverse else "R1_weak_R2"

def self_test():
    m={"r":"Trypanozoon","s":"Trypanosoma vivax","d":"Bodo caudatus"}
    strong=[("r",100,1,120,99,100,100)]
    weak=[("s",100,200,80,85,100,100)]
    reverse=[("r",100,200,80,99,100,100)]
    assert classify("Trypanozoon","Unresolved","Ambiguous","ambiguous",strong,weak,m)==("Trypanozoon","R1_weak_R2")
    assert classify("Unresolved","Trypanozoon","Ambiguous","ambiguous",weak,reverse,m)==("Trypanozoon","R2_weak_R1")
    assert classify("Trypanozoon","Unresolved","Ambiguous","ambiguous",reverse,weak,m)[0]=="Ambiguous"
    assert classify("Trypanozoon","Unresolved","Ambiguous","ambiguous",strong,[*weak,("s",88,200,80,95,100,100)],m)[0]=="Ambiguous"
    assert classify("Trypanozoon","Unresolved","Ambiguous","ambiguous",[("r",100,1,120,94,100,100)],weak,m)[0]=="Ambiguous"
    assert classify("Trypanozoon","Unresolved","Ambiguous","ambiguous",[("r",100,1,120,99,85,100)],weak,m)[0]=="Ambiguous"
    assert classify("Trypanozoon","Trypanozoon","Ambiguous","ambiguous",strong,reverse,m)==("Ambiguous","placement_review")
    assert classify("Unresolved","Unresolved","Ambiguous","ambiguous",weak,weak,m)==("Unresolved","both_weak")
    assert classify("Trypanozoon","Trypanosoma vivax","Discordant","discordant",strong,weak,m)==("Discordant","discordant")
    assert classify("Trypanozoon","Unresolved","Trypanozoon","R1_only",strong,[],m)==("Trypanozoon","R1_only")
    assert classify("Trypanozoon","Unresolved","Ambiguous","ambiguous",strong+[("d",99,1,120,99,100,100)],weak,m)[0]=="Ambiguous"
    assert classify("Bodo caudatus","Unresolved","Ambiguous","ambiguous",[("d",100,1,120,99,100,100)],weak,m)[0]=="Bodo caudatus"
    print("PASS: 12 policy checks (orientation, identity, coverage, competition, placement, decoy, unchanged original calls)",file=sys.stderr)

def rows(p):
    with p.open() as f: yield from csv.DictReader(f,delimiter="\t")

def ee_bin(ee):
    # Retain full threshold sensitivity in a compact, exact-count table.
    if ee <= 1: return "le1"
    if ee <= 2: return "1to2"
    if ee <= 3: return "2to3"
    if ee <= 5+1e-9: return "3to5"
    raise ValueError("R2 sequence exceeds the original EE=5 filter")

def strict_prefix(seq,qual,limit=2):
    ee=0.0
    for i,q in enumerate(qual):
        ee+=10**(-(ord(q)-33)/10)
        if ee>limit+1e-10:return seq[:i]
    return seq

def read_r2_quality(sheet,needed,queries):
    """Verify read ID AND sequence against original RC5 aligned query, then calculate its EE."""
    import diagnostic as legacy
    import math
    manifest=list(rows(sheet))
    seen_samples=set()
    for row in manifest:
        s=row["sample"]
        if s in seen_samples:raise ValueError("Duplicate sample in manifest")
        seen_samples.add(s)
        wanted=needed.get(s,{})
        if not wanted:continue
        legacy.P=(row["forward"],row["reverse"]);legacy.SP=int(row["spacer"])
        path=Path(row["r2"])
        if not path.is_absolute():path=sheet.parent/path
        found=set()
        for fid,seq,qual in legacy.reads(path):
            if fid not in wanted:continue
            if fid in found:raise ValueError(f"Duplicate R2 read ID in {s}: {fid}")
            qid,key=wanted[fid]
            trimmed,short=legacy.trim(seq,qual,1)
            if short or trimmed is None or trimmed!=queries[qid]:
                raise ValueError(f"Raw R2 does not reproduce the saved aligned query: {s}/{fid}")
            start=legacy.SP+len(legacy.P[1])
            qq=qual[start:start+len(trimmed)]
            if len(qq)!=len(trimmed):raise ValueError("R2 quality length mismatch")
            ee=math.fsum(10**(-(ord(q)-33)/10) for q in qq)
            # Keep comparisons stable at exact theoretical thresholds despite roundoff.
            yield s,fid,key,ee_bin(round(ee,10)),strict_prefix(trimmed,qq)
            found.add(fid)
        if found!=set(wanted):raise ValueError(f"Missing original R2 IDs in {s}: {len(set(wanted)-found)}")
    if set(needed)-seen_samples:raise ValueError("Missing sample manifests")

def run(sheet,source,out,ref,tax,threads):
    from competitive import parse,pair,call,near
    from diagnostic_fast import run_search
    from analyse import fasta
    import hashlib
    meta={r["accession"]:r["taxon"] for r in rows(tax)}
    if out.exists():raise FileExistsError(f"Refusing to overwrite {out}")
    out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".refine_",dir=out.parent) as temp:
        d=Path(temp)
        hits=parse(source/"hits.tsv")
        if (source/"additional_hits.tsv").is_file():
            for q,hh in parse(source/"additional_hits.tsv").items():hits[q].extend(hh)
        @lru_cache(maxsize=131072)
        def revised(q1,q2,a,b,t,mode):
            if t!="Ambiguous":return t,mode
            h1,h2=hits.get(q1,[]),hits.get(q2,[])
            if pair(h1,h2,meta)!=(a,b,t,mode):
                raise ValueError("Saved ambiguity cannot be reproduced using current reference/code")
            return classify(a,b,t,mode,h1,h2,meta)
        old_by=Counter();needed={};qids=set();changes={}
        for r in rows(source/"fragment_calls.tsv"):
            s,fid,q1,q2,a,b,t,m=(r[k] for k in ("sample","fragment","R1","R2","R1_taxon","R2_taxon","combined_taxon","mode"))
            nt,nm=revised(q1,q2,a,b,t,m)
            old_by[s,t,m]+=1
            if nm in ("R2_only","R2_weak_R1") and nt not in ("Ambiguous","Unresolved","Discordant"):
                if not q2:raise ValueError("R2-supported call missing query")
                wanted=needed.setdefault(s,{})
                if fid in wanted:raise ValueError("Duplicate fragment ID")
                wanted[fid]=(q2,(nt,nm));qids.add(q2)
            elif (nt,nm)!=(t,m):changes[s,fid]=(nt,nm,"not_applicable","")
        expected=Counter({(r["sample"],r["taxon"],r["mode"]):int(r["fragments"]) for r in rows(source/"taxon_evidence.tsv")})
        if old_by!=expected:raise ValueError("Original fragment accounting mismatch")
        revised.cache_clear();del hits
        queries={k:s for k,s in fasta(source/"queries.fasta") if k in qids}
        if set(queries)!=qids:raise ValueError("Missing saved R2 query sequence")
        seqids={};pending=[];checked=0
        for s,fid,key,bin_,prefix in read_r2_quality(sheet,needed,queries):
            nt,nm=key
            if bin_ in ("le1","1to2"):changes[s,fid]=(nt,nm,bin_,"")
            elif len(prefix)<100:changes[s,fid]=("Unresolved","R2_prefix_too_short",bin_,"")
            else:
                qid=seqids.setdefault(prefix,"R2EE2_"+hashlib.sha256(prefix.encode()).hexdigest()[:24])
                pending.append((s,fid,nt,bin_,qid))
            checked+=1
        if checked!=sum(map(len,needed.values())):raise ValueError("R2 quality accounting failed")
        q=d/"adaptive_R2.fasta";h=d/"adaptive_R2_hits.tsv"
        with q.open("w") as f:
            for seq,qid in seqids.items():f.write(f">{qid}\n{seq}\n")
        if seqids:
            print(f"Aligning {len(seqids):,} distinct adaptive R2 prefixes",flush=True)
            run_search(q,ref,len(meta),h,threads,"db");ph=parse(h)
        else:h.touch();ph={}
        @lru_cache(maxsize=131072)
        def prefix_call(qid,taxon):
            hs=ph.get(qid,[])
            if call(hs,meta)!=taxon:return "Unresolved","R2_prefix_taxon_review"
            ns=near(hs);best=max(x[1] for x in ns)
            if not any(x[1]==best and x[2]>x[3] and x[4]>=95 and x[5]>=90 for x in ns):
                return "Unresolved","R2_prefix_alignment_review"
            return taxon,"R2_adaptive_EE2"
        for s,fid,nt,bin_,qid in pending:
            at,am=prefix_call(qid,nt);changes[s,fid]=(at,am,bin_,qid)
        counts=Counter();comparison=Counter()
        with (d/"fragment_calls.tsv").open("w") as f:
            fields=["sample","fragment","R1","R2","R1_taxon","R2_taxon","original_taxon","original_mode","combined_taxon","mode","R2_EE_bin","adaptive_R2_query"]
            w=csv.writer(f,delimiter="\t",lineterminator="\n");w.writerow(fields)
            for r in rows(source/"fragment_calls.tsv"):
                s,fid,t,m=(r[k] for k in ("sample","fragment","combined_taxon","mode"))
                nt,nm,bin_,qid=changes.get((s,fid),(t,m,"not_applicable",""))
                w.writerow([r[k] for k in fields[:6]]+[t,m,nt,nm,bin_,qid])
                counts[s,nt,nm]+=1;comparison[s,t,m,nt,nm]+=1
        if sum(counts.values())!=sum(old_by.values()):raise ValueError("Refined fragment accounting failed")
        for name,cols,vals in [
            ("taxon_evidence.tsv",["sample","taxon","mode","fragments"],counts),
            ("policy_comparison.tsv",["sample","old_taxon","old_mode","refined_taxon","refined_mode","fragments"],comparison)
        ]:
            with (d/name).open("w") as f:
                w=csv.writer(f,delimiter="\t",lineterminator="\n");w.writerow(cols)
                for k,n in sorted(vals.items()):w.writerow([*k,n])
        print(f"PASS: {sum(counts.values()):,} fragments; adaptive target labels: {sum(n for (_,t,_),n in counts.items() if target(t)):,}",flush=True)
        d.rename(out)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sheet",type=Path,required=True);p.add_argument("--source",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True);p.add_argument("--ref",type=Path,required=True)
    p.add_argument("--tax",type=Path,required=True);p.add_argument("--threads",type=int,default=8)
    a=p.parse_args();run(a.sheet.resolve(),a.source.resolve(),a.out.resolve(),a.ref.resolve(),a.tax.resolve(),a.threads)
