"""Incremental migration for RC6: only new reference alignments and annotations."""
import argparse,csv,sys,tempfile,subprocess,time
from pathlib import Path
from collections import Counter
from types import SimpleNamespace
from analyse import fasta,taxonomy_calls,read_tsv,write_tsv,VAR,report
from competitive import parse
from diagnostic_fast import run_search,cache_pair,meta_read

def link(src,dst):
    if not src.is_file():raise FileNotFoundError(src)
    dst.symlink_to(src.resolve())

def delta_panel(old,new):
    a=dict(fasta(old));b=dict(fasta(new))
    if not a or not set(a)<set(b) or any(a[k]!=b[k] for k in a):
        raise ValueError("Old reference sequences are not an identical subset")
    return {k:v for k,v in b.items() if k not in a},sum(map(len,b.values()))

def baseline(source,out,oldref,ref,tax,threads):
    meta=meta_read(tax);delta,dbsize=delta_panel(oldref,ref)
    if out.exists(): raise FileExistsError(out)
    with tempfile.TemporaryDirectory(prefix=".reference_",dir=out.parent) as t:
        d=Path(t)
        for name in ("queries.fasta","hits.tsv","pairs.tsv","preparation.tsv","primer_bounded_lengths.tsv","query_sequences.tsv"):
            link(source/name,d/name)
        with (d/"new_references.fasta").open("w") as f:
            for k,seq in sorted(delta.items()): f.write(f">{k}\n{seq}\n")
        start=time.monotonic()
        if (d/"queries.fasta").stat().st_size:
            run_search(d/"queries.fasta",d/"new_references.fasta",len(meta),d/"additional_hits.tsv",threads,"db",dbsize=dbsize)
        else:(d/"additional_hits.tsv").touch()
        hits=parse(d/"hits.tsv")
        for q,hh in parse(d/"additional_hits.tsv").items():hits[q].extend(hh)
        if any(x[0] not in meta for hh in hits.values() for x in hh):raise ValueError("Unknown reference accession in alignments")
        classify=cache_pair(hits,meta);counts=Counter();oldcounts=Counter()
        with (d/"fragment_calls.tsv").open("w") as f:
            w=csv.writer(f,delimiter="\t",lineterminator="\n")
            w.writerow(["sample","fragment","R1","R2","R1_taxon","R2_taxon","combined_taxon","mode"])
            for r in read_rows(source/"fragment_calls.tsv"):
                s,fid,q1,q2=(r[k] for k in ("sample","fragment","R1","R2"))
                a,b,tx,mode=classify(q1,q2)
                w.writerow((s,fid,q1,q2,a,b,tx,mode));counts[s,tx,mode]+=1
                oldcounts[s,r["combined_taxon"],r["mode"]]+=1
        expected=Counter({(r["sample"],r["taxon"],r["mode"]):int(r["fragments"]) for r in read_rows(source/"taxon_evidence.tsv")})
        if oldcounts!=expected or sum(counts.values())!=sum(expected.values()):
            raise ValueError("Original fragment accounting failure")
        with (d/"taxon_evidence.tsv").open("w") as f:
            w=csv.writer(f,delimiter="\t",lineterminator="\n");w.writerow(["sample","taxon","mode","fragments"])
            for k,n in sorted(counts.items()):w.writerow((*k,n))
        opt=dict((r["metric"],r["value"]) for r in read_rows(source/"optimization.tsv"))
        opt.update(backend="incremental_db",new_reference_count=str(len(delta)),reference_total_bases=str(dbsize),incremental_alignment_replay_seconds=str(round(time.monotonic()-start,3)))
        with (d/"optimization.tsv").open("w") as f:
            w=csv.writer(f,delimiter="\t",lineterminator="\n");w.writerow(["metric","value"]);w.writerows(opt.items())
        d.rename(out)
        print(f"PASS: {sum(counts.values()):,} original fragments reclassified using {len(delta)} added reference records",flush=True)

def read_rows(path):
    with path.open() as f:yield from csv.DictReader(f,delimiter="\t")

def variants(source,out,ref,tax,threads):
    dest=out/"samples"
    if not dest.exists():
        with tempfile.TemporaryDirectory(prefix=".variants_",dir=out) as t:
            d=Path(t);h=d/"hits.tsv"
            if (source/"variants.fasta").stat().st_size:
                run_search(source/"variants.fasta",ref,len(meta_read(tax)),h,threads,"subject")
            else:h.touch()
            calls=taxonomy_calls(h,meta_read(tax),90,90,.95)
            for old in sorted((source/"samples").iterdir()):
                if not old.is_dir():continue
                s=d/old.name;s.mkdir()
                for name in ("qc.tsv","variants.fasta","fastp.html","fastp.json"):
                    link(old/name,s/name)
                rows=read_tsv(old/"variants.tsv")
                for r in rows:
                    change=calls.get(r["variant"],dict(taxon="Unresolved",assignment="no_adequate_hit",identity="",query_coverage="",bitscore="",near_best_accessions=""))
                    r.update(change)
                write_tsv(s/"variants.tsv",rows,VAR)
            h.unlink();d.rename(dest)
    report(SimpleNamespace(out=str(out),samples=[str(p) for p in sorted(dest.iterdir()) if p.is_dir()],min_candidate_reads=10))
    def abund(path):
        c=Counter()
        for r in read_rows(path):c[r["sample"],r["variant"]]+=int(r["assigned_fragments"])
        return c
    if abund(source/"variants.tsv")!=abund(out/"variants.tsv"):
        raise ValueError("ASV count conservation failed")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--source",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--oldref",type=Path,required=True);p.add_argument("--ref",type=Path,required=True);p.add_argument("--tax",type=Path,required=True);p.add_argument("--threads",type=int,default=8)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    delta_panel(a.oldref,a.ref)
    if not (a.out/"fragment_evidence").exists():baseline(a.source/"fragment_evidence",a.out/"fragment_evidence",a.oldref,a.ref,a.tax,a.threads)
    variants(a.source,a.out,a.ref,a.tax,a.threads)
