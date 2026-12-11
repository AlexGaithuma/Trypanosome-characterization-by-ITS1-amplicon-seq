#!/usr/bin/env python3
"""Length-aware ITS amplicon profiling. Counts are fragments, not parasites."""
import argparse
import csv
import gzip
import hashlib
import html
import json
from collections import Counter, defaultdict
from pathlib import Path
import subprocess
import shutil
import math
from competitive import FIELDS,parse,call,near

def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]

def fasta(path):
    with open(path) as fh:
        name, seq = None, []
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq).upper()
                name, seq = line[1:].split()[0], []
            elif line:
                seq.append(line)
        if name is not None:
            yield name, "".join(seq).upper()

def fastq_count(path):
    if not path.exists():
        return 0
    with gzip.open(path, "rt") as fh:
        count = sum(1 for _ in fh)
    if count % 4:
        raise ValueError(f"Invalid FASTQ: {path}")
    return count // 4

def abundance(label):
    return int(label.split(";size=")[1].split(";")[0])

def write_tsv(path, rows, columns):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=columns, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

VAR = ["sample", "role", "branch", "variant", "length", "denoised_support", "assigned_fragments",
       "taxon", "assignment", "identity", "query_coverage", "bitscore", "near_best_accessions"]
QC = ["sample", "role", "input_pairs", "fastp_merged", "fastp_unmerged_pairs", "fastp_forward_orphans",
      "fastp_reverse_orphans", "fastp_discarded_pairs", "unknown_insert_pairs", "insert_size_evaluated_pairs", "insert_size_peak", "insert_size_short_pairs",
      "merged_primer_pass", "partial_primer_pass", "orphan_primer_pass", "merged_ee_pass", "partial_ee_pass",
      "assigned_merged", "assigned_partial", "unassigned_after_ee", "total_assigned"]
TAX = ["sample", "role", "taxon", "merged_fragments", "partial_fragments", "total_fragments", "status", "control_status"]

def taxonomy_calls(hits_path, meta, min_id, min_cov, fraction):
    output={}
    for q,h in parse(hits_path,min_cov).items():
        taxon=call(h,meta,min_id,fraction); n=near(h,fraction); first=max(n,key=lambda x:x[1])
        status='candidate' if first[4]>=95 else 'divergent_candidate'
        if taxon in ('Ambiguous','Unresolved'):status='review'
        elif not (taxon.startswith('Trypanosoma ') or taxon=='Trypanozoon'):status='non_target'
        output[q]=dict(taxon=taxon,assignment=status,identity=first[4],query_coverage=first[5],bitscore=first[1],near_best_accessions=';'.join(sorted({x[0] for x in n})))
    return output

def taxon_or_not(hit, meta):
    return meta[hit[0]].startswith("Trypanosoma ") or meta[hit[0]] == "Trypanozoon"

def validate_pairs(r1, r2):
    """Fail before merging if mates differ in order or record count."""
    from itertools import zip_longest
    def records(path):
        opener = gzip.open if str(path).endswith(".gz") else open
        with opener(path,"rt") as f:
            while True:
                h=f.readline()
                if not h: break
                s,p,q=(f.readline().rstrip("\r\n") for _ in range(3))
                if not h.startswith("@") or not p.startswith("+") or not s or len(s)!=len(q):
                    raise ValueError(f"Malformed FASTQ: {path}")
                yield h.split()[0].removesuffix("/1").removesuffix("/2")
    n=0
    for x,y in zip_longest(records(r1),records(r2)):
        if x!=y: raise ValueError(f"Mate order/count mismatch at record {n+1}: {x} vs {y}")
        n+=1
    return n

def run_sample(a):
    raw_pairs=validate_pairs(a.r1,a.r2)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    work = out / "work"
    work.mkdir(exist_ok=True)
    log = (out / "commands.log").open("w")
    for tool in ["fastp","cutadapt","vsearch","blastn"]:
        flag="-version" if tool=="blastn" else "--version"
        subprocess.run([tool,flag],stdout=log,stderr=log,check=True)
    for ref in (a.reference,a.taxonomy):
        print(f"SHA256 {ref} {hashlib.sha256(Path(ref).read_bytes()).hexdigest()}",file=log,flush=True)
    def run(cmd):
        import shlex
        cmd = list(map(str, cmd))
        print(shlex.join(cmd), file=log, flush=True)
        subprocess.run(cmd, stdout=log, stderr=log, check=True)
    paths = {x: work / (x + ".fq.gz") for x in ["merged", "r1", "r2", "orphan1", "orphan2", "full", "partial1", "partial2", "orphan_trim"]}
    run(["fastp", "-i", a.r1, "-I", a.r2, "--merge", "--merged_out", paths["merged"],
         "-o", paths["r1"], "-O", paths["r2"], "--unpaired1", paths["orphan1"], "--unpaired2", paths["orphan2"],
         "-j", out/"fastp.json", "-h", out/"fastp.html", "-w", min(a.threads,16),
         "--overlap_len_require", 30, "--overlap_diff_limit", 3, "--overlap_diff_percent_limit", 5,
         "--length_required", a.min_length, "--disable_trim_poly_g", "--dont_eval_duplication"])
    for key in ("merged","r1","r2","orphan1","orphan2"):
        if not paths[key].exists():
            with gzip.open(paths[key],"wt"):pass
    j = json.loads((out/"fastp.json").read_text())
    input_pairs = j["summary"]["before_filtering"]["total_reads"] // 2
    if input_pairs!=raw_pairs: raise ValueError("fastp input count differs from validated FASTQ")
    n = {k: fastq_count(paths[k]) for k in ["merged", "r1", "r2", "orphan1", "orphan2"]}
    if n["r1"] != n["r2"] or sum(n[k] for k in ["merged","r1","orphan1","orphan2"]) > input_pairs:
        raise ValueError("Fragment accounting failed")
    qc = dict(sample=a.sample, role=a.role, input_pairs=input_pairs, fastp_merged=n["merged"],
              fastp_unmerged_pairs=n["r1"], fastp_forward_orphans=n["orphan1"], fastp_reverse_orphans=n["orphan2"],
              fastp_discarded_pairs=input_pairs-sum(n[k] for k in ["merged","r1","orphan1","orphan2"]),
              unknown_insert_pairs=j["insert_size"]["unknown"], insert_size_peak=j["insert_size"]["peak"])
    hist = j["insert_size"]["histogram"]
    qc["insert_size_evaluated_pairs"] = sum(hist) + qc["unknown_insert_pairs"]
    # fastp v1.0.1 bins are indexed by bp; unknown also includes overlaps >=512 bp.
    intended_min=a.min_length+len(a.forward)+len(a.reverse)+2*a.spacer
    qc["insert_size_short_pairs"]=sum(hist[:intended_min])
    write_tsv(out/"insert_size.tsv", ({"length_bin": i, "count": c} for i,c in enumerate(hist) if c),
              ["length_bin","count"])
    spacer = "N" * a.spacer
    f, r = spacer+a.forward, spacer+a.reverse
    # Require both ends for merged fragments. For unmerged fragments the opposite primer may be absent.
    ca = ["cutadapt","-j",a.threads,"-e",0.1,"--no-indels","--discard-untrimmed","-m",a.min_length]
    # Reverse-complement the biological primers; preserve wildcard spacer.
    run(ca+["-a",f"^{f}...{rc(a.reverse)}{spacer}$","-o",paths["full"],paths["merged"]])
    run(ca+["-a",f"^{f}...{rc(a.reverse)}","-A",f"^{r}...{rc(a.forward)}",
            "--pair-filter=any","-o",paths["partial1"],"-p",paths["partial2"],paths["r1"],paths["r2"]])
    run(ca+["-a",f"^{f}...{rc(a.reverse)}","-o",paths["orphan_trim"],paths["orphan1"]])
    qc.update(merged_primer_pass=fastq_count(paths["full"]), partial_primer_pass=fastq_count(paths["partial1"]),
              orphan_primer_pass=fastq_count(paths["orphan_trim"]))
    if qc["partial_primer_pass"] != fastq_count(paths["partial2"]):
        raise ValueError("Primer-trimmed mates became unsynchronized")
    rows = []
    meta_rows = read_tsv(a.taxonomy)
    meta = {row["accession"]:row["taxon"] for row in meta_rows}
    ref_ids = [x for x,_ in fasta(a.reference)]
    if len(meta)!=len(meta_rows) or len(ref_ids)!=len(set(ref_ids)) or set(ref_ids)!=set(meta) or not meta:
        raise ValueError("Reference FASTA and taxonomy accession IDs must match uniquely")
    with open(out/"variants.fasta","w") as faout:
        for branch, streams in [("merged",["full"]),("partial",["partial1","orphan_trim"])]:
            filtered = []
            for stream in streams:
                dest=work/(stream+".fa")
                if qc[{"full":"merged_primer_pass","partial1":"partial_primer_pass","orphan_trim":"orphan_primer_pass"}[stream]]:
                    run(["vsearch","--fastq_filter",paths[stream],"--fastq_maxee",a.max_ee,
                         "--fastq_maxns",0,"--fastq_minlen",a.min_length,"--fastaout",dest])
                else:
                    dest.write_text("")
                filtered.append(dest)
            combined = work/(branch+".fa")
            with open(combined,"wb") as dst:
                for src in filtered:
                    with open(src,"rb") as fh: shutil.copyfileobj(fh,dst)
            n_pass = sum(1 for _ in fasta(combined))
            qc[branch+"_ee_pass"]=n_pass
            qc["assigned_"+branch]=0
            if not n_pass:
                continue
            uniq, denoise, clean = [work/(branch+"_"+x+".fa") for x in ("uniq","denoised","clean")]
            run(["vsearch","--fastx_uniques",combined,"--sizeout","--relabel","U","--fastaout",uniq])
            run(["vsearch","--cluster_unoise",uniq,"--minsize",a.min_variant_reads,"--sizein","--sizeout",
                 "--centroids",denoise,"--threads",a.threads])
            if not denoise.stat().st_size: continue
            run(["vsearch","--uchime3_denovo",denoise,"--sizein","--sizeout","--nonchimeras",clean])
            if not clean.stat().st_size: continue
            # Reassign quality-filtered dereplicated observations to unique nearest surviving variants.
            # Tied alignments are not allocated. Keep branches separate; each fragment counts at most once.
            targets=work/(branch+"_targets.fa")
            variants={}
            with targets.open("w") as t:
                for label, seq in fasta(clean):
                    vid=branch+"_"+hashlib.sha256(seq.encode()).hexdigest()[:24]
                    variants[vid]=(seq,abundance(label))
                    t.write(f">{vid}\n{seq}\n")
            matches=work/(branch+"_map.tsv")
            run(["vsearch","--usearch_global",uniq,"--db",targets,"--id",a.map_identity,"--query_cov",0.99,
                 "--target_cov",0.99,"--strand","plus","--maxaccepts",0,"--maxrejects",0,"--top_hits_only",
                 "--userout",matches,"--userfields","query+target+id","--threads",a.threads])
            byquery=defaultdict(set)
            with matches.open() as fh:
                for line in fh:
                    q,t,_=line.rstrip().split("\t")
                    byquery[q].add(t)
            counts=Counter()
            for q, ts in byquery.items():
                if len(ts)==1: counts[next(iter(ts))]+=abundance(q)
            hitfile=work/(branch+"_blast.tsv")
            run(["blastn","-task","blastn","-query",targets,"-subject",a.reference,"-dust","no","-evalue","1e-10",
                 "-max_target_seqs",max(500,len(meta)),"-max_hsps",1,"-outfmt","6 "+FIELDS,"-out",hitfile])
            calls=taxonomy_calls(hitfile,meta,a.min_identity,a.min_query_coverage,a.near_best_fraction)
            for vid,(seq,support) in variants.items():
                row=dict(sample=a.sample, role=a.role, branch=branch, variant=vid,length=len(seq),
                         denoised_support=support,assigned_fragments=counts[vid])
                row.update(calls.get(vid,dict(taxon="Unresolved",assignment="no_adequate_hit")))
                rows.append(row)
                qc["assigned_"+branch]+=counts[vid]
                faout.write(f">{vid}\n{seq}\n")
            if qc["assigned_"+branch]>n_pass: raise ValueError("Double-counted fragments")
    qc["total_assigned"]=qc["assigned_merged"]+qc["assigned_partial"]
    qc["unassigned_after_ee"]=qc["merged_ee_pass"]+qc["partial_ee_pass"]-qc["total_assigned"]
    if qc["total_assigned"]>input_pairs: raise ValueError("Fragment accounting failed")
    write_tsv(out/"variants.tsv",rows,VAR)
    write_tsv(out/"qc.tsv",[qc],QC)
    log.close()
    shutil.rmtree(work)

def report(a):
    out=Path(a.out)
    var, qc, seqs = [], [], {}
    for sample in map(Path,a.samples):
        var.extend(read_tsv(sample/"variants.tsv"))
        qc.extend(read_tsv(sample/"qc.tsv"))
        for k,s in fasta(sample/"variants.fasta"):
            if k in seqs and seqs[k]!=s: raise ValueError("Variant ID collision")
            seqs[k]=s
    counts=defaultdict(Counter)
    strong=Counter()
    for row in var:
        counts[row["sample"],row["role"],row["taxon"]][row["branch"]]+=int(row["assigned_fragments"])
        if row["assignment"]=="candidate":
            strong[row["sample"],row["role"],row["taxon"]]+=int(row["assigned_fragments"])
    neg=Counter()
    for (sample,role,taxon),c in counts.items():
        if role=="negative": neg[taxon]=max(neg[taxon],sum(c.values()))
    has_neg=any(x["role"]=="negative" for x in qc)
    tax=[]
    for (sample,role,taxon),c in sorted(counts.items()):
        total=sum(c.values())
        status=("unresolved_or_nontarget" if not (taxon.startswith("Trypanosoma ") or taxon=="Trypanozoon")
                else "below_candidate_threshold" if total<a.min_candidate_reads
                else "negative_control_signal" if neg[taxon]>0
                else "divergent_candidate_review" if strong[sample,role,taxon]<a.min_candidate_reads
                else "candidate_uncontrolled" if not has_neg
                else "candidate_review")
        tax.append(dict(sample=sample,role=role,taxon=taxon,merged_fragments=c["merged"],
                        partial_fragments=c["partial"],total_fragments=total,status=status,
                        control_status="not_labelled" if not has_neg else "signal_in_negative" if neg[taxon]>0 else "no_signal_in_labelled_negative"))
    write_tsv(out/"variants.tsv",var,VAR)
    write_tsv(out/"qc.tsv",qc,QC)
    write_tsv(out/"taxon_counts.tsv",tax,TAX)
    with (out/"variants.fasta").open("w") as f:
        for k,s in sorted(seqs.items()): f.write(f">{k}\n{s}\n")
    def table(rows,columns):
        esc=lambda x: html.escape(str(x))
        return "<table><thead><tr>"+"".join(f"<th>{esc(c)}</th>" for c in columns)+"</tr></thead><tbody>"+"".join(
            "<tr>"+"".join(f"<td>{esc(r.get(c,''))}</td>" for c in columns)+"</tr>" for r in rows)+"</tbody></table>"
    def fragment_chart():
        rows=[]
        for q in qc:
            n=int(q["input_pairs"])
            m,p=int(q["assigned_merged"]),int(q["assigned_partial"])
            u=n-m-p
            widths=[100*x/max(n,1) for x in (m,p,u)]
            text=f"{m:,} merged · {p:,} partial · {u:,} not assigned / {n:,} raw pairs"
            bars="".join(f"<span class='seg s{i}' style='width:{v:.3f}%'></span>" for i,v in enumerate(widths))
            rows.append(f"<div class='chart-row'><strong>{html.escape(q['sample'])}</strong>"
                        f"<div class='bar' role='img' aria-label='{text}'>{bars}</div><small>{text}</small></div>")
        return "".join(rows)
    (out/"report.html").write_text("""<!doctype html><html lang='en'><meta charset='utf-8'><meta name='viewport' content='width=device-width,initial-scale=1'>
<title>Trypanosome ITS1 evidence</title><style>body{font:16px system-ui,sans-serif;margin:2rem;color:#172c38}h1,h2{color:#145b68}
table{border-collapse:collapse;width:100%;font-size:.9rem}td,th{padding:.55rem;border-bottom:1px solid #dadfe2;text-align:left}
th{background:#e6f1ef}section{overflow:auto}a{color:#145b68}.note{background:#fff1d8;padding:1rem;border-radius:8px}
.chart-row{display:grid;grid-template-columns:minmax(8rem,16rem) 1fr;gap:.3rem 1rem;align-items:center;margin:1rem 0}.chart-row small{grid-column:2;color:#45616c}
.bar{height:1.15rem;display:flex;background:#e5e9ec;overflow:hidden;border-radius:.3rem}.seg{height:100%;display:block}.s0{background:#147e89}.s1{background:#c78533}.s2{background:#d8dfe3}
.legend{display:flex;gap:1rem;flex-wrap:wrap;font-size:.9rem}.legend span:before{content:'';display:inline-block;height:.8rem;width:.8rem;margin-right:.3rem;border-radius:.1rem}
.legend .merged:before{background:#147e89}.legend .partial:before{background:#c78533}.legend .unassigned:before{background:#d8dfe3}
@media(max-width:600px){body{margin:1rem}.chart-row{grid-template-columns:1fr}.chart-row small{grid-column:1}}</style>
<h1>Trypanosome ITS1 profiling</h1><p class='note'>Research-use candidate DNA signals, not clinical diagnoses.
ITS1 cannot establish parasite load or resolve Trypanozoon species/subspecies reliably. Negative results do not establish absence.
Divergent candidates (90–95% identity by default) need additional confirmation. The bundled reference is a limited starter panel; validate controls and expand it for new taxa. Fragment lengths are advisory only. The fastp overlap histogram samples thread 0; the unknown bin includes non-overlaps and sizes of 512 bp or greater. Compare unknown_insert_pairs and insert_size_short_pairs to insert_size_evaluated_pairs, not all input pairs.</p>
<p><a href='qc.tsv'>QC TSV</a> · <a href='taxon_counts.tsv'>Taxon counts TSV</a> · <a href='variants.tsv'>Variant evidence TSV</a> · <a href='variants.fasta'>Sequences FASTA</a></p>
<h2>Raw fragment recovery</h2><div class='legend'><span class='merged'>Merged assigned</span><span class='partial'>Partial assigned</span><span class='unassigned'>Not assigned</span></div>"""+fragment_chart()+"""<h2>Sample QC</h2><section>"""+table(qc,QC)+"""</section><h2>Candidate taxonomic signals</h2><section>"""+table(tax,TAX)+
        "</section><h2>Per-sample fastp reports</h2><ul>"+"".join(f"<li><a href='samples/{html.escape(x['sample'])}/fastp.html'>{html.escape(x['sample'])}</a></li>" for x in qc)+"</ul>"+"<section id=\"citation\"><h2>How to cite this software</h2><p>If you use this software in research, please cite the original study:</p><p>Gaithuma, A. K., Yamagishi, J., Martinelli, A., Hayashida, K., Kawai, N., Marsela, M., &amp; Sugimoto, C. (2019). A single test approach for accurate and sensitive detection and taxonomic characterization of trypanosomes by comprehensive analysis of internal transcribed spacer 1 amplicons. <i>PLOS Neglected Tropical Diseases, 13</i>(2), Article e0006842. <a href=\"https://doi.org/10.1371/journal.pntd.0006842\">https://doi.org/10.1371/journal.pntd.0006842</a></p></section>"+"</html>")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="command",required=True)
    s=sub.add_parser("sample")
    for k in ["r1","r2","reference","taxonomy","sample","forward","reverse","role","out"]:
        s.add_argument("--"+k,required=True)
    for k in ["spacer","threads"]: s.add_argument("--"+k,type=int,required=True)
    for k,v in dict(min_length=100,max_ee=5,min_variant_reads=4,map_identity=.98,min_identity=90,
                    min_query_coverage=90,near_best_fraction=.95,min_candidate_reads=10).items():
        s.add_argument("--"+k.replace("_","-"),type=float,default=v)
    r=sub.add_parser("report")
    r.add_argument("--out",required=True);r.add_argument("--samples",nargs="+",required=True)
    r.add_argument("--min-candidate-reads",type=float,default=10)
    a=p.parse_args()
    if a.command=="sample":
        for k in ["min_length","min_variant_reads"]:
            v=getattr(a,k)
            if v!=int(v) or v<1: p.error(k+" must be a positive integer")
            setattr(a,k,int(v))
        if not (0<a.map_identity<=1 and 0<a.near_best_fraction<=1 and 0<a.min_identity<=100 and 0<a.min_query_coverage<=100 and a.max_ee>0):
            p.error("Invalid filtering parameters")
        run_sample(a)
    else: report(a)

if __name__=="__main__": main()
