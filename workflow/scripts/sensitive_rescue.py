#!/usr/bin/env python3
"""Apply the validated rescue policy to a manifest and completed baseline calls."""
import argparse
import itertools
import tempfile
from collections import Counter
from functools import lru_cache
from pathlib import Path

import rescue_policy as p

def run(sheet,ref,tax,baseline,preparation,out,threads):
    # Preserve the frozen production reference. Exact subsets are permitted for
    # the existing held-out mock test; unvalidated custom panels are not.
    frozen_ref,frozen_tax,frozen_meta=p.panel(Path(__file__).resolve().parents[2])
    refs=dict(p.fasta(ref))
    meta={r['accession']:r for r in p.table(tax)}
    frozen=dict(p.fasta(frozen_ref))
    if not refs or set(refs)!=set(meta) or any(frozen.get(k)!=v or frozen_meta.get(k)!=meta[k] for k,v in refs.items()):
        raise ValueError('Sensitive rescue requires the frozen production panel or an exact subset for held-out tests')
    if out.exists():
        raise FileExistsError(out)
    baseline_calls={}
    for r in p.table(baseline/'fragment_calls.tsv'):
        key=r['sample'],r['fragment']
        if key in baseline_calls:raise ValueError('Duplicate baseline fragment')
        baseline_calls[key]=(r['combined_taxon'],r['mode'])
    expected=Counter()
    short_counts=Counter()
    for r in p.table(preparation):
        if r['metric']=='raw':expected[r['sample']]+=int(r['count'])
        if r['metric']=='short':short_counts[r['sample']]+=int(r['count'])
    if Counter(k[0] for k in baseline_calls)+short_counts!=expected:
        raise ValueError('Baseline fragment accounting mismatch')
    out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.sensitive_',dir=out.parent) as tmp:
        d=Path(tmp)
        ids={}; pairs=[]; stats=[]; raw=Counter(); observed=set(); samples=set()
        for row in p.table(sheet):
            sample=row['sample']
            if sample in samples:raise ValueError('Duplicate manifest sample')
            samples.add(sample)
            primers=(row['forward'].upper(),row['reverse'].upper())
            spacer=int(row['spacer'])
            if not 0<=spacer<=8 or any(not s or set(s)-set('ACGT') for s in primers):raise ValueError('Invalid primers/spacer')
            c=Counter()
            for x,y in itertools.zip_longest(*(p.reads(Path(row[k])) for k in ('r1','r2'))):
                if x is None or y is None or x[0]!=y[0]:raise ValueError('Mate mismatch')
                key=sample,x[0]
                if key in observed:raise ValueError('Duplicate raw fragment')
                observed.add(key);raw[sample]+=1
                old,mode=baseline_calls.get(key,('Rejected_short','baseline_short'))
                qids=['','']
                # The successful pilot searched only previously unresolved evidence.
                if old in p.UNKNOWN:
                    z=[p.trim(*a[1:],i,primers=primers,spacer=spacer) for i,a in enumerate((x,y))]
                    c['no_primer']+=not any(t[2] for t in z)
                    both_short=all(t[1] is not None and t[1]<30 for t in z)
                    c['both_short']+=both_short
                    qids=[ids.setdefault(t[0],f'q{len(ids)+1}') if t[0] and not both_short else '' for t in z]
                    c['query_pairs']+=any(qids)
                pairs.append((sample,x[0],*qids,old,mode))
            stats.append((sample,raw[sample],c['no_primer'],c['both_short'],c['query_pairs']))
        if raw!=expected or not set(baseline_calls)<=observed or samples!=set(expected):
            raise ValueError('Raw/baseline fragment mismatch')
        p.write(d/'preparation.tsv',['sample','raw_pairs','unresolved_no_primer','unresolved_both_short','rescue_query_pairs'],stats)
        p.write(d/'reference_provenance.tsv',['file','sha256','records'],[(str(f),p.hashlib.sha256(f.read_bytes()).hexdigest(),len(meta)) for f in (ref,tax)])
        query=d/'rescue_queries.fasta';hitsfile=d/'rescue_hits.tsv'
        p.writefa(query,((k,s) for s,k in ids.items()))
        if ids:p.search(query,ref,hitsfile,threads)
        else:hitsfile.touch()
        hits=p.load_hits(hitsfile)
        if any(h.ref not in meta for hs in hits.values() for h in hs):raise ValueError('Unknown BLAST accession')
        @lru_cache(maxsize=131072)
        def assess(q1,q2):return p.rescue((hits.get(q1,[]),hits.get(q2,[])),meta)
        counts=Counter(); changes=Counter(); bysample=Counter()
        header=['sample','fragment','R1','R2','baseline_taxon','baseline_mode','candidate_taxon','mode','reference']
        allrows=[];rescued=[]
        for s,fid,q1,q2,old,oldmode in pairs:
            t,mode,reference=old,oldmode,''
            if old in p.UNKNOWN:
                nt,nm,nr=assess(q1,q2)
                if p.target(nt):
                    t,mode,reference=nt,nm,nr
                    rescued.append((s,fid,q1,q2,old,oldmode,t,mode,reference))
                    bysample[s,mode]+=1
            if p.target(old):
                if old!=t:raise ValueError('Existing target assignment altered')
                bysample[s,'baseline_target']+=1
            if p.target(t):bysample[s,'refined_target']+=1
            allrows.append((s,fid,q1,q2,old,oldmode,t,mode,reference))
            counts[s,t,mode]+=1;changes[s,old,t,mode]+=1
        if sum(counts.values())!=sum(raw.values()):raise ValueError('Final fragment accounting failed')
        p.write(d/'fragment_calls.tsv',header,allrows)
        p.write(d/'rescued_fragments.tsv',header,rescued)
        p.write(d/'taxon_evidence.tsv',['sample','taxon','mode','fragments'],[(*k,v) for k,v in sorted(counts.items())])
        p.write(d/'comparison.tsv',['sample','baseline_taxon','refined_taxon','mode','fragments'],[(*k,v) for k,v in sorted(changes.items())])
        summary=[(s,raw[s],bysample[s,'baseline_target'],bysample[s,'partial_reference_candidate'],bysample[s,'joint_divergent_candidate'],bysample[s,'refined_target']) for s in sorted(samples)]
        for s,n,b,pa,jo,fin in summary:
            if not 0<=b<=fin<=n or fin!=b+pa+jo:raise ValueError('Rescue count mismatch')
        p.write(d/'summary.tsv',['sample','raw_pairs','baseline_target','partial_rescue','joint_rescue','refined_target'],summary)
        d.rename(out)
    print('PASS: sensitive candidate detection; baseline assignments preserved; additional candidates:',len(rescued))

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('sheet','ref','tax','baseline','preparation','out'):
        a.add_argument('--'+k,type=Path,required=True)
    a.add_argument('--threads',type=int,default=8)
    x=a.parse_args()
    p.selftest()
    run(x.sheet,x.ref,x.tax,x.baseline,x.preparation,x.out,x.threads)
