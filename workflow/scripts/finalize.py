"""Conservative LULU by taxon, branch and exact length; diagnostic counts never altered."""
import csv,sys,os,subprocess,tempfile,html
from pathlib import Path
from collections import defaultdict,Counter
from analyse import fasta

def read(p):
    with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,fields,rows):
    with open(p,'w') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(fields);w.writerows(rows)
def target(t):return t.startswith('Trypanosoma ') or t=='Trypanozoon'
def status(n,raw,neg,hasneg):
    if raw<10:return 'insufficient_data'
    if n<10:return 'trace_review'
    if neg:return 'negative_control_signal_review'
    return 'candidate_review' if hasneg else 'candidate_uncontrolled'
def main(root):
    v=read(root/'variants.tsv'); qc=read(root/'qc.tsv'); seq=dict(fasta(root/'variants.fasta')); samples=sorted(r['sample'] for r in qc)
    roles={r['sample']:r['role'] for r in qc}; raw={r['sample']:int(r['input_pairs']) for r in qc}
    counts=defaultdict(Counter); groups=defaultdict(set); labels=defaultdict(set)
    for r in v:
        k=r['variant'];counts[k][r['sample']]+=int(r['assigned_fragments']);labels[k].add(r['taxon'])
    for r in v:
        k=r['variant'];t=r['taxon']
        if target(t) and len(labels[k])==1 and r['assignment']=='candidate':groups[t,r['branch'],len(seq[k])].add(k)
    # Never curate a variant with conflicting or divergent annotation in any sample.
    blocked={r['variant'] for r in v if r['assignment']!='candidate'}
    curated={k:dict(c) for k,c in counts.items()}; audit=[]
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        d=Path(tmp)
        for group,ids in sorted(groups.items()):
            ids=sorted(ids-blocked)
            if len(ids)<2:continue
            write(d/'counts.tsv',['variant',*samples],[(k,*(counts[k][s] for s in samples)) for k in ids])
            # Same-length ungapped comparison is conservative; indel variants are not merged here.
            matches=[(a,b,100*sum(x==y for x,y in zip(seq[a],seq[b]))/len(seq[a])) for a in ids for b in ids if a!=b]
            matches=[r for r in matches if r[2]>=97]
            if not matches:continue
            with (d/'matches.tsv').open('w') as f:csv.writer(f,delimiter='\t').writerows(matches)
            subprocess.run([os.environ.get('ITS_RSCRIPT','Rscript'),'--vanilla',str(Path(__file__).with_name('curate.R')),str(d/'counts.tsv'),str(d/'matches.tsv'),str(d/'curated.tsv')],check=True)
            with (d/'curated.tsv').open() as f:
                rr=list(csv.reader(f,delimiter='\t')); assert rr[0][1:]==samples
            result={r[0]:dict(zip(samples,map(int,r[1:]))) for r in rr[1:]}
            assert set(result)<=set(ids)
            assert all(sum(result[k][s] for k in result)==sum(counts[k][s] for k in ids) for s in samples)
            for k in ids:curated.pop(k)
            curated.update(result)
            audit.append((*group,len(ids),len(result)))
    write(root/'lulu_comparison.tsv',['taxon','branch','length','before','after'],audit)
    write(root/'curated_asv_counts.tsv',['variant',*samples],[(k,*(c.get(s,0) for s in samples)) for k,c in sorted(curated.items())])
    with (root/'curated_asvs.fasta').open('w') as f:
        for k in sorted(curated):f.write(f'>{k}\n{seq[k]}\n')
    detection(root)
    print('LULU eligible groups processed:',len(audit),'variants before/after:',len(counts),len(curated))
    print('Sample detection: provisional candidates only; threshold 10 is not a validated limit of detection.')
def detection(root):
    qc=read(root/"qc.tsv"); samples=sorted(r["sample"] for r in qc)
    roles={r["sample"]:r["role"] for r in qc}; raw={r["sample"]:int(r["input_pairs"]) for r in qc}
    d=defaultdict(Counter)
    evidence=root/'fragment_evidence_sensitive/taxon_evidence.tsv'
    if not evidence.is_file():evidence=root/'fragment_evidence_refined/taxon_evidence.tsv'
    for r in read(evidence):d[r['sample']][r['taxon']]+=int(r['fragments'])
    neg={t for s,c in d.items() if roles[s]=='negative' for t,n in c.items() if n and target(t)}
    hasneg='negative' in roles.values(); rows=[]
    for s in samples:
        taxa=[t for t in sorted(d[s]) if target(t)]
        for t in taxa or ['No_target_candidate']:
            n=d[s][t]; st=status(n,raw[s],t in neg,hasneg) if taxa else ('insufficient_data' if raw[s]<10 else 'no_target_candidate_not_confirmed_negative')
            rows.append((s,roles[s],raw[s],t,n,st))
    write(root/'sample_detection.tsv',['sample','role','raw_pairs','taxon','fragments','status'],rows)

if __name__=="__main__":
    if len(sys.argv)==3 and sys.argv[2]=="--detection-only":detection(Path(sys.argv[1]))
    else:main(Path(sys.argv[1]))
