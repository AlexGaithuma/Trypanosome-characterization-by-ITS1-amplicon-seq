#!/usr/bin/env python3
"""Conservative raw-fragment diagnostic, not a replacement for denoising."""
import argparse,csv,gzip,subprocess,math
from competitive import FIELDS,parse,pair
from pathlib import Path
from collections import defaultdict,Counter
from itertools import zip_longest
P=None; SP=2
rc=lambda s:s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def reads(p):
    with (gzip.open(p,'rt') if str(p).endswith('.gz') else p.open()) as f:
        while (h:=f.readline()):
            s=f.readline().strip(); plus=f.readline(); q=f.readline().strip()
            if not h.startswith('@') or not plus.startswith('+') or len(s)!=len(q): raise ValueError(p)
            yield h.split()[0].removesuffix('/1').removesuffix('/2'),s,q

def trim(s,q,i):
    # Exact front primer after two diversity bases; conservative diagnostic.
    if not s[SP:].startswith(P[i]): return None,False
    k=SP+len(P[i]); s,q=s[k:],q[k:]; end=s.find(rc(P[1-i])); short=0<=end<100
    if end>=0: s,q=s[:end],q[:end]
    # For unbounded mates, rescue a high-quality prefix without inventing bases.
    if end<0:
        ee=0.0; k=0
        for base,qual in zip(s,q):
            ee+=10**(-(ord(qual)-33)/10)
            if base not in 'ACGT' or ee>5: break
            k+=1
        s,q=s[:k],q[:k]
    if len(s)<100 or any(b not in 'ACGT' for b in s) or sum(10**(-(ord(c)-33)/10) for c in q)>5: return None,short
    return s,short

def write(p,header,rows):
    with p.open('w') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(header);w.writerows(rows)


def main():
    global P,SP
    a=argparse.ArgumentParser();a.add_argument('sheet',type=Path);a.add_argument('ref',type=Path);a.add_argument('taxonomy',type=Path);a.add_argument('out',type=Path);a.add_argument('--threads',type=int,default=4);a=a.parse_args()
    meta={r['accession']:r['taxon'] for r in csv.DictReader(a.taxonomy.open(),delimiter='\t')}
    a.out.mkdir(parents=True,exist_ok=True); seqs={}; pairs=[]; qc=Counter(); lengths=Counter()
    for row in csv.DictReader(a.sheet.open(),delimiter='\t'):
        sample=row['sample']; P=(row['forward'],row['reverse']); SP=int(row['spacer'])
        for x,y in zip_longest(reads(Path(row['r1'])),reads(Path(row['r2']))):
            if x is None or y is None or x[0]!=y[0]: raise ValueError('Mate mismatch')
            qc[sample,'raw']+=1; t=[trim(*z[1:],i) for i,z in enumerate((x,y))]
            for i,z in enumerate((x,y)):
                if z[1][SP:].startswith(P[i]):
                    end=z[1].find(rc(P[1-i]),SP+len(P[i]))
                    if end>=0: lengths[sample,i+1,end-SP-len(P[i])]+=1
            if any(v[1] for v in t): qc[sample,'short']+=1;continue
            ids=[]
            for i,(s,_) in enumerate(t):
                if s is None: ids.append('');continue
                qc[sample,f'R{i+1}_pass']+=1; ids.append(seqs.setdefault(s,f'q{len(seqs)+1}'))
            pairs.append((sample,x[0],*ids))
    with (a.out/'queries.fasta').open('w') as f:
        for s,k in seqs.items(): f.write(f'>{k}\n{s}\n')
    write(a.out/'pairs.tsv',['sample','fragment','R1','R2'],pairs)
    write(a.out/'preparation.tsv',['sample','metric','count'],[(s,k,v) for (s,k),v in sorted(qc.items())])
    write(a.out/'primer_bounded_lengths.tsv',['sample','mate','insert_bp','count'],[(*k,v) for k,v in sorted(lengths.items())])
    hits=defaultdict(list)
    (a.out/'hits.tsv').touch()
    if seqs:
        subprocess.run(['blastn','-task','blastn','-query',str(a.out/'queries.fasta'),'-subject',str(a.ref),'-dust','no','-evalue','1e-10','-max_target_seqs',str(max(500,len(meta))),'-max_hsps','1','-outfmt','6 '+FIELDS,'-out',str(a.out/'hits.tsv')],check=True)
        hits=parse(a.out/'hits.tsv')
    rows=[];counts=Counter()
    for sample,f,q1,q2 in pairs:
        c1,c2,c,mode=pair(hits[q1],hits[q2],meta)
        rows.append((sample,f,q1,q2,c1,c2,c,mode));counts[sample,c,mode]+=1
    write(a.out/'fragment_calls.tsv',['sample','fragment','R1','R2','R1_taxon','R2_taxon','combined_taxon','mode'],rows)
    write(a.out/'taxon_evidence.tsv',['sample','taxon','mode','fragments'],[(*k,v) for k,v in sorted(counts.items())])
    write(a.out/'query_sequences.tsv',['query','sequence'],[(k,s) for s,k in seqs.items()])
    for sample in {k[0] for k in qc}:
        assert sum(v for k,v in counts.items() if k[0]==sample)+qc[sample,'short']==qc[sample,'raw']
if __name__=='__main__': main()
