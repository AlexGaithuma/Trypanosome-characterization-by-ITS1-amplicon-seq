"""RC4-equivalent diagnostic; unique sequences searched once, repeated pairs classified once.
Native BLAST+ indexed search enabled only after a real-data equivalence benchmark.
"""
import argparse,csv,json,time,subprocess,tempfile
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import zip_longest
from pathlib import Path
import diagnostic as legacy
from competitive import FIELDS,parse,pair
from analyse import fasta

def run_search(query,ref,n,output,threads,backend,dbsize=None):
    if backend not in ('subject','db'):raise ValueError(backend)
    common=['blastn','-task','blastn','-query',str(query),'-dust','no','-evalue','1e-10',
            '-max_target_seqs',str(max(500,n)),'-max_hsps','1']
    if dbsize is not None:common.extend(['-dbsize',str(dbsize)])
    if backend=='subject':
        subprocess.run(common+['-subject',str(ref),'-outfmt','6 '+FIELDS,'-out',str(output)],check=True)
    else:
        # The database is local, made once for the whole query batch, never downloaded.
        with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
            db=Path(tmp)/'ref'
            subprocess.run(['makeblastdb','-in',str(ref),'-dbtype','nucl','-parse_seqids','-out',str(db)],check=True,stdout=subprocess.DEVNULL)
            subprocess.run(common+['-db',str(db),'-num_threads',str(threads),'-outfmt','6 '+FIELDS.replace('sseqid','saccver'),'-out',str(output)],check=True)

def meta_read(path):
    with open(path) as f:return {r['accession']:r['taxon'] for r in csv.DictReader(f,delimiter='\t')}

def cache_pair(hits,meta):
    @lru_cache(maxsize=131072)
    def classify(q1,q2):
        return pair(hits.get(q1,[]),hits.get(q2,[]),meta)
    return classify

def main():
    a=argparse.ArgumentParser();a.add_argument('sheet',type=Path);a.add_argument('ref',type=Path);a.add_argument('taxonomy',type=Path);a.add_argument('out',type=Path);a.add_argument('--threads',type=int,default=4);a.add_argument('--backend',choices=['subject','db'],required=True);a=a.parse_args()
    start=time.monotonic();meta=meta_read(a.taxonomy)
    a.out.mkdir(parents=True,exist_ok=True); seqs={};qc=Counter();lengths=Counter()
    # Stream the original fragment IDs to disk; avoid keeping both fragment lists in RAM.
    with a.sheet.open() as sheet,(a.out/'pairs.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['sample','fragment','R1','R2'])
        for row in csv.DictReader(sheet,delimiter='\t'):
            sample=row['sample'];legacy.P=(row['forward'],row['reverse']);legacy.SP=int(row['spacer'])
            qc[sample,'raw']+=0
            for x,y in zip_longest(legacy.reads(Path(row['r1'])),legacy.reads(Path(row['r2']))):
                if x is None or y is None or x[0]!=y[0]:raise ValueError('Mate mismatch')
                qc[sample,'raw']+=1;t=[legacy.trim(*z[1:],i) for i,z in enumerate((x,y))]
                for i,z in enumerate((x,y)):
                    if z[1][legacy.SP:].startswith(legacy.P[i]):
                        end=z[1].find(legacy.rc(legacy.P[1-i]),legacy.SP+len(legacy.P[i]))
                        if end>=0:lengths[sample,i+1,end-legacy.SP-len(legacy.P[i])]+=1
                if any(v[1] for v in t):qc[sample,'short']+=1;continue
                ids=[]
                for i,(s,_) in enumerate(t):
                    if s is None:ids.append('');continue
                    qc[sample,f'R{i+1}_pass']+=1
                    if s not in seqs:seqs[s]=f'q{len(seqs)+1}'
                    ids.append(seqs[s])
                w.writerow((sample,x[0],*ids))
    with (a.out/'queries.fasta').open('w') as f:
        for s,k in seqs.items():f.write(f'>{k}\n{s}\n')
    legacy.write(a.out/'preparation.tsv',['sample','metric','count'],[(s,k,v) for (s,k),v in sorted(qc.items())])
    legacy.write(a.out/'primer_bounded_lengths.tsv',['sample','mate','insert_bp','count'],[(*k,v) for k,v in sorted(lengths.items())])
    prep_time=time.monotonic()-start
    hitsfile=a.out/'hits.tsv';hitsfile.write_text('')
    if seqs:run_search(a.out/'queries.fasta',a.ref,len(meta),hitsfile,a.threads,a.backend)
    hits=parse(hitsfile)
    if any(h[0] not in meta for hh in hits.values() for h in hh):raise ValueError('BLAST reference accession mismatch')
    search_time=time.monotonic()-start-prep_time
    classify=cache_pair(hits,meta);counts=Counter()
    with (a.out/'pairs.tsv').open() as f,(a.out/'fragment_calls.tsv').open('w') as o:
        w=csv.writer(o,delimiter='\t',lineterminator='\n');w.writerow(['sample','fragment','R1','R2','R1_taxon','R2_taxon','combined_taxon','mode'])
        for r in csv.DictReader(f,delimiter='\t'):
            s,fid,q1,q2=(r[k] for k in ('sample','fragment','R1','R2'))
            c1,c2,c,mode=classify(q1,q2);w.writerow((s,fid,q1,q2,c1,c2,c,mode));counts[s,c,mode]+=1
    for s in {k[0] for k in qc}:
        assert sum(v for k,v in counts.items() if k[0]==s)+qc[s,'short']==qc[s,'raw']
    legacy.write(a.out/'query_sequences.tsv',['query','sequence'],[(k,s) for s,k in seqs.items()])
    # Taxon evidence is the workflow's completion target; write it only after accounting.
    info=classify.cache_info()
    legacy.write(a.out/'optimization.tsv',['metric','value'],[
        ('backend',a.backend),('unique_mate_sequences',len(seqs)),('usable_mate_observations',sum(v for (s,k),v in qc.items() if k in ('R1_pass','R2_pass'))),
        ('classified_fragments',sum(counts.values())),('pair_cache_hits',info.hits),('pair_cache_misses',info.misses),
        ('preparation_seconds',round(prep_time,3)),('alignment_seconds',round(search_time,3)),('total_seconds',round(time.monotonic()-start,3))])
    legacy.write(a.out/'taxon_evidence.tsv',['sample','taxon','mode','fragments'],[(*k,v) for k,v in sorted(counts.items())])
    print('Diagnostic:',a.backend,'unique mate sequences:',len(seqs),'pair cache hits:',info.hits)
if __name__=='__main__':main()
