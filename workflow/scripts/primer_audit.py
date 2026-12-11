#!/usr/bin/env python3
"""Raw paired-read marker audit; exact motifs are evidence, not taxonomic calls."""
import argparse, csv, gzip, re
from collections import Counter
from itertools import zip_longest
from pathlib import Path

F16 = re.compile(r'GTG[CT]CAGC[AC]GCCGCGGTAA')
R16 = re.compile(r'GGACTAC[ACGT][ACG]GGGT[AT]TCTAAT')

def reads(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as handle:
        while (h := handle.readline()):
            s, p, q = (handle.readline().strip() for _ in range(3))
            if not h.startswith('@') or not p.startswith('+') or len(s) != len(q) or not s:
                raise ValueError(f'Malformed FASTQ: {path}')
            yield h.split()[0].removesuffix('/1').removesuffix('/2'), s.upper()

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('sheet', type=Path)
    p.add_argument('output', type=Path)
    p.add_argument('--reads-dir', type=Path, help='Optional relocated FASTQ directory')
    args = p.parse_args()
    paths = {}
    if args.reads_dir:
        for f in args.reads_dir.rglob('*'):
            if f.is_file():
                if f.name in paths: raise ValueError(f'Duplicate filename: {f.name}')
                paths[f.name] = f
    with args.sheet.open() as handle, args.output.open('x', newline='') as out:
        fields = ['sample','raw_pairs','its_both','its_forward_only','its_reverse_only','sixteenS_both','sixteenS_forward_only','sixteenS_reverse_only','both_marker_pairs','neither_complete_pair','its_bounded_lt100','its_bounded_ge100','its_both_unbounded']
        w = csv.DictWriter(out, fieldnames=fields, delimiter='\t',lineterminator='\n'); w.writeheader()
        for row in csv.DictReader(handle, delimiter='\t'):
            f, r = row['forward'].upper(), row['reverse'].upper()
            rc = lambda s: s.translate(str.maketrans('ACGT','TGCA'))[::-1]
            mates = [Path(row[k]) for k in ('r1','r2')]
            if paths: mates = [paths[x.name] for x in mates]
            c = Counter()
            for x,y in zip_longest(*(reads(m) for m in mates)):
                if x is None or y is None or x[0]!=y[0]: raise ValueError(f'Mate mismatch: {row["sample"]}')
                a,b=x[1],y[1]; c['raw_pairs']+=1
                i,j=a.find(f,0,36),b.find(r,0,36)
                u,v=bool(F16.search(a[:36])),bool(R16.search(b[:36]))
                ab=i>=0 and j>=0; uv=u and v
                c['its_both']+=ab; c['its_forward_only']+=(i>=0 and j<0); c['its_reverse_only']+=(i<0 and j>=0)
                c['sixteenS_both']+=uv; c['sixteenS_forward_only']+=(u and not v); c['sixteenS_reverse_only']+=(v and not u)
                c['both_marker_pairs']+=(ab and uv); c['neither_complete_pair']+=not(ab or uv)
                if ab:
                    aa,bb=a[i+len(f):],b[j+len(r):]
                    lengths=[k for k in (aa.find(rc(r)),bb.find(rc(f))) if k>=0]
                    if not lengths: c['its_both_unbounded']+=1
                    elif max(lengths)<100: c['its_bounded_lt100']+=1
                    else: c['its_bounded_ge100']+=1
            assert c['raw_pairs']==c['its_both']+c['sixteenS_both']-c['both_marker_pairs']+c['neither_complete_pair']
            assert c['its_both']==sum(c[k] for k in ('its_bounded_lt100','its_bounded_ge100','its_both_unbounded'))
            w.writerow(dict(sample=row['sample'],**{k:c[k] for k in fields[1:]}))
if __name__=='__main__': main()
