#!/usr/bin/env python3
"""Validated candidate rescue policy, derived from the Kafue pilot."""
import argparse,csv,gzip,hashlib,itertools,shutil,subprocess,sys
from functools import lru_cache
from collections import Counter,defaultdict
from pathlib import Path
from dataclasses import dataclass

PRIMERS=('CGAAAGTTCACCGATATTGC','AGGAAGCCAAGTCATCCATC')
FIELDS='qseqid sseqid pident length qlen slen qstart qend sstart send bitscore evalue'
UNKNOWN={'Unresolved','Ambiguous','Rejected_short'}
rc=lambda s:s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def target(t):return t=='Trypanozoon' or t.startswith('Trypanosoma ')
def table(p):
    with p.open() as f:yield from csv.DictReader(f,delimiter='\t')
def write(p,header,rows):
    with p.open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(header);w.writerows(rows)
def fasta(p):
    with p.open() as f:
        for chunk in f.read().split('>')[1:]:
            h,*s=chunk.splitlines();yield h.split()[0],''.join(s).upper()
def writefa(p,items):
    with p.open('w') as f:
        for k,s in items:f.write(f'>{k}\n{s}\n')
def md5(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'md5').hexdigest()
def reads(p):
    with (gzip.open(p,'rt') if str(p).endswith('.gz') else p.open()) as f:
        while (h:=f.readline()):
            s,plus,q=[f.readline().strip() for _ in range(3)]
            if not h.startswith('@') or not plus.startswith('+') or len(s)!=len(q) or not s:raise ValueError(p)
            yield h.split()[0].removesuffix('/1').removesuffix('/2'),s.upper(),q

def matches(s,p):return len(s)==len(p) and sum(a!=b for a,b in zip(s,p))<=2

def trim(s,q,i,primers=PRIMERS,spacer=2):
    p=primers[i]; k=spacer+len(p)
    if not matches(s[spacer:k],p):return '',None,False
    s,q=s[k:],q[k:]; tail=rc(primers[1-i]); end=s.find(tail)
    if end<0:
        # Two substitutions permitted in trailing primer; no indels. Full motif only.
        end=next((j for j in range(len(s)-len(tail)+1) if matches(s[j:j+len(tail)],tail)),-1)
    bounded=end if end>=0 else None
    if bounded is not None:s,q=s[:bounded],q[:bounded]
    ee=0.;n=0;limit=5 if i==0 else 2
    for b,c in zip(s,q):
        ee+=10**(-(ord(c)-33)/10)
        if b not in 'ACGT' or ee>limit:break
        n+=1
    return s[:n] if n>=100 else '',bounded,True

@dataclass(frozen=True)
class Hit:
    ref:str; identity:float; length:int; qlen:int; slen:int; qs:int; qe:int; ss:int; se:int; score:float; e:float
    @property
    def qc(self):return 100*(self.qe-self.qs+1)/self.qlen
    @property
    def sc(self):return 100*(abs(self.se-self.ss)+1)/self.slen
    def oriented(self,i):return self.ss<self.se if i==0 else self.ss>self.se

def load_hits(p):
    d=defaultdict(list)
    with p.open() as f:
        for line in f:
            q,r,pi,l,ql,sl,qs,qe,ss,se,bs,e=line.split(); h=Hit(r,float(pi),*map(int,(l,ql,sl,qs,qe,ss,se)),float(bs),float(e));d[q].append(h)
    return d

def conflict(h,allhits,meta):
    t=meta[h.ref]['taxon']
    for x in allhits:
        if meta[x.ref]['taxon']==t or x.e>1e-10:continue
        ov=max(0,min(h.qe,x.qe)-max(h.qs,x.qs)+1)
        # Competing same-region hit OR a credible conflicting segment (possible chimera).
        if (ov>=.8*(h.qe-h.qs+1) and x.score>=.95*h.score) or (x.length>=100 and x.identity>=95 and x.score>=.7*h.score):return True
    return False

def rescue(hits,meta):
    """Return candidate taxon, evidence mode, support IDs. Never assert infection."""
    h1,h2=hits; support=[]
    for i,hs in enumerate(hits):
        for h in hs:
            if not target(meta[h.ref]['taxon']) or not h.oriented(i) or h.e>1e-10:continue
            if meta[h.ref]['region'] != 'partial_5prime':continue
            if h.length<120 or h.identity<98 or h.sc<95 or h.qc<60 or conflict(h,hs,meta):continue
            t=meta[h.ref]['taxon'];other=hits[1-i]
            # A credible competing mate vetoes rescue; no support required from missing/weak mate.
            if any(meta[x.ref]['taxon']!=t and x.length>=100 and x.identity>=90 and x.qc>=80 and x.e<=1e-10 and x.score>=.95*max(z.score for z in other) for x in other):continue
            support.append((t,h.score,h.ref))
    joint=[]
    byref=defaultdict(list)
    for y in h2:
        if y.e<=1e-10 and y.oriented(1) and y.identity>=85 and y.length>=150 and y.qc>=90:byref[y.ref].append(y)
    for x in h1:
        if x.e>1e-10 or not x.oriented(0) or x.identity<85 or x.length<150 or x.qc<90:continue
        for y in byref[x.ref]:
            if meta[x.ref]['region'] not in ('AITS_flanks','alternate_forward_flank'):continue
            if not (x.ss<=y.se and x.se<=y.ss and x.ss<y.ss):continue
            covered=(x.se-x.ss+1)+(y.ss-y.se+1)-max(0,x.se-y.se+1)
            if covered<250:continue
            joint.append((meta[x.ref]['taxon'],x.score+y.score,x.ref,x,y))
    if joint:
        best=max(j[1] for j in joint);near=[j for j in joint if j[1]>=.95*best];taxa={j[0] for j in near}
        if len(taxa)==1 and target(next(iter(taxa))):
            for t,score,r,x,y in sorted(near,key=lambda j:(-j[1],j[2])):
                if not conflict(x,h1,meta) and not conflict(y,h2,meta):
                    if not support or {a[0] for a in support}=={t}:return t,'joint_divergent_candidate',r
                    return 'Unresolved','conflicting_rescue',''
    if joint and len({j[0] for j in joint if j[1]>=.95*max(k[1] for k in joint)})!=1:
        return 'Unresolved','competing_joint_hits',''
    if support and len({a[0] for a in support})==1:
        t,_,r=max(support,key=lambda a:(a[1],a[2]));return t,'partial_reference_candidate',r
    return 'Unresolved','no_rescue',''

def panel(repo):
    ref=repo/'references/its1.fasta'; tax=repo/'references/taxonomy.tsv'
    refs=dict(fasta(ref));meta={r['accession']:r for r in table(tax)}
    if not refs or set(refs)!=set(meta):raise ValueError('Reference/taxonomy mismatch')
    banned={f'MK{i}' for i in range(131764,132191)}
    if any(k.split('.')[0] in banned for k in refs):raise ValueError('Published benchmark ASVs forbidden in production reference')
    expected=['bd393e36199be485f4419329fad4ef63ffd12da821aad8231f6a2689a900d6fa','f045155f96b33409d532fe6f7baf52d01f91d9552433519b3bfcaba1ff79845f']
    if [hashlib.sha256(p.read_bytes()).hexdigest() for p in (ref,tax)]!=expected:
        raise ValueError('Reference checksums differ from the frozen 205-record pilot panel; stop without modifying references')
    return ref,tax,meta

def search(query,ref,out,threads):
    # No truncation of competing subjects; retain multiple HSPs for conflicting-region checks.
    n=sum(1 for _ in fasta(ref));db=out.with_suffix('.db')
    subprocess.run(['makeblastdb','-in',str(ref),'-dbtype','nucl','-parse_seqids','-out',str(db)],check=True,stdout=subprocess.DEVNULL)
    subprocess.run(['blastn','-task','blastn','-query',str(query),'-db',str(db),'-dust','no','-evalue','1e-10','-max_target_seqs',str(n),'-max_hsps','3','-num_threads',str(threads),'-outfmt','6 '+FIELDS.replace('sseqid','saccver'),'-out',str(out)],check=True)

def selftest():
    m={'v':{'taxon':'Trypanosoma vivax','region':'partial_5prime'},'c':{'taxon':'Trypanosoma congolense','region':'AITS_flanks'},'d':{'taxon':'Bodo caudatus','region':'AITS_flanks'}}
    v=Hit('v',98.46,130,192,130,63,192,1,130,240,1e-50)
    x=Hit('c',87.59,279,279,650,1,279,1,283,300,1e-50);y=Hit('c',88.32,205,205,650,1,205,650,441,200,1e-40)
    d=Hit('d',98,130,192,130,63,192,1,130,239,1e-50)
    assert rescue(([v],[]),m)[1]=='partial_reference_candidate';assert rescue(([v,d],[]),m)[0]=='Unresolved'
    assert rescue(([x],[y]),m)[1]=='joint_divergent_candidate';assert rescue(([x],[]),m)[0]=='Unresolved'
    assert rescue(([x],[Hit('c',88,205,205,650,1,205,441,650,200,1e-40)]),m)[0]=='Unresolved'
    s='AA'+PRIMERS[0]+'A'*150+rc(PRIMERS[1]);q='I'*len(s);assert trim(s,q,0)[0]=='A'*150
    p=list(s);p[3]='T' if p[3]!='T' else 'C';assert trim(''.join(p),q,0)[0]=='A'*150
    assert rescue(([v],[Hit('d',99,150,150,150,1,150,150,1,300,1e-40)]),m)[0]=='Unresolved'
    assert rescue(([x,Hit('d',88,279,279,650,1,279,1,283,299,1e-50)],[y]),m)[0]=='Unresolved'
    assert not trim('AA'+'C'*20+'A'*150,'I'*172,0)[2]
    assert not trim('AA'+PRIMERS[0]+'TCTTCC'+rc(PRIMERS[1]),'I'*48,0)[0]
    print('PASS: rescue policy and primer-gate checks')

