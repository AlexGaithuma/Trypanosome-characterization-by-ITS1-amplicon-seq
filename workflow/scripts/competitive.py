"""Reference-aware candidate calls; thresholds are provisional, not clinical cutoffs."""
from collections import defaultdict
FIELDS='qseqid sseqid pident length qlen slen qstart qend sstart send qcovhsp bitscore evalue'
def parse(path,min_cov=90):
    hits=defaultdict(list)
    for line in open(path):
        q,r,p,l,ql,sl,qs,qe,ss,se,c,b,e=line.split()
        p,c,b=float(p),float(c),float(b); ss,se,sl=int(ss),int(se),int(sl)
        sc=100*(abs(se-ss)+1)/sl
        # Allow a nearly complete shorter reference, but never a tiny conserved match.
        if int(l)>=100 and (c>=min_cov or (sc>=95 and c>=80)):
            hits[q].append((r,b,ss,se,p,c,sc))
    return hits
def near(h,fraction=.95):
    if not h:return []
    cutoff=fraction*max(y[1] for y in h)
    return [x for x in h if x[1]>=cutoff]
def call(h,meta,min_id=90,fraction=.95):
    n=near(h,fraction)
    if not n:return 'Unresolved'
    taxa={meta[x[0]] for x in n}
    if len(taxa)!=1:return 'Ambiguous'
    if max(x[4] for x in n)<min_id:return 'Unresolved'
    return next(iter(taxa))
def pair(h1,h2,meta):
    a,b=call(h1,meta),call(h2,meta); n1,n2=near(h1),near(h2)
    if not n1 or not n2:return a,b,a if n1 else b,'R1_only' if n1 else 'R2_only' if n2 else 'no_hit'
    if a not in ('Ambiguous','Unresolved') and b not in ('Ambiguous','Unresolved') and a!=b:return a,b,'Discordant','discordant'
    # Compare compatible reference placements before applying the joint score window.
    # A partial reference can win one mate but cannot explain the entire fragment.
    m1=max(x[1] for x in h1); m2=max(x[1] for x in h2)
    joint=[(meta[x[0]],x[1]+y[1]) for x in h1 for y in h2
           if x[0]==y[0] and x[2]<x[3] and y[2]>y[3] and x[2]<y[2]
           and x[3]<=y[2] and y[3]>=x[2] and min(x[4],y[4])>=90
           and x[1]>=.85*m1 and y[1]>=.85*m2]
    if joint:
        best=max(score for _,score in joint)
        t={tax for tax,score in joint if score>=.95*best}
        if len(t)==1:
            tax=next(iter(t))
            if all(c in ('Ambiguous','Unresolved',tax) for c in (a,b)):
                return a,b,tax,'paired'
    return a,b,'Ambiguous','ambiguous'
