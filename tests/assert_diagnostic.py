import csv,sys
from pathlib import Path
from collections import Counter
p=Path(sys.argv[1]); c=Counter()
for r in csv.DictReader((p/'fragment_evidence_sensitive/taxon_evidence.tsv').open(),delimiter='\t'):
    c[r['sample'],r['taxon']]+=int(r['fragments'])
target=lambda t:t.startswith('Trypanosoma ') or t=='Trypanozoon'
assert not any(n for (s,t),n in c.items() if s=='negative' and target(t)),c
expected={'Trypanosoma congolense','Trypanosoma vivax','Trypanosoma godfreyi','Trypanozoon'}
assert {t for (s,t),n in c.items() if s=='mock' and n and target(t)}==expected,c
assert all(c['mock',t]>=90 and c['mock',t]<=100 for t in expected),c
print('PASS: diagnostic simulated control, four taxa, >=90/100 per taxon, no decoy target calls')
