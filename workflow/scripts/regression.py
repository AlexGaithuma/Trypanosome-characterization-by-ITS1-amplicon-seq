import csv,sys,subprocess,re
from pathlib import Path
from competitive import FIELDS,parse,call
from analyse import fasta
pub,ref,tax,out=map(Path,sys.argv[1:]); meta={r['accession']:r['taxon'] for r in csv.DictReader(tax.open(),delimiter='\t')}
headers={l[1:].split()[0]:l[1:].strip() for l in pub.open() if l.startswith('>')}
assert len(headers)==427
assert not set(headers)&set(meta)
refseq={s for _,s in fasta(ref)}
hit=out/'publication_hits.tmp.tsv'
subprocess.run(['blastn','-query',str(pub),'-subject',str(ref),'-task','blastn','-dust','no','-evalue','1e-10','-max_target_seqs',str(max(500,len(meta))),'-max_hsps','1','-outfmt','6 '+FIELDS,'-out',str(hit)],check=True)
h=parse(hit); seqs=dict(fasta(pub)); rows=[]
for q,header in headers.items():
    expected=re.search(r'Trypanosoma \w+',header).group(); expected='Trypanozoon' if expected in ('Trypanosoma brucei','Trypanosoma evansi') else expected
    rows.append((q,expected,call(h[q],meta),seqs[q] in refseq))
with (out/'publication_regression.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['accession','expected','candidate','exact_reference_sequence']);w.writerows(rows)
hit.unlink()
print('Publication concordance:',sum(a==b for _,a,b,_ in rows),'/',len(rows),'(development regression only)')
