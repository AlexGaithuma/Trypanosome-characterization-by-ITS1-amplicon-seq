"""Stable TSV helpers and sample sheet columns."""
import csv, hashlib, re
from pathlib import Path
import sys

FIELDS=['sample','r1','r2','forward','reverse','spacer','role']
R='AGGAAGCCAAGTCATCCATC'
def read(p):
    with p.open(newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))
def save(p,fields,rows):
    import io
    buf=io.StringIO(newline='')
    w=csv.DictWriter(buf,fieldnames=fields,delimiter='\t',lineterminator='\n')
    w.writeheader();w.writerows(rows)
    s=buf.getvalue()
    if not p.exists() or p.read_text()!=s:
        tmp=p.with_suffix('.tmp');tmp.write_text(s);tmp.replace(p)
