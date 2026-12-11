import html, collections, statistics, csv, pathlib, shutil
E=lambda x:html.escape(str(x),quote=True)
def stats(d):
 n=sum(d.values());
 if not n:return 'No measured lengths available.'
 def q(p):
  a=0
  for k,v in sorted(d.items()):
   a+=v
   if a>=max(1,p*n):return k
 return f'{n:,} observations · median {q(.5)} bp · middle 50% {q(.25)}–{q(.75)} bp · range {min(d)}–{max(d)} bp.'
def export(out,roots,samples,counts,det,meta,taxa,supported,state):
 dest=out.parent/(out.stem+'_tables');dest.mkdir(exist_ok=False)
 def write(name,rows):
  rows=list(rows)
  if not rows:return
  fields=list(dict.fromkeys(k for r in rows for k in r))
  with (dest/name).open('w',newline='') as f:
   w=csv.DictWriter(f,fields,delimiter='\t');w.writeheader();w.writerows(rows)
 write('01_sample_summary.tsv',({'Sample ID':s,'Sample name':meta.get(s,{}).get('alias') or s,'Recorded role':samples[s]['role'],'Result':state(s),'Original DNA fragments':samples[s]['input_pairs'],'Target DNA fragments':sum(counts[s][t] for t in taxa),'Candidate groups':'; '.join(supported(s)), 'Number of candidate groups':len(supported(s)), 'Target DNA percent':round(100*sum(counts[s][t] for t in taxa)/max(1,int(samples[s]['input_pairs'])),2), 'Most frequent target group':max((t for t in taxa if counts[s][t]),key=lambda t:counts[s][t],default='None')} for s in sorted(samples)))
 write('02_parasite_evidence.tsv',({'Sample ID':s,'Parasite group':r['taxon'],'DNA fragments':r['fragments'],'Evidence status':{'candidate_review':'Candidate: review controls','candidate_uncontrolled':'Candidate: no labelled negative control','trace_review':'Trace: review needed','negative_control_signal_review':'Review: signal in negative control','insufficient_data':'Very little input data','no_target_candidate_not_confirmed_negative':'No target evidence; infection not ruled out'}.get(r['status'],r['status']), 'Original status code':r['status']} for s in sorted(det) for r in det[s]))
 write('03_sample_descriptions.tsv',({'Sample ID':s,**{k:v for k,v in meta.get(s,{}).items() if not k.startswith(('ENA_','BioSample_')) or k in ('BioSample_organism','BioSample_host','BioSample_collection_date','BioSample_geo_loc_name','BioSample_isolation_source')}} for s in sorted(samples)))
 write('05_full_metadata.tsv',({'Sample ID':s,**meta.get(s,{})} for s in sorted(samples)))
 write('04_fragment_counts.tsv',({'Sample ID':s,'DNA classification':t,'Fragments':n} for s in sorted(counts) for t,n in sorted(counts[s].items())))
 (dest/'READ_ME.txt').write_text('Start with 01_sample_summary.tsv. Open TSV files in a spreadsheet program using tab separators. One row in the summary is one sequencing library, not necessarily one animal. Candidate evidence is not confirmed infection. Fragment counts are not parasite abundance. Original analytical tables and sequences remain unchanged. The HTML links to them.\n01: one row per library; target percentage uses all original fragments.\n02: one row per evidence group; original status codes retained.\n03: sample descriptions without bulk database provenance.\n04: counts for all classifications, including rejected short fragments.\n05: complete metadata as supplied, including technical provenance.\nUnknown roles are not verified controls. Candidate calls are provisional; no target evidence does not exclude infection.\n')
 return dest
