#!/usr/bin/env python3
import argparse,csv,html,collections as c, pathlib as p, os, statistics, json
from urllib.parse import quote
from enhance import stats, export
P=['#0072B2','#E69F00','#009E73','#CC79A7','#56B4E9','#D55E00','#F0E442','#332288']
e=lambda x:html.escape(str(x),quote=True)
fmt=lambda n:f'{n:,}'
def read(path,required=()):
 if not path.is_file(): raise ValueError(f'Missing {path}')
 with path.open(newline='') as f:
  r=csv.DictReader(f,delimiter='\t'); fields=r.fieldnames or []
  if not set(required)<=set(fields): raise ValueError(f'Wrong columns in {path}: {fields}')
  return list(r)
def optional(path,required=()):return read(path,required) if path.is_file() else []
def num(x):
 n=int(x)
 if n<0:raise ValueError('Negative count')
 return n
def target(t):return t.startswith('Trypanosoma ') or t=='Trypanozoon'
def table(rows,fields=None):
 if not rows:return '<p class="note">Not available.</p>'
 fields=fields or list(rows[0]);return '<div class="scroll"><table><thead><tr>'+''.join(f'<th>{e(k)}</th>' for k in fields)+'</tr></thead><tbody>'+''.join('<tr>'+''.join(f'<td>{e(r.get(k,""))}</td>' for k in fields)+'</tr>' for r in rows)+'</tbody></table></div>'
def bars(title,values,color='#0072B2',unit='fragments'):
 values=list(values); m=max([v for _,v in values]+[1]);return '<figure><h3>'+e(title)+'</h3><p class="small">'+e(unit)+'</p>'+(''.join(f'<div class="barrow"><span>{e(k)}</span><div class="track"><div style="width:{100*v/m:.5f}%;background:{color}"></div></div><b>{fmt(v)}</b></div>' for k,v in values) or '<p>No values available.</p>')+'</figure>'
def stack(title,rows,colors,percent=False):
 rows=list(rows); maxn=max([sum(v.values()) for _,v in rows]+[1]); legend=''.join(f'<span><i style="background:{col}"></i>{e(t)}</span>' for t,col in colors.items());out=[]
 for label,counts in rows:
  total=sum(counts.values()); den=(total or 1) if percent else maxn
  seg=''.join(f'<span title="{e(t)}: {fmt(n)}" style="width:{100*n/den:.6f}%;background:{colors[t]}"></span>' for t,n in counts.items() if n and t in colors)
  out.append(f'<div class="barrow"><span>{e(label)}</span><div class="track stack">{seg}</div><b>{fmt(total)}</b></div>')
 return f'<figure><h3>{e(title)}</h3><div class="legend">{legend}</div>'+''.join(out)+'</figure>'
def hist(title,counts,unit):
 if not counts:return '<figure><h3>'+e(title)+'</h3><p>Not available.</p></figure>'
 lo=min(counts);hi=max(counts);step=max(1,(hi-lo+30)//30);bins=c.Counter()
 for k,v in counts.items():bins[lo+(k-lo)//step*step]+=v
 return bars(title,[(f'{k}–{k+step-1}' if step>1 else str(k),bins[k]) for k in range(lo,hi+1,step)],'#009E73',unit)
def section(id,title,body):return f'<section id="{id}"><h2>{e(title)}</h2>{body}</section>'
def details(title,body):return f'<details><summary>{e(title)}</summary>{body}</details>'
def main():
 a=argparse.ArgumentParser();a.add_argument('--input',nargs='+',required=True,type=p.Path);a.add_argument('--metadata',type=p.Path);a.add_argument('--group',action='append',default=[]);a.add_argument('--output',required=True,type=p.Path);args=a.parse_args()
 roots=[]
 for x in args.input:
  if (x/'qc.tsv').is_file():roots.append(x)
  else:roots.extend(sorted(y for y in x.glob('results_*') if (y/'qc.tsv').is_file()))
 if not roots and len(args.input)==1:
  # Only the accepted stable implementation; never combine historical releases.
  accepted=[x for x in (args.input[0]/'ITS1_v3.0.0',args.input[0]/'ITS1_v3.0.0-rc7') if any((y/'qc.tsv').is_file() for y in x.glob('results_*'))]
  if len(accepted)>1:raise ValueError('Multiple accepted result trees; specify --input explicitly')
  if accepted:
   args.input=accepted;roots=sorted(y for y in accepted[0].glob('results_*') if (y/'qc.tsv').is_file())
 if not roots:raise ValueError('No completed result folders found; specify the directory containing results_* folders')
 print('Using result folders:', ', '.join(str(x.resolve()) for x in roots))
 if len(set(x.resolve() for x in roots))!=len(roots):raise ValueError('Repeated result folder')
 samples={};counts={};modes={};det={};variants={};lengths={};inserts={};audits=[];files=[];rescue_summary=[]
 for root in roots:
  qc=read(root/'qc.tsv',['sample','role','input_pairs','fastp_merged','fastp_unmerged_pairs','fastp_forward_orphans','fastp_reverse_orphans','fastp_discarded_pairs','total_assigned']); local={r['sample'] for r in qc}
  if len(local)!=len(qc) or local&samples.keys():raise ValueError('Duplicate sample IDs; report assays separately or use unique IDs')
  for r in qc:
   s=r['sample'];samples[s]=dict(r,assay=root.name);counts[s]=c.Counter();modes[s]=c.Counter();det[s]=[];variants[s]=[];lengths[s]=c.Counter();inserts[s]=c.Counter()
  sensitive=root/'fragment_evidence_sensitive'
  is_sensitive=(sensitive/'taxon_evidence.tsv').is_file()
  evidence=sensitive/'taxon_evidence.tsv' if is_sensitive else root/'fragment_evidence_refined/taxon_evidence.tsv'
  if is_sensitive:
   rescue_summary.extend(read(sensitive/'summary.tsv',['sample','raw_pairs','baseline_target','partial_rescue','joint_rescue','refined_target']))
   files.extend(sensitive/x for x in ['summary.tsv','comparison.tsv','rescued_fragments.tsv','fragment_calls.tsv','reference_provenance.tsv'])
  for r in read(evidence,['sample','taxon','mode','fragments']):
   s=r['sample'];assert s in local; n=num(r['fragments']);counts[s][r['taxon']]+=n;modes[s][r['mode']]+=n
  raw=c.Counter();short=c.Counter()
  for r in read(root/'fragment_evidence/preparation.tsv',['sample','metric','count']):
   if r['metric']=='raw':raw[r['sample']]+=num(r['count'])
   if r['metric']=='short' and not is_sensitive:short[r['sample']]+=num(r['count'])
  for s in local:
   n=num(samples[s]['input_pairs']);assert raw[s]==n and sum(counts[s].values())+short[s]==n,(s,'fragment accounting');counts[s]['Rejected_short']+=short[s]
   assert sum(num(samples[s][k]) for k in ['fastp_merged','fastp_unmerged_pairs','fastp_forward_orphans','fastp_reverse_orphans','fastp_discarded_pairs'])==n,(s,'fastp accounting')
  for r in read(root/'sample_detection.tsv',['sample','role','raw_pairs','taxon','fragments','status']):
   s=r['sample'];assert s in local and num(r['raw_pairs'])==num(samples[s]['input_pairs']) and r['role']==samples[s]['role'];assert num(r['fragments'])==counts[s][r['taxon']];det[s].append(r)
  for s in local:
   assert det[s] and {r['taxon'] for r in det[s] if target(r['taxon'])}=={t for t,n in counts[s].items() if target(t) and n},(s,'detection mismatch')
  for r in read(root/'variants.tsv',['sample','variant','length','taxon','branch','assignment','assigned_fragments']):assert r['sample'] in local;variants[r['sample']].append(r)
  for r in optional(root/'fragment_evidence/primer_bounded_lengths.tsv',['sample','mate','insert_bp','count']):lengths[r['sample']][num(r['insert_bp'])]+=num(r['count'])
  for s in local:
   for r in optional(root/'samples'/s/'insert_size.tsv',['length_bin','count']):inserts[s][num(r['length_bin'])]+=num(r['count'])
  audits.extend(dict(r,assay=root.name) for r in optional(root/'lulu_comparison.tsv',['taxon','branch','length','before','after']))
  files.extend(x for x in [root/'qc.tsv',root/'variants.tsv',root/'variants.fasta',root/'curated_asvs.fasta',root/'curated_asv_counts.tsv',root/'sample_detection.tsv',evidence,root/'fragment_evidence/primer_bounded_lengths.tsv',root/'lulu_comparison.tsv'] if x.is_file())
 meta={};mp=args.metadata
 if not mp and len(args.input)==1:
  q=args.input[0]/'available_study_results/sample_metadata.tsv';mp=q if q.is_file() else None
 if mp:
  for r in read(mp,['sample']):
   s=r['sample'];assert s not in meta,'Duplicate metadata ID';meta[s]=r
 groups=args.group or [k for k in ['cohort','host','BioSample_organism','country','fly_sex','sex','treatment','location','collection_period','collection_date','tissue','group','sampling_method'] if any(k in r for r in meta.values())]
 for g in groups:
  if not any(g in r for r in meta.values()):raise ValueError('Unknown metadata column '+g)
 taxa=sorted({t for v in counts.values() for t,n in v.items() if target(t) and n});colors={t:P[i%len(P)] for i,t in enumerate(taxa)};allcolors={**colors,**{t:'#BDBDBD' for t in sorted({t for v in counts.values() for t,n in v.items() if not target(t) and n})}}
 ss=sorted(samples);study=[s for s in ss if samples[s]['role']=='sample'];unknown=[s for s in ss if samples[s]['role']=='unknown'];controls=[s for s in ss if samples[s]['role'] in ('positive','negative','mock')];other=[s for s in ss if s not in study+unknown+controls];total=c.Counter();[total.update(counts[s]) for s in ss];targetcounts=lambda s:c.Counter({t:counts[s][t] for t in taxa if counts[s][t]});supported=lambda s:[r['taxon'] for r in det[s] if r['status'] in ('candidate_review','candidate_uncontrolled') and target(r['taxon'])];trace=lambda s:[r['taxon'] for r in det[s] if r['status']=='trace_review'];
 raw=sum(num(r['input_pairs']) for r in samples.values());t=sum(total[k] for k in taxa)
 study=study+unknown # descriptive non-control libraries; unknown roles remain explicit
 def card(label,n):return f'<div class="metric"><b>{e(n)}</b><span>{e(label)}</span></div>'
 def fig(title,content,note=''):return f'<figure><h3>{e(title)}</h3>{content}<figcaption>{e(note)}</figcaption></figure>'
 def svg(content,w=640,h=260):return f'<svg role="img" width="{w}" height="{h}" viewBox="0 0 {w} {h}" xmlns="http://www.w3.org/2000/svg">{content}</svg>'
 def txt(x,y,t,anchor='middle'):return f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="12" fill="#162d42">{e(t)}</text>'
 def legend(d):return '<div class="legend">'+''.join(f'<span><i style="background:{col}"></i>{e(k)}</span>' for k,col in d.items())+'</div>'
 def donut(title,d,cols,note):
  n=sum(d.values()); offset=0; a=''; circumference=2*3.141592653589793*65
  for k,v in d.items():
   if not v:continue
   z=v/n*circumference;a+=f'<circle cx="110" cy="100" r="65" fill="none" stroke="{cols.get(k,"#BDBDBD")}" stroke-width="30" stroke-dasharray="{z} {circumference-z}" stroke-dashoffset="{-offset}" transform="rotate(-90 110 100)"><title>{e(k)}: {v:,}</title></circle>';offset+=z
  return fig(title,svg(a+txt(110,104,fmt(n)),220,200)+table([{'Group':k,'Count':fmt(v),'Share':f'{100*v/n:.1f}%' if n else '—'} for k,v in d.items()])+legend(cols),note)
 def vertical(title,vals,note='',col='#0072B2'):
  vals=list(vals)
  if not vals:return fig(title,'<p>No measurements available.</p>',note)
  w=max(640,60+len(vals)*max(55,max(len(str(k)) for k,v in vals)*7));m=max([v for k,v in vals]+[1]);a=''
  for j in range(5):
   y=190-j*40;a+=f'<path d="M48 {y} H{w-10}" stroke="#dce5ee"/>'+txt(43,y+4,f'{m*j/4:,.0f}','end')
  step=(w-65)/len(vals)
  for i,(k,v) in enumerate(vals):
   x=52+i*step;h=160*v/m;bar_color=next((colors[t] for t in taxa if k==t.replace('Trypanosoma ','T. ')),col);a+=f'<rect x="{x}" y="{190-h}" width="{step*.75}" height="{h}" fill="{bar_color}"><title>{e(k)}: {v:,}</title></rect>'+txt(x+step*.375,205,str(k))
  return fig(title,'<div class="wide">'+svg(a,w,225)+'</div>',note)
 def histogram(title,d,note):
  if not d:return fig(title,'<p>No measurements available.</p>',note)
  zero=d.get(0,0);d=c.Counter({k:v for k,v in d.items() if k>0 and v});note+=f' Zero-coded observations excluded: {zero:,} (meaning not established). '+stats(d)
  if not d:return fig(title,'<p>'+e(note)+'</p>')
  lo=min(d);hi=max(d);step=max(1,(hi-lo+24)//24);b=c.Counter()
  for k,v in d.items():b[lo+(k-lo)//step*step]+=v
  return vertical(title,[(k,b[k]) for k in range(lo,hi+1,step)],note+f' Bin width: {step}.','#009E73')
 def heat(ids):
  if not taxa or not ids:return '<p>No target evidence available.</p>'
  w=max(640,160+len(ids)*9);a=''
  for j,taxon in enumerate(taxa):
   a+=txt(155,24+j*25,taxon,'end')
   for i,s in enumerate(ids):
    v=counts[s][taxon]; st='candidate' if taxon in supported(s) else 'other evidence' if v else 'none';col=colors[taxon] if st=='candidate' else '#BDBDBD' if v else '#f0f4f8';a+=f'<rect x="{160+i*9}" y="{10+j*25}" width="8" height="22" fill="{col}"><title>{e(s)} · {e(taxon)} · {v} · {st}</title></rect>'
  return fig('DNA evidence across samples','<div class="wide">'+svg(a,w,25*len(taxa)+15)+'</div>'+legend({'Candidate':'#0072B2','Other evidence':'#BDBDBD','None':'#f0f4f8'}),'Each column is a library. Hover for its name and count. Candidate cells use the taxon color.')
 def composition(ids):
  w=max(640,60+len(ids)*10);a=''
  for j in range(5):a+=txt(40,204-j*45,f'{25*j}%','end')+f'<path d="M45 {200-j*45} H{w-5}" stroke="#dce5ee"/>'
  for i,s in enumerate(ids):
   n=sum(targetcounts(s).values());y=200
   for t in taxa:
    v=counts[s][t];h=180*v/n if n else 0;y-=h
    if h:a+=f'<rect x="{48+i*10}" y="{y}" width="9" height="{h}" fill="{colors[t]}"><title>{e(s)}: {e(t)} {v:,}</title></rect>'
  return fig('Target DNA mix in each library','<div class="wide">'+svg(a,w,220)+'</div>'+legend(colors),'Each column totals 100% of target-labelled fragments. Empty columns have no target evidence.')
 def scatter(ids):
  import math
  m=max([math.log10(1+num(samples[s]['input_pairs'])) for s in ids]+[1]);a=''
  for j in range(5):a+=txt(45,204-j*45,f'{j*25}%','end')+f'<path d="M50 {200-j*45} H620" stroke="#dce5ee"/>'
  for j in range(int(m)+1):a+=txt(50+j/m*560,220,f'{10**j-1:,}')
  for s in ids:
   n=num(samples[s]['input_pairs']);v=sum(targetcounts(s).values());x=50+560*math.log10(1+n)/m;y=200-180*v/max(n,1);a+=f'<circle cx="{x}" cy="{y}" r="4" fill="#0072B2" opacity=".65"><title>{e(s)}: {n:,} input; {v:,} target</title></circle>'
  return fig('DNA amount and target recovery',svg(a+txt(330,245,'Original fragments (log scale)'),640,260),'Each dot is a library. Height shows the percentage of original fragments labelled as target.')
 def label(s):return meta.get(s,{}).get('alias') or s
 def state(s):
  if supported(s):return 'Candidate DNA evidence'
  if targetcounts(s):return 'Trace or review evidence'
  if num(samples[s]['input_pairs'])<10:return 'Very little input data'
  return 'No target DNA evidence'
 states=['Candidate DNA evidence','Trace or review evidence','Very little input data','No target DNA evidence'];sc=dict(zip(states,['#0072B2','#E69F00','#CC79A7','#BDBDBD']))
 qkeys=['fastp_merged','fastp_unmerged_pairs','fastp_forward_orphans','fastp_reverse_orphans','fastp_discarded_pairs'];qcolors=dict(zip(['Joined pairs','Separate pairs','Forward only','Reverse only','Discarded'],['#0072B2','#E69F00','#009E73','#CC79A7','#BDBDBD']));qrows={s:dict(zip(qcolors,[num(samples[s][k]) for k in qkeys])) for s in ss}
 body=section('start','Start here: what is this test?', '<p>Trypanosomes are single-celled parasites. Some cause disease in people or animals. ITS1 is a region of their DNA that can help tell parasite groups apart. PCR makes copies of this region; sequencing reads its letters.</p><p><b>Read this report in three steps:</b> see the overall findings, find your sample, then open the scientific details if needed.</p><p>DNA evidence does not establish a living parasite or an infection. A sequencing library is one set of DNA reads; several libraries may come from the same animal.</p>')+section('overview','1 · What did we find?', '<div class="metrics">'+''.join(card(k,v) for k,v in [('Libraries',len(ss)),('Original DNA fragments',fmt(raw)),('Target-labelled fragments',fmt(t)),('Candidate evidence (non-control libraries)',sum(bool(supported(s)) for s in study)),('Known controls',len(controls)),('Unknown roles',len(unknown))])+'</div><p>One library is one sequencing unit, not necessarily one animal. Unknown roles are included in descriptive non-control results; they are not verified study samples or controls.</p><div class="plots">'+donut('Library results',c.Counter(state(s) for s in study),sc,'Candidate evidence is not a confirmed infection.')+donut('Target DNA groups',{k:total[k] for k in taxa},colors,'All libraries, including controls and trace evidence. DNA counts are not parasite counts.')+'</div>')
 if rescue_summary:
  body+=section('rescue','Sensitive ITS1 recovery','<p>Additional candidates from partial-reference and divergent paired-read evidence. Single-fragment signals require review; these counts are not confirmed infections or independent molecule counts. The baseline and rescued counts are separated below.</p>'+vertical('Additional candidate fragments by rescue method',[('Partial reference',sum(num(r['partial_rescue']) for r in rescue_summary)),('Joint divergent mates',sum(num(r['joint_rescue']) for r in rescue_summary))],'Additional candidate fragments, not diagnostic sensitivity.')+details('Exact per-library recovery',table(rescue_summary)))
 body+=section('taxa','2 · Which parasite groups?',vertical('Libraries with candidate evidence',[(k.replace('Trypanosoma ','T. '),sum(k in supported(s) for s in study)) for k in taxa],'Non-control and unknown-role libraries; one library may have several groups.')+heat(study)+composition(study))
 combos=c.Counter(tuple(sorted(supported(s))) for s in study); multi=sum(v for k,v in combos.items() if len(k)>1); positive=sum(v for k,v in combos.items() if k); body+=section('mixed','3 · Multiple parasite groups',f'<p><b>{multi} of {positive} libraries with candidate evidence have two or more parasite groups.</b> This is DNA evidence, not confirmed mixed infection.</p>'+vertical('Number of candidate groups per library',sorted(c.Counter(len(supported(s)) for s in study).items()),'Zero means no candidate call, not necessarily no DNA.')+table([{'Candidate groups':' + '.join(k) or 'None','Libraries':v} for k,v in combos.most_common()])+details('Controls and review',table([r for s in controls for r in det[s]]) if controls else '<p>No labelled controls were supplied. Control performance cannot be assessed.</p>'))
 body+=section('quality','4 · How much DNA was usable?', '<div class="plots">'+donut('Read processing',c.Counter({k:sum(v[k] for v in qrows.values()) for k in qcolors}),qcolors,'Separate pairs may still contain useful DNA.')+scatter(ss)+'</div>'+details('Exact quality counts',table([samples[s] for s in ss])))
 body+=section('samples','5 · Explore each sample','<p>Search by name, location or description. Open a sample to see its results.</p><input id="search" placeholder="Find a sample" aria-label="Find a sample">'+''.join(f'<details class="sample" data-search="{e((s+" "+" ".join(meta.get(s,{}).values())).lower())}"><summary>{e(label(s))} · {e(s)} · {e(state(s))}</summary><p>{e(" · ".join(meta.get(s,{}).get(k,"") for k in ["cohort","country","BioSample_organism","description"] if meta.get(s,{}).get(k)))}</p><div class="metrics">'+card('Original fragments',fmt(num(samples[s]['input_pairs'])))+card('Target fragments',fmt(sum(targetcounts(s).values())))+card('Candidate groups',len(supported(s)))+'</div><p>'+e('Candidate groups: '+(', '.join(supported(s)) or 'None')+'. Role: '+samples[s]['role'])+'</p><div class="plots">'+donut('DNA groups',targetcounts(s),colors,'Target-labelled fragments only.')+donut('Read processing',qrows[s],qcolors,'Original fragment accounting.')+histogram('DNA lengths between exact primer matches',lengths[s],'Base pairs between exact primer matches before quality filtering; includes short products and possible artifacts. Mate observations, not unique fragments.')+histogram('Observed insert sizes',c.Counter({k:v for k,v in inserts[s].items() if 0<k<512}),'Known size bins only; unknown or long fragments excluded.')+'</div>'+details('Exact evidence and review flags',table(det[s])+table([{'Evidence mode':k,'Fragments':v} for k,v in modes[s].items()]))+details('Full sample description',table([{'Field':k,'Value':v} for k,v in meta.get(s,{}).items() if v]))+details('Representative DNA sequences',table(variants[s]))+'</details>' for s in ss))
 gb='';seen=set()
 for g in groups:
  buckets=c.defaultdict(list)
  for s in study:buckets[meta.get(s,{}).get(g) or 'Unknown'].append(s)
  key=tuple(sorted(tuple(sorted(v)) for v in buckets.values()))
  if len(buckets)<2 or key in seen:continue
  seen.add(key);gb+=details('Parasite detection by '+g, ''.join(bars(t,[(f'{k} ({sum(t in supported(x) for x in v)}/{len(v)})',round(100*sum(t in supported(x) for x in v)/len(v),1)) for k,v in sorted(buckets.items())],colors[t],'Percent of libraries') for t in taxa));gb+=fig(g.replace('_',' ').title(),table([{'Group':k,'Libraries':len(v),'Candidate libraries':sum(bool(supported(s)) for s in v),'Candidate %':round(100*sum(bool(supported(s)) for s in v)/len(v),1),**{t:sum(t in supported(s) for s in v) for t in taxa}} for k,v in sorted(buckets.items())])+stack('Candidate share',[(k,{'Candidate':sum(bool(supported(s)) for s in v),'No candidate':sum(not supported(s) for s in v)}) for k,v in sorted(buckets.items())],{'Candidate':'#0072B2','No candidate':'#BDBDBD'},True),'Descriptive only; no independent-sample or causal claim.')
 body+=section('metadata','6 · Compare sample groups',gb or '<p>No distinct metadata groups available.</p>')
 lc=c.Counter();ic=c.Counter();[lc.update(v) for v in lengths.values()];[ic.update({k:n for k,n in v.items() if 0<k<512}) for v in inserts.values()];vv=[r for s in ss for r in variants[s]]
 body+=section('diversity','7 · DNA lengths and variants','<div class="plots">'+histogram('DNA lengths between exact primer matches',lc,'Base pairs; exact primer matches before quality filtering. Includes short products and possible artifacts; not taxon-specific.')+histogram('Known insert sizes',ic,'Known bins only; unknown or long fragments excluded.')+vertical('Variant records by assignment',c.Counter(r['assignment'] for r in vv).items(),'Sample–variant records, not unique organisms.')+vertical('LULU comparison',[(k,sum(num(r[k]) for r in audits)) for k in ['before','after']] if audits else [],'Eligible group counts; original fragment counts unchanged.')+'</div>'+details('Exact LULU counts',table(audits)))
 refs=[('Gaithuma et al. (2019): original ITS1 assay','10.1371/journal.pntd.0006842'),('Chen et al. (2018): fastp','10.1093/bioinformatics/bty560'),('Martin (2011): Cutadapt','10.14806/ej.17.200'),('Rognes et al. (2016): VSEARCH','10.7717/peerj.2584'),('Camacho et al. (2009): BLAST+','10.1186/1471-2105-10-421'),('Frøslev et al. (2017): LULU','10.1038/s41467-017-01312-x'),('Mölder et al. (2021): Snakemake','10.12688/f1000research.29032.2')]
 body+=section('methods','8 · How the analysis works','<div class="workflow"><b>1. DNA reads<br>Letters from the sequencer</b><b>2. Quality checks<br>Check and trim reads</b><b>3A. Find representative sequences<br>VSEARCH → BLAST+ → LULU</b><b>3B. Independent original read-pair evidence<br>Competitive BLAST+</b><b>4. Review both results<br>Counts are not added together</b></div><p>fastp checks reads. Cutadapt removes primer sequences. VSEARCH groups identical sequences, denoises and checks chimeras. BLAST+ compares DNA to reference sequences. LULU reviews compatible variants. Snakemake runs the steps.</p><p><b>Words to know:</b> A fragment is a sequenced DNA piece. A variant is a representative DNA sequence. A taxon is a named biological group. Trypanozoon is a group, not a species identification. A candidate is a provisional match; the pipeline uses 10 fragments as a review threshold, not a proven detection limit. Trace signals need review. No target evidence is not proof of no infection.</p><h3>References</h3><ul>'+''.join(f'<li><a href="https://doi.org/{d}">{e(n)}</a></li>' for n,d in refs)+'</ul><h3>Original result files</h3><ul>'+''.join(f'<li><a href="{quote(os.path.relpath(x.resolve(),args.output.resolve().parent))}">{e(x.parent.name+"/"+x.name)}</a></li>' for x in files)+'</ul>')
 css=''' .plots{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,420px),1fr));gap:16px}.wide{overflow-x:auto}.wide svg{min-width:640px;width:auto;max-width:none;height:auto}figure>svg{display:block;width:100%;height:auto;max-width:100%;max-height:280px;margin:auto}figcaption{font-size:.85rem;color:#43566a;margin-top:8px}figure{min-width:0}nav{position:sticky;top:0;background:#f0f5fa;z-index:2;padding:8px} *{box-sizing:border-box}body{margin:0;background:#f0f5fa;color:#162d42;font:16px/1.5 system-ui,sans-serif}header{background:#063b62;color:white;padding:2rem max(4%,calc((100% - 1200px)/2))}header h1{margin:0;font-size:2.5rem}main{max-width:1200px;margin:auto;padding:1rem}nav{display:flex;flex-wrap:wrap;gap:.5rem;margin:1rem 0}nav a,button{background:#e0edf8;color:#063b62;padding:.6rem;border-radius:8px;text-decoration:none;border:0;font:inherit;cursor:pointer}section{background:white;border-radius:16px;padding:1.5rem;margin:1rem 0;border-top:7px solid #0072B2}section:nth-of-type(3n+2){border-color:#E69F00}section:nth-of-type(3n){border-color:#009E73}h2{margin-top:0}h3{margin:.3rem 0}.metrics{display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));gap:12px}.metric{background:#e7f3fc;border-left:5px solid #0072B2;padding:1rem;border-radius:8px}.metric b{font-size:1.8rem;display:block}.metric span{font-size:.9rem}figure{margin:1rem 0;padding:1rem;border:1px solid #d6e2eb;border-radius:10px}.barrow{display:grid;grid-template-columns:minmax(90px,25%) 1fr minmax(65px,auto);gap:8px;align-items:center;margin:6px 0;font-size:.85rem}.barrow>span{overflow-wrap:anywhere}.track{height:20px;background:#edf2f6;border-radius:3px;overflow:hidden}.track div{height:100%}.stack{display:flex}.stack span{height:100%;border-right:1px solid white}.legend{display:flex;flex-wrap:wrap;gap:12px;font-size:.85rem;margin:10px 0}.legend i{display:inline-block;width:12px;height:12px;margin-right:5px}.scroll{overflow:auto;max-height:500px}table{border-collapse:collapse;width:100%;font-size:.85rem}td,th{padding:8px;border-bottom:1px solid #dce5ee;text-align:left;overflow-wrap:anywhere}th{background:#063b62;color:white;position:sticky;top:0}tr:nth-child(even){background:#f0f5fa}details{margin:8px 0;border:1px solid #d4e0eb;border-radius:8px;padding:10px}summary{cursor:pointer;font-weight:700;color:#075985}.small,.note{font-size:.85rem;color:#43566a}input{padding:10px;font:inherit;width:min(100%,450px);border:1px solid #8299ad;border-radius:8px}.workflow{display:flex;flex-wrap:wrap;gap:8px}.workflow b{background:#d9efff;padding:10px;border-radius:8px}.workflow b:nth-child(even){background:#ffe6ac}a{color:#00649c} @media print{nav,button,input{display:none}section{break-inside:auto}body{background:white}}'''
 nav=''.join(f'<a href="#{k}">{i+1}. {v}</a>' for i,(k,v) in enumerate(zip(['overview','taxa','mixed','quality','samples','metadata','diversity','methods'],['Overview','DNA groups','Multiple groups','Quality','Samples','Comparisons','DNA lengths','Methods'])))
 doc='<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Trypanosome ITS1 | Results explorer</title><style>'+css+'</style></head><body><header><h1>Trypanosome ITS1</h1><p>Results explorer · v3.0.0 · integrated reporting revision candidate</p></header><main><nav>'+nav+'</nav>'+body+'</main><script>document.getElementById("search").addEventListener("input",e=>{let q=e.target.value.toLowerCase();document.querySelectorAll(".sample").forEach(x=>x.hidden=!x.dataset.search.includes(q))});</script></body></html>'
 args.output.parent.mkdir(parents=True,exist_ok=True)
 if args.output.exists():raise ValueError('Output already exists; choose a new filename')
 dest=export(args.output,roots,samples,counts,det,meta,taxa,supported,state)
 doc=doc.replace('</main>', '<section><h2>Download easy-to-read tables</h2>'+''.join(f'<p><a href="{quote(dest.name+"/"+x.name)}">{e(x.name)}</a></p>' for x in sorted(dest.iterdir()))+'</section></main>')
 tmp=args.output.with_suffix('.html.tmp');tmp.write_text(doc,encoding='utf-8');tmp.replace(args.output);print(f'PASS: {len(ss)} units, {raw} raw fragments, {t} target-labelled fragments. Report: {args.output}')
if __name__=='__main__':main()
