"""Find all verifiable reads from the paper and write assay-specific study manifests."""
import hashlib,re,sys,subprocess,tempfile,urllib.parse,json
from pathlib import Path
from collections import defaultdict
from available_manifest import read,save,FIELDS,R

ENA='https://www.ebi.ac.uk/ena/portal/api/filereport'
BASE_FIELDS='run_accession,sample_accession,sample_alias,experiment_accession,experiment_title,library_layout,read_count,base_count,fastq_ftp,fastq_md5,fastq_bytes'
PROFILE={'Kafue':'CGAAAGTTCACCGATATTGC','Hurungwe':'GGAAGCAAAAGTCGTAACAAGG','Rufunsa':'CGAAAGTTCACCGATATTGC'}
FOLDERS={'Hurungwe':'results_hurungwe','Kafue':'results_kafue','Rufunsa':'results_rufunsa'}

def fetch(url,path):
    tmp=path.with_name(path.name+'.part')
    try:
        subprocess.run(['curl','-fsSL','--retry','2','--connect-timeout','10','--max-time','60','-o',str(tmp),url],check=True)
        if not tmp.stat().st_size:raise ValueError('Empty response')
        tmp.replace(path);return True
    except (subprocess.CalledProcessError,OSError,ValueError):
        tmp.unlink(missing_ok=True);return False
def cohort(alias):
    if re.fullmatch(r'K\d+',alias,re.I):return 'Kafue'
    if re.match(r'^(?:RUF(?:UNSA)?|RF)[_ -]?\d',alias,re.I):return 'Rufunsa'
    if re.match(r'^(?:ZW|WE|HURUNGWE)[_ -]?\d',alias,re.I):return 'Hurungwe'
    return None
def validate_manifest(rows):
    required=set(BASE_FIELDS.split(','))
    if not rows or any(not required<=set(r) for r in rows):raise ValueError('Incomplete ENA report')
    if len({r['run_accession'] for r in rows})!=len(rows):raise ValueError('Duplicate ENA run IDs')
    for r in rows:
        if not re.fullmatch(r'SRR\d+|ERR\d+|DRR\d+',r['run_accession']) or r['library_layout']!='PAIRED':raise ValueError('Unexpected run layout/accession')
    return rows
def checked(p,size,md5):
    if not p.is_file() or p.stat().st_size!=int(size):return False
    with p.open('rb') as f:return hashlib.file_digest(f,'md5').hexdigest().lower()==md5.lower()
def obtain(r,dest):
    run=r['run_accession']; urls=r['fastq_ftp'].split(';');sizes=r['fastq_bytes'].split(';');md5=r['fastq_md5'].split(';')
    if not len(urls)==len(sizes)==len(md5)==2:raise ValueError(f'No paired FASTQ metadata: {run}')
    result={}
    for url,size,digest in zip(urls,sizes,md5):
        name=url.rsplit('/',1)[-1];m=re.fullmatch(re.escape(run)+r'_([12])\.fastq\.gz',name)
        if not m or m[1] in result:raise ValueError(f'Unexpected mate name: {name}')
        p=dest/name
        if not checked(p,size,digest):
            if p.exists():raise ValueError(f'Existing file failed checksum, retained unchanged: {p}')
            if not fetch('https://'+url.removeprefix('ftp://').removeprefix('https://'),p):raise OSError(f'Download unavailable: {name}')
            if not checked(p,size,digest):
                p.rename(p.with_name(p.name+'.failed_checksum'));raise ValueError(f'Checksum failure: {name}')
        result[m[1]]=str(p.resolve())
    return result
def prepare(root,work,online=True):
    data=root/'data';data.mkdir(exist_ok=True);dest=data/'SRP159480';dest.mkdir(exist_ok=True)
    snapshot=validate_manifest(read(work/'references/SRP159480_runs.tsv'))
    required={r['run_accession']:r for r in snapshot}
    source=root/'SRP159480_runs.tsv'
    rows=validate_manifest(read(source)) if source.exists() else snapshot
    messages=[]
    if online:
        with tempfile.TemporaryDirectory(dir=work) as tmp:
            report=Path(tmp)/'current.tsv'
            url=ENA+'?'+urllib.parse.urlencode(dict(accession='SRP159480',result='read_run',fields=BASE_FIELDS,format='tsv',limit=0))
            if fetch(url,report):
                fresh=validate_manifest(read(report));found={r['run_accession']:r for r in fresh}
                if not set(required)<=set(found):raise ValueError('Refreshed deposit missing previously recorded Kafue runs')
                rows=fresh;save(source,list(rows[0]),rows);messages.append(('SRP159480','refreshed',str(len(rows))))
            else:messages.append(('SRP159480','archive_refresh_unavailable','cached verified manifest'))
            # A separate SRA search is discovery only; no unrelated data admitted by text matching.
            search=Path(tmp)/'search.json'
            term='Rufunsa[All Fields] AND (Trypanosoma[All Fields] OR ITS1[All Fields])'
            u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?'+urllib.parse.urlencode(dict(db='sra',term=term,retmode='json',retmax=100))
            if fetch(u,search):
                x=json.loads(search.read_text()).get('esearchresult',{})
                messages.append(('SRA Rufunsa search','candidate_records_not_verified',x.get('count','unknown')+'; UIDs='+','.join(x.get('idlist',[]))))
            else:messages.append(('SRA Rufunsa search','search_unavailable','no verified alternate accession'))
    if not source.exists():save(source,list(rows[0]),rows)
    if not set(required)<={r['run_accession'] for r in rows}:raise ValueError('Known Kafue archive records missing')
    manifests=defaultdict(list);mapping=[];seen=set()
    def add(name,c,mates,alias,bio,profile,note,src):
        if name in seen:raise ValueError(f'Duplicate sequencing unit: {name}')
        seen.add(name)
        manifests[c].append(dict(sample=name,r1=mates['1'],r2=mates['2'],forward=profile,reverse=R,spacer='2',role='unknown'))
        mapping.append(dict(sample=name,cohort=c,alias=alias,biosample=bio,primer_note=note,source=src))
    # User's original local sample reads, exactly the same filename convention as RC4.
    local={}
    for p in sorted(data.glob('ZW*')):
        m=re.fullmatch(r'(ZW[A-Za-z0-9_.-]+)_R([12])_001\.(?:fastq|fq)(?:\.gz)?',p.name)
        if p.is_file() and m:
            name,mt=m.groups();d=local.setdefault(name,{})
            if mt in d:raise ValueError(f'Duplicate local mate {name}')
            d[mt]=str(p.resolve())
    if any(set(d)!={'1','2'} for d in local.values()):raise ValueError('Incomplete local pair')
    for name,mates in sorted(local.items()):add(name,'Hurungwe',mates,name,'',PROFILE['Hurungwe'],'local_ZW_profile','local')
    for r in sorted(rows,key=lambda r:r['run_accession']):
        run=r['run_accession'];c=cohort(r['sample_alias'])
        if c is None:
            messages.append((run,'unassigned_archive_record','sample alias '+r['sample_alias']));continue
        # Avoid double-counting a potential archival duplicate of a local Zimbabwe specimen.
        if c=='Hurungwe' and any(n.split('_')[0].lower()==r['sample_alias'].lower() for n in local):
            messages.append((run,'possible_duplicate_local','not analysed twice'));continue
        try:mates=obtain(r,dest)
        except (OSError,ValueError) as e:
            if c!='Rufunsa':raise
            messages.append((run,'Rufunsa_reads_unavailable',str(e)));continue
        add(run,c,mates,r['sample_alias'],r['sample_accession'],PROFILE[c],'review_prefix' if run=='SRR7780659' else 'published_assay','SRP159480')
    if not manifests:raise ValueError('No available study reads')
    if len(manifests['Kafue'])<85:raise ValueError('Incomplete known Kafue cohort')
    allpaths=[r[m] for rr in manifests.values() for r in rr for m in ('r1','r2')]
    if len(allpaths)!=len(set(allpaths)):raise ValueError('Repeated FASTQ path')
    for c,rr in manifests.items():
        if rr:save(work/('samples_'+c.lower()+'.tsv'),FIELDS,rr)
    # Group listing dynamically drives the workflow and report.
    save(work/'available_samples.tsv',['sample','cohort','alias','biosample','primer_note','source'],mapping)
    published={'Hurungwe':188,'Kafue':85,'Rufunsa':200}
    for c,n in published.items():
        messages.append((c,'available_sequencing_units',f'{len(manifests[c])}; published biological samples={n}'))
    save(work/'data_availability.tsv',['source','status','detail'],[dict(source=a,status=b,detail=c) for a,b,c in messages])
    print('Available sequencing units:',', '.join(f'{c}={len(manifests[c])}' for c in published))
if __name__=='__main__':prepare(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve())
