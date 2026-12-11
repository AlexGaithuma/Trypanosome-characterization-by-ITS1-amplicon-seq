"""Join published cohort metadata and exact ENA run records; no invented fly sex."""
import csv,sys,html
import xml.etree.ElementTree as ET
from pathlib import Path
from collections import Counter,defaultdict
from available_manifest import read,save

def integrate(root,work):
    out=work/'available_study_results'
    meta=read(work/'available_samples.tsv')
    original=read(root/'SRP159480_runs.tsv')
    full=root/'SRP159480_metadata_full.tsv'
    records=read(full) if full.exists() else original
    if {r.get('run_accession') for r in records}!={r['run_accession'] for r in original}:
        print('Full ENA report does not match current run list; using manifest metadata.');records=original
    by={r['run_accession']:r for r in records}
    expected={r['run_accession']:r for r in original}
    assert len(records)==len(by) and set(by)==set(expected)
    for k,v in by.items():
        for field in ('sample_accession','sample_alias'):
            if v.get(field) and v[field]!=expected[k][field]:raise ValueError(f'ENA metadata mismatch {k} {field}')
    # Raw XML may include custom sample fields not indexed in the ENA portal.
    xml=root/'SRP159480_samples.xml'; attrs={}
    expected_bio={r['sample_accession'] for r in original}
    if xml.exists():
        try:tree=ET.parse(xml)
        except ET.ParseError:
            print('Unreadable BioSample XML; retaining verified run metadata only.');tree=ET.Element('SAMPLE_SET')
        for node in tree.iter('SAMPLE'):
            ids={node.get('accession','')}|{e.text or '' for e in node.findall('./IDENTIFIERS/*')}
            common=expected_bio & ids
            if len(common)!=1:continue
            bid=next(iter(common))
            if bid in attrs:raise ValueError('Duplicate BioSample in XML')
            val={}
            for att in node.findall('./SAMPLE_ATTRIBUTES/SAMPLE_ATTRIBUTE'):
                k=(att.findtext('TAG') or '').strip()
                v=(att.findtext('VALUE') or '').strip()
                if k:val[k]=(val[k]+'; '+v) if k in val and val[k]!=v else v
            val['scientific_name']=node.findtext('./SAMPLE_NAME/SCIENTIFIC_NAME') or ''
            attrs[bid]=val
        if set(attrs)!=expected_bio:print('Sample XML incomplete; unmatched BioSample attributes remain unknown.')
    attr_fields=sorted({k for v in attrs.values() for k in v})
    cohort={'Kafue':('Zambia','2017-06','mobile trap','85','28.2'),
            'Hurungwe':('Zimbabwe','2014-03/2014-04','Epsilon trap','188','47.3'),
            'Rufunsa':('Zambia','2013-11/2013-12','mobile trap','200','25.6')}
    extras=sorted({k for r in records for k in r})
    fields=['sample','alias','biosample','cohort','country','collection_period','trap','published_cohort_n','published_prevalence_percent','fly_sex','fly_sex_source','primer_note']+['ENA_'+k for k in extras]+['BioSample_'+k for k in attr_fields]
    result=[]
    for m in meta:
        c=m['cohort'];country,date,trap,n,prev=cohort[c]
        r=by.get(m['sample'],{})
        att=attrs.get(m['biosample'],{})
        sex_keys={'sex','host sex','host_sex','fly sex','fly_sex','gender'}
        sexes={str(v).strip().lower() for src in (r,att) for k,v in src.items() if k.lower() in sex_keys and str(v).strip().lower() in ('male','female')}
        if len(sexes)>1:raise ValueError(f'Conflicting fly sex {m["sample"]}')
        sex=next(iter(sexes),'unknown')
        row=dict(**{k:m[k] for k in ('sample','alias','biosample','cohort','primer_note')},country=country,collection_period=date,trap=trap,published_cohort_n=n,published_prevalence_percent=prev,fly_sex=sex,fly_sex_source='ENA explicit field' if sexes else 'not available')
        row.update({'ENA_'+k:r.get(k,'') for k in extras});row.update({'BioSample_'+k:att.get(k,'') for k in attr_fields});result.append(row)
    assert len(result)==len(meta)
    save(out/'sample_metadata.tsv',fields,result)
    metadata={r['sample']:r for r in result}
    compact=['country','collection_period','trap','fly_sex','biosample','primer_note']
    matrix=read(out/'sample_taxon_fragments.tsv')
    for row in matrix:row.update({k:metadata[row['sample']][k] for k in compact})
    save(out/'sample_taxon_fragments_metadata.tsv',list(matrix[0]),matrix)
    # Metadata join never changes counts or implies a confirmed diagnosis.
    sex_counts=Counter((r['cohort'],r['fly_sex']) for r in result)
    # Exact fragment accounting / actual dereplication counts from completed native jobs.
    perf=[]
    for c in sorted({r['cohort'] for r in meta}):
        folder='results_'+c.lower()
        d=work/folder/'fragment_evidence';prep=read(d/'preparation.tsv')
        usable=sum(int(r['count']) for r in prep if r['metric'] in ('R1_pass','R2_pass'))
        with (d/'queries.fasta').open() as f:unique=sum(1 for line in f if line.startswith('>'))
        assert unique<=usable
        opt=dict((r['metric'],r['value']) for r in read(d/'optimization.tsv')) if (d/'optimization.tsv').exists() else {}
        perf.append(dict(cohort=c,usable_mate_observations=usable,unique_mate_sequences=unique,search_reduction_percent=round(100*(1-unique/max(usable,1)),2),backend=opt.get('backend','legacy_subject'),pair_cache_hits=opt.get('pair_cache_hits','not measured'),alignment_seconds=opt.get('alignment_seconds','not measured')))
    save(out/'computational_efficiency.tsv',list(perf[0]),perf)
    report=out/'scientific_report.html'
    old=report.read_text().split('<h2 id="metadata">')[0]
    fmt=lambda x:html.escape(str(x))
    rows=''.join(f'<tr><td>{fmt(c)}</td><td>{fmt(s)}</td><td>{n}</td></tr>' for (c,s),n in sorted(sex_counts.items()))
    report.write_text(old+'<h2 id="metadata">Study metadata and coverage</h2><p>Gaithuma et al. 2019, DOI: <a href="https://doi.org/10.1371/journal.pntd.0006842">10.1371/journal.pntd.0006842</a>. Published biological cohort sizes: Kafue 85, Hurungwe 188, Rufunsa 200. Available sequencing units are listed above. Published prevalence is a cohort-level benchmark, not an individual label. Missing fly sex is unknown, not inferred.</p><table><tr><th>Cohort</th><th>Fly sex</th><th>Available units</th></tr>'+rows+'</table><p><a href="sample_metadata.tsv">Sample metadata</a> | <a href="sample_taxon_fragments_metadata.tsv">Metadata-linked fragment matrix</a> | <a href="computational_efficiency.tsv">Computational efficiency</a></p>')
    print('Metadata:',len(meta),'sequencing units; fly sex available:',sum(n for (_,s),n in sex_counts.items() if s!='unknown'))
    for row in perf:print(row['cohort'], 'unique/usable mates:',row['unique_mate_sequences'],'/',row['usable_mate_observations'],'search reduction %:',row['search_reduction_percent'])
if __name__=='__main__':integrate(Path(sys.argv[1]),Path(sys.argv[2]))
