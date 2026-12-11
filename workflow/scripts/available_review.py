"""Check all available fragments and report cohort-separated results."""
import csv,sys,html
from collections import Counter,defaultdict
from pathlib import Path
def read(p):
    with p.open(newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,cols,rows):
    with p.open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(cols);w.writerows(rows)
def target(t):return t.startswith('Trypanosoma ') or t=='Trypanozoon'
def review(work):
    meta=read(work/'available_samples.tsv')
    assert meta and len({r['sample'] for r in meta})==len(meta)
    counts=defaultdict(Counter); summary=[]; details=[]; audits=[]; policy=[]
    for cohort in sorted({r['cohort'] for r in meta}):
        folder='results_'+cohort.lower()
        p=work/folder
        wanted={r['sample'] for r in meta if r['cohort']==cohort}
        qc=read(p/'qc.tsv'); raw={r['sample']:int(r['input_pairs']) for r in qc}
        assert len(qc)==len(wanted) and set(raw)==wanted
        short=Counter(); diagraw=Counter()
        for r in read(p/'fragment_evidence/preparation.tsv'):
            if r['metric']=='short':short[r['sample']]+=int(r['count'])
            if r['metric']=='raw':diagraw[r['sample']]+=int(r['count'])
        for r in read(p/'fragment_evidence_refined/taxon_evidence.tsv'):
            assert r['sample'] in wanted
            counts[r['sample']][r['taxon']]+=int(r['fragments'])
        for s,n in raw.items():
            assert diagraw[s]==n and sum(counts[s].values())+short[s]==n,(s,n,counts[s],short[s])
            counts[s]['Rejected_short']+=short[s]
        d=read(p/'sample_detection.tsv')
        assert {r['sample'] for r in d}==wanted
        lulu=read(p/'lulu_comparison.tsv')
        for r in lulu:audits.append((cohort,r['taxon'],r['branch'],r['length'],r['before'],r['after']))
        total_target=sum(n for s in wanted for t,n in counts[s].items() if target(t))
        before=Counter();after=Counter();adaptive=0
        for r in read(p/'fragment_evidence_refined/policy_comparison.tsv'):
            n=int(r['fragments'])
            before[r['old_taxon']]+=n;after[r['refined_taxon']]+=n
            if r['refined_mode']=='R2_adaptive_EE2' and target(r['refined_taxon']):adaptive+=n
        assert sum(before.values())==sum(after.values())==sum(raw.values())-sum(short.values())
        assert sum(n for t,n in after.items() if target(t))==total_target
        policy.append((cohort,sum(n for t,n in before.items() if target(t)),total_target,before['Ambiguous'],after['Ambiguous'],adaptive))

        details.extend((cohort,r['sample'],r['raw_pairs'],r['taxon'],r['fragments'],r['status']) for r in d)
        summary.append((cohort,len(raw),sum(raw.values()),total_target,sum(short.values()),len(lulu)))
    out=work/'available_study_results';out.mkdir(exist_ok=True)
    taxa=sorted({t for c in counts.values() for t in c})
    write(out/'sample_taxon_fragments.tsv',['cohort','sample','alias',*taxa],[(r['cohort'],r['sample'],r['alias'],*(counts[r['sample']][t] for t in taxa)) for r in meta])
    write(out/'lulu_comparison.tsv',['cohort','taxon','branch','length','before','after'],audits)
    write(out/'sample_detection.tsv',['cohort','sample','raw_pairs','taxon','fragments','status'],details)
    headers=['Cohort','Paired units','Raw fragments','Target-labelled fragments','Short rejected','LULU groups']
    write(out/'summary.tsv',headers,summary)
    policy_headers=['Cohort','Original target fragments','Refined target fragments','Original ambiguous','Refined ambiguous','Adaptive R2 rescued']
    write(out/'mate_policy_comparison.tsv',policy_headers,policy)
    def table(headers,rows):
        esc=lambda x:html.escape(str(x))
        return '<table><tr>'+''.join('<th>'+esc(x)+'</th>' for x in headers)+'</tr>'+''.join('<tr>'+''.join('<td>'+esc(x)+'</td>' for x in row)+'</tr>' for row in rows)+'</table>'
    links=''.join(f'<li><a href="../results_{html.escape(c.lower())}/report.html">{html.escape(c)} variants and QC</a></li>' for c in sorted({r['cohort'] for r in meta}))
    coverage=read(work/'data_availability.tsv')
    (out/'scientific_report.html').write_text('<!doctype html><meta charset="utf-8"><title>ITS1 study results</title><style>body{font:15px system-ui;margin:3%;color:#17334a}table{border-collapse:collapse}td,th{padding:8px;border:1px solid #ddd}th{background:#23566c;color:white}</style><h1>ITS1 study results</h1><p>'+str(len(meta))+' available paired sequencing units. Independent primer assays processed separately. Adaptive R2-only quality policy; raw RC5 evidence retained for comparison. Fragment counts are not organism counts or confirmed infections.</p>'+table(headers,summary)+'<h2>Mate and R2 quality policy comparison</h2>'+table(policy_headers,policy)+'<p><a href="mate_policy_comparison.tsv">Policy comparison TSV</a></p><h2>Data availability</h2>'+table(['Source','Status','Detail'],[(r['source'],r['status'],r['detail']) for r in coverage])+'<p>SRR7780659: expected primer prefix not observed among reported leading sequences; inspect QC. LULU outputs are exploratory; LULU does not alter fragment counts. Revised fragment classifications preserve original calls in the separate baseline directory and require adaptive EE≤2 for R2-only evidence. No diagnostic sensitivity or specificity established.</p><ul>'+links+'<li><a href="sample_taxon_fragments.tsv">Fragment count matrix</a></li><li><a href="sample_detection.tsv">Candidate calls</a></li><li><a href="lulu_comparison.tsv">LULU comparison</a></li></ul>'+ "<section id=\"citation\"><h2>How to cite this software</h2><p>If you use this software in research, please cite the original study:</p><p>Gaithuma, A. K., Yamagishi, J., Martinelli, A., Hayashida, K., Kawai, N., Marsela, M., &amp; Sugimoto, C. (2019). A single test approach for accurate and sensitive detection and taxonomic characterization of trypanosomes by comprehensive analysis of internal transcribed spacer 1 amplicons. <i>PLOS Neglected Tropical Diseases, 13</i>(2), Article e0006842. <a href=\"https://doi.org/10.1371/journal.pntd.0006842\">https://doi.org/10.1371/journal.pntd.0006842</a></p></section>")
    print('PASS:',len(meta),'sequencing units accounted for.')
    for row in summary:print(*row,sep='\t')
    print('Report:',out/'scientific_report.html')
if __name__=='__main__':review(Path(sys.argv[1]))
