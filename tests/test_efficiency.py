import csv,sys,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'workflow/scripts'))
import diagnostic as d
import diagnostic_fast as f
from available_manifest import save,read
from metadata_review import integrate

class Efficient(unittest.TestCase):
    def test_pair_cache_exact(self):
        h={'q1':[('r',100,1,120,95)],'q2':[('r',100,200,80,95)]};m={'r':'A'}
        fn=f.cache_pair(h,m)
        for i in range(100):
            self.assertEqual(fn('q1','q2'),('A','A','A','paired'))
        self.assertEqual(fn.cache_info().misses,1)
        self.assertEqual(fn.cache_info().hits,99)
        self.assertEqual(fn('',''),('Unresolved','Unresolved','Unresolved','no_hit'))

    def test_full_fragment_replay(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);F='GGAAGCAAAAGTCGTAACAAGG';R='AGGAAGCCAAGTCATCCATC'
            # Repeated valid pairs, rejected dimers, one unusable mate, and no-hit evidence.
            s='AC'+F+'A'*120+d.rc(R);t='AC'+R+'T'*120+d.rc(F)
            short='AC'+F+'T'*10+d.rc(R); bad='G'*200
            pairs=[(s,t)]*10+[(short,t),(s,bad),(bad,bad)]
            for i in (1,2):
                with (p/f'R{i}.fq').open('w') as o:
                    for n,row in enumerate(pairs):
                        seq=row[i-1];o.write(f'@r{n}/{i}\n{seq}\n+\n{"I"*len(seq)}\n')
            row=dict(sample='sample',r1=str(p/'R1.fq'),r2=str(p/'R2.fq'),forward=F,reverse=R,spacer='2',role='unknown')
            save(p/'samples.tsv',list(row),[row]);save(p/'tax.tsv',['accession','taxon'],[dict(accession='r',taxon='Trypanozoon')]);(p/'ref.fa').write_text('>r\n'+'A'*200+'\n')
            def hits(out):
                Path(out).write_text('q1 r 100 120 120 200 1 120 1 120 100 200 1e-30\nq2 r 100 120 120 200 1 120 200 81 100 200 1e-30\n')
            args=[str(p/'samples.tsv'),str(p/'ref.fa'),str(p/'tax.tsv')]
            def mock_legacy(cmd,**kw):hits(cmd[cmd.index('-out')+1])
            with patch.object(sys,'argv',['diagnostic',*args,str(p/'old')]),patch.object(d.subprocess,'run',side_effect=mock_legacy):d.main()
            with patch.object(sys,'argv',['diagnostic_fast',*args,str(p/'new'),'--backend','subject']),patch.object(f,'run_search',side_effect=lambda q,r,n,out,t,b:hits(out)):f.main()
            for name in ('fragment_calls.tsv','taxon_evidence.tsv','preparation.tsv','primer_bounded_lengths.tsv','query_sequences.tsv','pairs.tsv'):
                self.assertEqual(read(p/'old'/name),read(p/'new'/name),name)
            opt={r['metric']:r['value'] for r in read(p/'new/optimization.tsv')}
            self.assertEqual(opt['unique_mate_sequences'],'2')
            self.assertEqual(opt['classified_fragments'],'12')
            self.assertEqual(opt['pair_cache_hits'],'9')

    def test_metadata_exact_join(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);work=root/'work';work.mkdir();out=work/'available_study_results';out.mkdir()
            meta=[];ena=[];xml=['<SAMPLE_SET>']
            for c,n in [('Hurungwe',130),('Kafue',85)]:
                for i in range(n):
                    k=f'SRR{i}' if c=='Kafue' else f'ZW{i}';bio=f'SAMN{i}' if c=='Kafue' else ''
                    meta.append(dict(sample=k,alias=k,biosample=bio,cohort=c,primer_note='fixture'))
                    if bio:
                        ena.append(dict(run_accession=k,sample_accession=bio,sample_alias=k))
                        xml.append(f'<SAMPLE accession="{bio}"><SAMPLE_ATTRIBUTES><SAMPLE_ATTRIBUTE><TAG>sex</TAG><VALUE>female</VALUE></SAMPLE_ATTRIBUTE></SAMPLE_ATTRIBUTES></SAMPLE>')
                folder='results_hurungwe' if c=='Hurungwe' else 'results_kafue';d=work/folder/'fragment_evidence';d.mkdir(parents=True)
                save(d/'preparation.tsv',['sample','metric','count'],[dict(sample='fixture',metric='R1_pass',count=5)])
                (d/'queries.fasta').write_text('>q1\nACGT\n')
            xml.append('</SAMPLE_SET>');(root/'SRP159480_samples.xml').write_text(''.join(xml))
            save(work/'available_samples.tsv',list(meta[0]),meta);save(root/'SRP159480_runs.tsv',list(ena[0]),ena)
            matrix=[dict(sample=r['sample'],cohort=r['cohort'],alias=r['alias'],Trypanozoon=2) for r in meta]
            save(out/'sample_taxon_fragments.tsv',list(matrix[0]),matrix);(out/'scientific_report.html').write_text('<html>')
            integrate(root,work)
            result=read(out/'sample_taxon_fragments_metadata.tsv')
            self.assertEqual(len(result),215)
            self.assertEqual(sum(r['fly_sex']=='female' for r in result),85)
            self.assertEqual(sum(int(r['Trypanozoon']) for r in result),430)
            self.assertEqual({r['search_reduction_percent'] for r in read(out/'computational_efficiency.tsv')},{'80.0'})
if __name__=='__main__':unittest.main()
