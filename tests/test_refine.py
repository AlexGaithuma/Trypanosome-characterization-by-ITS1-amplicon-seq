import tempfile,sys,csv,unittest
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'workflow/scripts'))
import diagnostic_fast,refine_fragments as r
class Refine(unittest.TestCase):
    def test_policy(self):
        r.self_test()
        self.assertEqual(len(r.strict_prefix("A"*300,"5"*300)),200)
    def test_refinement(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td);d=p/'source';d.mkdir()
            (p/'tax.tsv').write_text('accession\ttaxon\nr\tTrypanozoon\ns\tTrypanosoma vivax\n')
            (p/'ref.fa').write_text('>r\n'+'A'*200+'\n>s\n'+'C'*200+'\n')
            (d/'hits.tsv').write_text('q1 s 85 120 120 200 1 120 1 120 100 150 1e-20\nq2 r 99 120 120 200 1 120 200 81 100 200 1e-30\n')
            (d/'queries.fasta').write_text('>q1\n'+'A'*120+'\n>q2\n'+'T'*120+'\n')
            (d/'fragment_calls.tsv').write_text('sample\tfragment\tR1\tR2\tR1_taxon\tR2_taxon\tcombined_taxon\tmode\nmock\t@1\tq1\tq2\tUnresolved\tTrypanozoon\tAmbiguous\tambiguous\nmock\t@2\t\tq2\tUnresolved\tTrypanozoon\tTrypanozoon\tR2_only\nmock\t@3\t\tq2\tUnresolved\tTrypanozoon\tTrypanozoon\tR2_only\n')
            (d/'taxon_evidence.tsv').write_text('sample\ttaxon\tmode\tfragments\nmock\tAmbiguous\tambiguous\t1\nmock\tTrypanozoon\tR2_only\t2\n')
            original=(d/'fragment_calls.tsv').read_bytes()
            F='GGAAGCAAAAGTCGTAACAAGG'; R='AGGAAGCCAAGTCATCCATC'
            rc=lambda s:s.translate(str.maketrans('ACGT','TGCA'))[::-1]
            seq='AC'+R+'T'*120+rc(F)
            fq=p/'r2.fq'
            with fq.open('w') as f:
                for i,q in enumerate(['2','I','1'],1):
                    qual='I'*(2+len(R))+q*120+'I'*len(F)
                    f.write(f'@{i}/2\n{seq}\n+\n{qual}\n')
            sheet=p/'samples.tsv';sheet.write_text(f'sample\tr2\tforward\treverse\tspacer\nmock\t{fq}\t{F}\t{R}\t2\n')
            def search(q,ref,n,h,threads,backend):
                label,seq=q.read_text().splitlines();self.assertEqual(seq,'T'*100)
                h.write_text(f'{label[1:]} r 99 100 100 200 1 100 200 101 100 200 1e-30\n')
            out=p/'refined'
            with patch.object(diagnostic_fast,'run_search',side_effect=search):
                r.run(sheet,d,out,p/'ref.fa',p/'tax.tsv',8)
            rr=list(r.rows(out/'fragment_calls.tsv'))
            self.assertEqual(len(rr),3)
            self.assertEqual([x['mode'] for x in rr],['R2_adaptive_EE2','R2_only','R2_prefix_too_short'])
            self.assertEqual(sum(int(x['fragments']) for x in r.rows(out/'taxon_evidence.tsv')),3)
            self.assertEqual((d/'fragment_calls.tsv').read_bytes(),original)
            with self.assertRaises(FileExistsError):r.run(sheet,d,out,p/'ref.fa',p/'tax.tsv',8)
if __name__=='__main__':unittest.main()
