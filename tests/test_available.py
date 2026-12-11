import csv,hashlib,sys,tempfile,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'workflow/scripts'))
from available_manifest import read,save
from study_inputs import prepare
from available_review import review
class Available(unittest.TestCase):
    def test_manifest_and_review(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); work=root/'pipeline';work.mkdir(); data=root/'data';data.mkdir(); kd=data/'SRP159480';kd.mkdir()
            for i in range(130):
                for m in (1,2):(data/f'ZW{i}_S{i}_L001_R{m}_001.fastq').write_text('fixture')
            rows=[]
            for i in range(1,86):
                r=f'SRR{i}'; names=[f'{r}_{m}.fastq.gz' for m in (1,2)]
                for n in names:(kd/n).write_bytes(b'fixture')
                rows.append(dict(run_accession=r,sample_accession=f'SAMN{i}',sample_alias=f'K{i}',library_layout='PAIRED',experiment_accession='test',experiment_title='test',read_count='1',base_count='2',fastq_ftp=';'.join(names),fastq_md5=';'.join([hashlib.md5(b'fixture').hexdigest()]*2),fastq_bytes='7;7'))
            save(root/'SRP159480_runs.tsv',list(rows[0]),rows)
            (work/'references').mkdir()
            save(work/'references/SRP159480_runs.tsv',list(rows[0]),rows)
            prepare(root,work,online=False)
            z=read(work/'samples_hurungwe.tsv'); k=read(work/'samples_kafue.tsv')
            self.assertEqual((len(z),len(k)),(130,85))
            self.assertNotEqual(z[0]['forward'],k[0]['forward'])
            mt=(work/'samples_hurungwe.tsv').stat().st_mtime_ns;prepare(root,work,online=False);self.assertEqual(mt,(work/'samples_hurungwe.tsv').stat().st_mtime_ns)
            for sheet,folder in [(z,'results_hurungwe'),(k,'results_kafue')]:
                p=work/folder;(p/'fragment_evidence').mkdir(parents=True);(p/'fragment_evidence_refined').mkdir()
                def table(name,columns,records):save(p/name,columns,[dict(zip(columns,row)) for row in records])
                ss=[r['sample'] for r in sheet]
                table('qc.tsv',['sample','input_pairs'],[(s,3) for s in ss])
                table('fragment_evidence/preparation.tsv',['sample','metric','count'],[(s,m,n) for s in ss for m,n in [('raw',3),('short',1)]])
                table('fragment_evidence_refined/taxon_evidence.tsv',['sample','taxon','fragments'],[(s,'Trypanozoon',2) for s in ss])
                table('fragment_evidence_refined/policy_comparison.tsv',['sample','old_taxon','refined_taxon','refined_mode','fragments'],[(s,'Trypanozoon','Trypanozoon','paired',2) for s in ss])
                table('sample_detection.tsv',['sample','raw_pairs','taxon','fragments','status'],[(s,3,'Trypanozoon',2,'insufficient_data') for s in ss])
                table('lulu_comparison.tsv',['taxon','branch','length','before','after'],[])
            review(work)
            self.assertEqual(len(read(work/'available_study_results/sample_taxon_fragments.tsv')),215)
            (kd/'SRR1_1.fastq.gz').write_bytes(b'corrupt')
            with self.assertRaises(ValueError):prepare(root,work,online=False)
if __name__=='__main__':unittest.main()
