import tempfile,sys,unittest,csv
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"workflow/scripts"))
import upgrade_reference as u
from analyse import QC,VAR,write_tsv
class ReferenceUpgrade(unittest.TestCase):
    def test_delta_and_replay(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);old=p/"old.fa";new=p/"new.fa";tax=p/"taxonomy.tsv"
            old.write_text(">r\n"+"A"*200+"\n");new.write_text(old.read_text()+">s\n"+"C"*200+"\n")
            tax.write_text("accession\ttaxon\nr\tTrypanozoon\ns\tTrypanosoma vivax\n")
            self.assertEqual(u.delta_panel(old,new),({"s":"C"*200},400))
            x=p/"src";x.mkdir()
            (x/"queries.fasta").write_text(">q1\n"+"C"*120+"\n")
            (x/"hits.tsv").write_text("")
            (x/"fragment_calls.tsv").write_text("sample\tfragment\tR1\tR2\tR1_taxon\tR2_taxon\tcombined_taxon\tmode\nm\t@a\tq1\t\tUnresolved\tUnresolved\tUnresolved\tno_hit\n")
            (x/"taxon_evidence.tsv").write_text("sample\ttaxon\tmode\tfragments\nm\tUnresolved\tno_hit\t1\n")
            for k in ("pairs.tsv","preparation.tsv","primer_bounded_lengths.tsv","query_sequences.tsv"):(x/k).touch()
            (x/"optimization.tsv").write_text("metric\tvalue\nbackend\tdb\n")
            def search(q,r,n,o,threads,backend,dbsize=None):
                self.assertEqual(r.read_text(),">s\n"+"C"*200+"\n")
                self.assertEqual(dbsize,400)
                o.write_text("q1 s 99 120 120 200 1 120 1 120 100 200 1e-40\n")
            with patch.object(u,"run_search",side_effect=search):u.baseline(x,p/"dest",old,new,tax,8)
            self.assertEqual(list(u.read_rows(p/"dest/taxon_evidence.tsv"))[0]["taxon"],"Trypanosoma vivax")
            self.assertEqual((x/"hits.tsv").read_text(),"")
            self.assertTrue((p/"dest/hits.tsv").is_symlink())
            old.write_text(">r\n"+"G"*200+"\n")
            with self.assertRaises(ValueError):u.delta_panel(old,new)

    def test_variant_reannotation_preserves_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);src=p/"old";out=p/"new";sample=src/"samples/m";sample.mkdir(parents=True);out.mkdir()
            ref=p/"ref.fa";ref.write_text(">s\n"+"C"*150+"\n")
            tax=p/"tax.tsv";tax.write_text("accession\ttaxon\ns\tTrypanosoma vivax\n")
            q={k:0 for k in QC};q.update(sample="m",role="unknown",input_pairs=5,assigned_merged=5)
            write_tsv(sample/"qc.tsv",[q],QC)
            row={k:"" for k in VAR};row.update(sample="m",role="unknown",branch="merged",variant="v",length=120,denoised_support=5,assigned_fragments=5,taxon="Unresolved",assignment="no_adequate_hit")
            write_tsv(sample/"variants.tsv",[row],VAR);write_tsv(src/"variants.tsv",[row],VAR)
            (sample/"variants.fasta").write_text(">v\n"+"C"*120+"\n");(src/"variants.fasta").write_text((sample/"variants.fasta").read_text())
            for f in ("fastp.json","fastp.html"):(sample/f).touch()
            def search(q,r,n,o,threads,backend):o.write_text("v s 99 120 120 150 1 120 1 120 100 200 1e-40\n")
            with patch.object(u,"run_search",side_effect=search):u.variants(src,out,ref,tax,8)
            rr=list(u.read_rows(out/"variants.tsv"));self.assertEqual(rr[0]["taxon"],"Trypanosoma vivax");self.assertEqual(rr[0]["assigned_fragments"],"5")
            self.assertEqual(list(u.read_rows(src/"variants.tsv"))[0]["taxon"],"Unresolved")
if __name__=="__main__":unittest.main()
