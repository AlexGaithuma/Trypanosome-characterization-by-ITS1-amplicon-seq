import unittest,sys,tempfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'workflow/scripts'))
from competitive import parse,call,pair
class Tests(unittest.TestCase):
    def test_short_reference(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'hits';p.write_text('q r 100 188 224 188 1 188 1 188 84 350 1e-90\nq x 100 40 224 40 1 40 1 40 18 80 1e-20\n')
            self.assertEqual(call(parse(p)['q'],{'r':'A','x':'B'}),'A')
    def test_same_taxon(self):
        self.assertEqual(call([('r',100,1,120,95),('s',96,1,120,89)],{'r':'A','s':'A'}),'A')
    def test_competition(self):
        self.assertEqual(call([('r',100,1,120,95),('s',96,1,120,89)],{'r':'A','s':'B'}),'Ambiguous')
    def test_discordance(self):
        self.assertEqual(pair([('r',100,1,120,95)],[('s',100,200,80,95)],{'r':'A','s':'B'})[2],'Discordant')
    def test_joint(self):
        self.assertEqual(pair([('r',100,1,120,95)],[('r',100,200,80,95)],{'r':'A'})[2],'A')

    def test_partial_reference_competition(self):
        m={'long':'A','short':'A'}
        self.assertEqual(pair([('long',467,23,298,97)], [('short',502,336,59,100),('long',456,620,347,96)],m)[2],'A')
