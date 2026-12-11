import unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'workflow/scripts'))
import diagnostic as d
class Trim(unittest.TestCase):
 def setUp(self):d.P=('GGAAGCAAAAGTCGTAACAAGG','AGGAAGCCAAGTCATCCATC');d.SP=2
 def test_rescue(self):
    s='AC'+d.P[0]+'A'*120+'N'*30; q='I'*len(s)
    self.assertEqual(d.trim(s,q,0),('A'*120,False))
 def test_short(self):
    s='AC'+d.P[0]+'A'*10+d.rc(d.P[1]);self.assertEqual(d.trim(s,'I'*len(s),0),(None,True))
 def test_wrong_primer(self):self.assertEqual(d.trim('A'*200,'I'*200,0),(None,False))
 def test_bounded(self):
    s='AC'+d.P[0]+'A'*120+d.rc(d.P[1]);self.assertEqual(d.trim(s,'I'*len(s),0),('A'*120,False))
