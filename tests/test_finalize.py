import sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'workflow/scripts'))
from finalize import status
class Detection(unittest.TestCase):
 def test_low_depth(self):self.assertEqual(status(0,4,False,False),'insufficient_data')
 def test_trace(self):self.assertEqual(status(1,100,False,False),'trace_review')
 def test_control(self):self.assertEqual(status(20,100,True,True),'negative_control_signal_review')
 def test_uncontrolled(self):self.assertEqual(status(20,100,False,False),'candidate_uncontrolled')
