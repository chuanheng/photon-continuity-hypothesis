import unittest
from .model import run
class PartialTests(unittest.TestCase):
 @classmethod
 def setUpClass(cls): cls.r=run()
 def test_v1212(self):
  x=self.r['systematic_mde']; self.assertGreater(x['n'],30); self.assertEqual(x['two_model_separation_floor'],.066)
 def test_v1213(self): self.assertGreater(self.r['paired_power']['paired_power'],self.r['paired_power']['unpaired_power']+.15)
 def test_v1214(self):
  x=self.r['ar1_sequential']; self.assertGreater(x['naive_false_positive'],.15); self.assertLess(x['corrected_false_positive'],.055)
if __name__=='__main__': unittest.main()
