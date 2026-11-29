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
 def test_v1215(self):
  x=self.r['profile_bootstrap_coverage']; self.assertGreater(x['coverage'],.93); self.assertLess(x['coverage'],.98)
 def test_v1216(self):
  x=self.r['negative_control_contamination']; self.assertLess(abs(x['clean_estimate']-x['theta']),.004); self.assertLess(x['attenuation'],.75)
 def test_v1217(self):
  x=self.r['replicated_factorial_power']['power_by_replicates']; self.assertGreater(x['40'],x['8']+.25)
 def test_v1218(self):
  x=self.r['cusum_monitor']; self.assertLess(x['null_false_alarm'],.1); self.assertGreater(x['detected_within_50'],.7)
 def test_v1219(self):
  x=self.r['lineage_guard']; self.assertEqual(x['stable_id_overlap'],7); self.assertEqual(x['raw_hash_overlap'],0); self.assertTrue(x['reject'])
 def test_v1220(self):
  x=self.r['symmetric_coupling']; self.assertLess(x['ordinary_residual'],1e-14); self.assertGreater(x['slot_odd_singlet_leakage'],.5)
 def test_v1221(self):
  x=self.r['downgrade_gate']; self.assertFalse(x['operational_ready']); self.assertEqual(x['classification'],'non_empirical_until_new_coupling')
if __name__=='__main__': unittest.main()
