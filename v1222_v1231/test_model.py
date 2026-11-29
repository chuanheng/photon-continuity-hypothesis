import unittest
from .model import run
class BatchTests(unittest.TestCase):
 @classmethod
 def setUpClass(cls): cls.r=run()
 def test_v1222(self):
  x=self.r['gauge_audit']; self.assertGreater(abs(x['bare_open_path_change']),.29); self.assertLess(abs(x['compensated_residual']),1e-12)
 def test_v1223(self):
  x=self.r['no_signalling_audit']; self.assertLess(x['unconditional_trace_distance'],1e-12); self.assertGreater(x['postselected_trace_distance'],.05)
 def test_v1224(self):
  x=self.r['excitation_swap']; self.assertLess(x['number_error'],1e-12); self.assertAlmostEqual(x['ordinary_swap_fidelity'],1.)
 def test_v1225(self): self.assertLess(self.r['partial_distinguishability']['max_identity_residual'],1e-14)
 def test_v1226(self): self.assertLess(self.r['memory_equivalence']['max_difference'],1e-14)
 def test_v1227(self):
  x=self.r['convex_ordinary_fit']; self.assertLess(x['residual'],1e-12); self.assertAlmostEqual(x['weight_sum'],1.)
 def test_v1228(self):
  x=self.r['calibration_support']; self.assertEqual(x['robust_lower'],0.); self.assertGreater(x['large_signal_lower'],0.)
 def test_v1229(self):
  x=self.r['realistic_power']; self.assertGreater(x['nominal_power'],x['systematic_robust_power']+.3)
 def test_v1230(self):
  x=self.r['preregistration_guard']; self.assertTrue(x['complete_valid']); self.assertFalse(x['incomplete_valid']); self.assertTrue(x['mutation_detected'])
 def test_v1231(self): self.assertFalse(self.r['reopen_decision']['reopen'])
if __name__=='__main__': unittest.main()
