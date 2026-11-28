import unittest
from .model import run

class PartialTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls): cls.r=run()
    def test_v1202(self):
        x=self.r['exact_randomization']; self.assertEqual(x['blocks'],12); self.assertLess(x['exact_p'],.02)
    def test_v1203(self):
        x=self.r['alpha_spending']; self.assertGreater(x['naive'],.1); self.assertLessEqual(x['spent'],.055)
    def test_v1204(self):
        x=self.r['profile_bootstrap']; self.assertEqual(x['replicates'],1200); self.assertLess(x['bootstrap_p'],.05)
    def test_v1205(self):
        x=self.r['lineage_holdout']; self.assertGreater(x['reused_score'],.2); self.assertLess(abs(x['independent_score']),.2)
    def test_v1206(self):
        x=self.r['joint_uncertainty']; self.assertGreater(x['width'],.06); self.assertLess(x['lower'],.44); self.assertGreater(x['upper'],.47)
    def test_v1207(self):
        x=self.r['reset_rank']; self.assertEqual(x['full_rank'],4); self.assertEqual(x['missing_rank'],3)
    def test_v1208(self):
        x=self.r['forward_coverage']; self.assertGreater(x['exchangeable'],.93); self.assertLess(x['shifted_future'],.9)
    def test_v1209(self):
        x=self.r['nuisance_expansion']; self.assertGreater(x['restricted_max_error'],.05); self.assertLess(x['expanded_max_error'],1e-12)
    def test_v1210(self):
        x=self.r['negative_control']; self.assertLess(abs(x['corrected_mean']-.025),.003); self.assertGreater(x['beta'],.8)
    def test_v1211(self): self.assertLess(self.r['silent_identity_invariance']['trace_distance'],1e-12)

if __name__=='__main__': unittest.main()
