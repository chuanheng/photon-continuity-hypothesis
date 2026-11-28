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

if __name__=='__main__': unittest.main()
