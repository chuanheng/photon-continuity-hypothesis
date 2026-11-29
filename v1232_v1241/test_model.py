import unittest
from .model import run
class PartialTests(unittest.TestCase):
 @classmethod
 def setUpClass(cls): cls.r=run()
 def test_v1232(self):
  x=self.r['quadratic_field_coupling']; self.assertLess(x['hermiticity_error'],1e-14); self.assertLess(x['standard_linear_optics_residual'],1e-14)
 def test_v1233(self):
  x=self.r['microcausality_audit']; self.assertLess(x['spacelike_local_commutator'],1e-14); self.assertGreater(x['bridge_remote_commutator'],1.)
 def test_v1234(self):
  x=self.r['null_proper_time']; self.assertEqual(x['photon_proper_time'],0.); self.assertAlmostEqual(x['massive_proper_time'],6.)
if __name__=='__main__': unittest.main()
