import math
import unittest
from .joint_calibration import coherent_witness, joint_calibration, multinomial_tv_upper, transport


class JointCalibrationTest(unittest.TestCase):
    def test_null_not_certified_at_100k(self):
        out = joint_calibration()
        self.assertGreater(out["null_tv_upper"], .005)
        self.assertEqual(out["minimum_per_arm_if_empirical_zero"], math.ceil(math.log(2800)/(.005**2)))

    def test_blind_joint_injection(self):
        out = joint_calibration()
        self.assertEqual(out["injection_marginal_tvs"], [0, 0])
        self.assertAlmostEqual(out["injection_true_tv"], .02)
        lo, hi = out["injection_tv_interval"]
        self.assertLess(0, lo)
        self.assertLess(lo, .02)
        self.assertGreater(hi, .02)

    def test_phase_only_counterexample(self):
        witness = coherent_witness()
        self.assertAlmostEqual(witness["count_basis_tv"], 0)
        self.assertAlmostEqual(witness["trace_distance"], 1)
        self.assertAlmostEqual(witness["coherent_projection_gap"], 1)

    def test_uncovered_stratum(self):
        self.assertAlmostEqual(transport(.005, .004), .00898)
        self.assertEqual(transport(0, 1), 1)
        self.assertEqual(transport(.005, 0), .005)

    def test_disjoint_events_and_unequal_samples(self):
        d,r,u = multinomial_tv_upper([10,0,0,0],[0,20,0,0],.005)
        self.assertEqual((d,u),(1,1))
        self.assertAlmostEqual(r, math.sqrt(.5*(1/10+1/20)*math.log(2800)))
