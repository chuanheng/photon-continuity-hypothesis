import unittest
import numpy as np
from .model import run


class TestJointControls(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = run()

    def test_crossed_resets(self):
        x = self.data["independent_resets"]
        self.assertEqual((x["independent_rank"], x["tied_rank"]), (4, 2))
        np.testing.assert_allclose(x["fitted"], [.04, .035, .045, -.02], atol=1e-14)
        self.assertGreater(x["additive_max_error"], .003)
        self.assertGreater(abs(x["nominal_interaction"] + .02), .007)

    def test_conditioning(self):
        a,b = self.data["reset_conditioning"]["cases"]
        self.assertAlmostEqual(b["analytic_sd"]/a["analytic_sd"], 100.)
        self.assertGreater(b["condition"],1000.)
        for row in (a,b):
            self.assertLess(abs(row["simulated_sd"]/row["analytic_sd"]-1.), .02)

    def test_covariance(self):
        a,b,c = self.data["correlated_certificate"]["cases"]
        self.assertAlmostEqual(a["half_width_95"]*2, b["half_width_95"])
        self.assertGreater(c["half_width_95"],b["half_width_95"])
        self.assertAlmostEqual(self.data["correlated_certificate"]["deterministic_bound"],.016)

    def test_holdout_clock(self):
        x = self.data["heldout_clock"]
        self.assertLess(x["calibration_mismatch"], 1e-12)
        self.assertGreater(x["max_heldout_residual"], .06)
        self.assertTrue(np.all(np.array(x["observed"]) > x["predicted"]))

    def test_detector_transport(self):
        x = self.data["detector_transfer"]
        self.assertAlmostEqual(x["target"], x["transported"])
        self.assertAlmostEqual(x["marginal_error"], .01751)
        self.assertAlmostEqual(x["conditional_shift_error"], .0048)

    def test_bounded_profile(self):
        a,b = self.data["profile_safe_margin"]["cases"]
        self.assertAlmostEqual(a["interval"][0], .0115)
        self.assertAlmostEqual(b["interval"][0], 0.)
        A=np.array([[1.,.4,.5],[.3,1.,1.]])
        self.assertTrue(np.all(np.abs(A@b["minimum_witness"]-[.039,.048])<=.004+1e-12))

    def test_power(self):
        a,b,c=self.data["confirmation_power"]["cases"]
        self.assertGreater(a["nominal_power"],.89)
        self.assertLess(a["robust_power"],.21)
        self.assertTrue(a["robust_power"]<b["robust_power"]<c["robust_power"])
        for row in (a,b,c):
            self.assertLess(abs(row["simulated_power"]-row["robust_power"]), .005)
            self.assertLess(abs(row["simulated_type1_at_bound"]-.05), .005)
