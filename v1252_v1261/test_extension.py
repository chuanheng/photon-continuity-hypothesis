import unittest
from .extension import run_extension


class CalibrationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = run_extension()

    def test_lifetime(self):
        x = self.data["lifetime_transfer"]
        self.assertGreater(x["observed"]-x["transferred"], .24)
        self.assertLess(x["holdout_error"], 1e-13)

    def test_afterpulse(self):
        x = self.data["empty_gate_afterpulse"]
        self.assertLess(x["max_error"], .004)
        self.assertGreater(x["rates"][0], 10*x["quiet"])

    def test_crosstalk(self):
        x = self.data["spectral_crosstalk"]
        self.assertAlmostEqual(x["inferred_matched"], x["true"])
        self.assertGreater(x["true"]-x["inferred_with_reference"], .03)

    def test_coherent_budget(self):
        x = self.data["coherent_control_budget"]
        self.assertAlmostEqual(x["worst_intensity"], .0081)
        self.assertAlmostEqual(x["incoherent_sum"], .0029)

    def test_composite_tail(self):
        x = self.data["composite_count_likelihood"]
        self.assertLess(x["nominal_tail"], .015)
        self.assertGreater(x["worst_tail"], .25)
        self.assertAlmostEqual(x["fitted_null"], x["analytic_null"], places=4)

    def test_holdout(self):
        x = self.data["chronological_holdout"]
        self.assertGreater(x["fixed_rmse"], .02)
        self.assertLess(x["linear_error"], 1e-13)

    def test_blind_scan(self):
        x = self.data["blind_phase_scan"]
        self.assertAlmostEqual(x["reused_rate"], x["reused_exact"], delta=.012)
        self.assertAlmostEqual(x["frozen_rate"], .05, delta=.008)
