import unittest

from .extension import run_extension


class ExtensionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.results = run_extension()

    def test_dilation_memory(self):
        result = self.results["dilation_memory"]
        self.assertLess(result["first_dephasing_error"], 1e-14)
        self.assertAlmostEqual(result["persistent"]-result["refreshed"], 1.)

    def test_detuned_transfer(self):
        result = self.results["detuned_transfer"]
        self.assertAlmostEqual(result["peak"], 4/13)
        self.assertLess(result["max_error"], 1e-13)

    def test_instrument_span(self):
        result = self.results["instrument_span"]
        self.assertEqual((result["branch_rank"], result["tp_rank"]), (16, 13))
        self.assertAlmostEqual(result["tp_invisible"], 0.)
        self.assertGreater(result["branch_visible"], .9)

    def test_bounded_mixture(self):
        result = self.results["bounded_mixture"]
        self.assertAlmostEqual(result["witness"], .055)
        self.assertLess(result["primal_dual_gap"], 1e-12)

    def test_erasure_identification(self):
        result = self.results["erasure_identification"]
        self.assertAlmostEqual(result["conditioned_distance"], 0.)
        self.assertAlmostEqual(result["full_distance"], .3)

    def test_correlated_calibration(self):
        result = self.results["correlated_calibration"]
        self.assertAlmostEqual(result["differential_variance"], .2, delta=.01)
        self.assertAlmostEqual(result["common_variance"], 3.8, delta=.09)

    def test_multiphoton_phase(self):
        import math
        result = self.results["multiphoton_phase"]
        self.assertAlmostEqual(result["vacuum_two_fringe"], math.cos(.63/2)**2)
        self.assertLess(result["standard_residual"], 1e-14)
