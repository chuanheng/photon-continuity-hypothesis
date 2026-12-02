import unittest
from .model import run


class PartialTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.results = run()

    def test_bypass_bound(self):
        result = self.results["bypass_bound"]
        self.assertAlmostEqual((1-.8*result["leakage_limit"])**4000, .05)
        self.assertLess(result["direct_phase_scan_error"], 1e-14)

    def test_common_phase(self):
        result = self.results["common_phase_reference"]
        self.assertAlmostEqual(result["corrected_phase"], .32, delta=.01)
        self.assertAlmostEqual(result["corrected_visibility"], result["expected_visibility"], delta=.01)
        self.assertLess(result["stale_visibility"], .04)

    def test_recovery(self):
        result = self.results["detector_recovery"]
        self.assertAlmostEqual(result["tau_fit"], 2., delta=.08)
        self.assertLess(result["max_profile_residual"], .012)
        self.assertGreater(result["max_step_residual"], .3)
