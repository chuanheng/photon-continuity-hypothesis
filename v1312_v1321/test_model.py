import unittest
import numpy as np
from .model import run


class OpticalHoldout(unittest.TestCase):
    @classmethod
    def setUpClass(cls): cls.x=run()

    def test_calibrated_pilot(self):
        x=self.x['pilot_bandwidth_mismatch']
        np.testing.assert_allclose(x['pilot_signal'],x['theory'],atol=1e-10)
        self.assertGreater(x['gap'],.52)

    def test_herald(self):
        x=self.x['herald_audit']
        self.assertAlmostEqual(x['case_a'][0],x['case_b'][0])
        self.assertGreater(x['postselected_gap'],.03)
        self.assertAlmostEqual(x['unconditional_gap'],0.)
        self.assertGreater(abs(x['transported_propensity_gap']),.015)

    def test_budget(self):
        x=self.x['allocate_noise_budget']
        self.assertEqual((x['main_opt'],x['reference_opt']),(26,94))
        self.assertLess(x['optimal_se'],.9*x['equal_se'])

    def test_ordinary_order(self):
        x=self.x['randomized_reset_order']
        self.assertAlmostEqual(x['analytic_gap'],.48)
        self.assertLess(abs(x['randomized_gap']-x['analytic_gap']),.01)
        np.testing.assert_allclose(x['column_sums'],1.)
