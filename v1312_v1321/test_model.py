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

    def test_support(self):
        x=self.x['spectral_support_bound']
        self.assertAlmostEqual(x['attained_overlap2'],x['lower_overlap2'])
        self.assertLess(x['lower_overlap2'],.62)
        self.assertGreater(x['full_band_bound_overlap2'],.96)

    def test_alias(self):
        x=self.x['finite_grid_alias']
        self.assertLess(x['knot_error'],1e-12)
        self.assertGreater(x['midpoint_peak'],.89)
        self.assertLess(x['overlap2'],.91)

    def test_selection_bound(self):
        x=self.x['selection_interval']
        self.assertGreater(x['point_gap'],0.)
        self.assertLess(x['gap_interval'][0],-.027)
        self.assertGreater(x['gap_interval'][1],.030)

    def test_pairing(self):
        a,b=self.x['paired_reference_variance']['cases']
        self.assertLess(a['paired_empirical'],a['unpaired_empirical'])
        self.assertGreater(b['paired_empirical'],b['unpaired_empirical'])
        for x in (a,b):
            self.assertLess(abs(x['paired_empirical']/x['paired_theory']-1),.015)

    def test_order_timing(self):
        x=self.x['relaxed_order']
        self.assertAlmostEqual(x['between'][-1],.6225)
        self.assertAlmostEqual(x['after'][-1],0.)
        self.assertAlmostEqual(x['after'][1],.24)

    def test_joint_profile(self):
        x=self.x['joint_residual_profile']
        a,b,c=x['cases']
        self.assertAlmostEqual(a['min_template'],.005)
        self.assertAlmostEqual(b['min_template'],a['min_template'])
        self.assertAlmostEqual(c['min_template'],0.)
        np.testing.assert_allclose(c['fit'],[.033,.005],atol=x['tolerance']+1e-12)
