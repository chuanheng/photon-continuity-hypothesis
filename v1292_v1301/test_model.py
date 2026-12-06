import unittest
from .model import run


class TestPartialAudit(unittest.TestCase):
    @classmethod
    def setUpClass(cls): cls.x=run()

    def test_random_audit(self):
        x=self.x['audit_missing']
        self.assertGreater(x['zero_positive_max'],5)
        self.assertLess(x['zero_positive_max'],12)
        self.assertLess(x['maximum_noncoverage'],.05)
        self.assertAlmostEqual(x['maximum_noncoverage'],x['next_value_zero_probability'])

    def test_shared_measurement(self):
        x=self.x['shared_error_interval']
        self.assertLess(x['interval'][0],x['naive'])
        self.assertLess(x['naive'],.08)
        self.assertGreater(x['interval'][1],.08)
        self.assertAlmostEqual(x['compatible_slope'],.08)

    def test_cluster_day(self):
        x=self.x['day_as_cluster']
        self.assertLess(x['coverage_block'],.8)
        self.assertLess(abs(x['coverage_day']-.95),.012)


    def test_negative_control(self):
        x = self.x['negative_control']
        self.assertLess(abs(x['iid_false_alarm'][1]-.05), .005)
        self.assertGreater(x['correlated_unadjusted'][1], .15)
        self.assertLess(abs(x['correlated_adjusted'][1]-.05), .005)
        self.assertTrue(all(max(rates) < .05 for rates in x['envelope_holdout'].values()))
        independent = x['independent_sensitivity']['step']
        correlated = x['correlated_sensitivity']['step']
        self.assertGreater(correlated['first_grid_amplitude_at_80pct'][1],
                           independent['first_grid_amplitude_at_80pct'][1] + .01)
        self.assertLess(correlated['power_at_3pp'][1], .4)
        self.assertGreater(x['correlated_sensitivity']['ramp']['first_grid_amplitude_at_80pct'][1],
                           correlated['first_grid_amplitude_at_80pct'][1])

    def test_blind_direction(self):
        x=self.x['blind_direction']
        self.assertAlmostEqual(x['control'],0.)
        self.assertAlmostEqual(x['main'],.04)
        self.assertAlmostEqual(x['bound_one'],.048)
        self.assertAlmostEqual(x['bound_two'],.005)

    def test_bidirectional(self):
        x=self.x['bidirectional_injection']
        self.assertAlmostEqual(x['one_sided'],.52)
        self.assertAlmostEqual(x['symmetric'],.4)
        self.assertAlmostEqual(x['even_curvature'],6.)
        self.assertAlmostEqual(x['cubic_bias'],.044)

    def test_joint_calibration(self):
        x=self.x['reset_transfer_joint']
        for got,want in zip(x['shared']+x['separate'],[-.002,.006,-.019,.023]):
            self.assertAlmostEqual(got,want)

    def test_optical_tails(self):
        x=self.x['spectral_tail_migration']
        self.assertAlmostEqual(x['variance'],.36)
        self.assertGreater(x['max_gap'],.28)

    def test_deadtime_holdout(self):
        x=self.x['cumulative_deadtime_holdout']
        self.assertGreater(x['relative_error'],.4)
        self.assertAlmostEqual(x['corrected_flux_ratio'],1.)

    def test_linear_holdout(self):
        x=self.x['supplementary_holdout']
        self.assertAlmostEqual(x['calibration_residual'],0.)
        self.assertAlmostEqual(x['extended_residual'],.024)
        self.assertAlmostEqual(x['blind_residual_after_third'],0.)
