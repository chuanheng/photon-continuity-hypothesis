import unittest
from .model import run


class TransferCertificates(unittest.TestCase):
    @classmethod
    def setUpClass(cls): cls.x=run()

    def test_worst_case(self):
        a,b=self.x['rank_with_calibration_error']['cases']
        self.assertAlmostEqual(a['main_bound'],.08)
        self.assertAlmostEqual(a['observed_norm'],0.)
        self.assertAlmostEqual(b['main_bound'],.008/.19)
        self.assertAlmostEqual(b['observed_norm'],.008)
        self.assertAlmostEqual(b['main_bound'],b['witness_effect'])

    def test_phase(self):
        x=self.x['antisymmetric_phase']
        self.assertGreater(x['uncalibrated_bias'],.005)
        self.assertGreater(x['amplitude_only_bias'],.004)
        self.assertLess(x['calibrated_bias'],1e-14)

    def test_saturation(self):
        x=self.x['saturated_reference']
        self.assertGreater(x['main'],4*x['naive_linear_upper'])
        self.assertLess(x['inverse_upper'],x['main'])
        self.assertTrue(x['crossing'])
        self.assertGreater(x['larger_ceiling'],x['nonlinear_reference'])

    def test_simultaneity(self):
        x=self.x['simultaneous_rank_score']
        self.assertLess(abs(x['joint']-.95),.006)
        self.assertLess(abs(x['separate']-x['separate_theory']),.006)
        self.assertLess(x['shifted'],.9)

    def test_complex_disk(self):
        x=self.x['complex_error_disk']
        self.assertAlmostEqual(x['attained'],x['all_errors'])
        self.assertGreater(x['all_errors'],2*x['gain_only'])

    def test_inverse_robustness(self):
        x=self.x['saturation_calibration_box']
        self.assertAlmostEqual(x['finite_box'],.019659493045198057)
        self.assertGreater(x['finite_box'],x['nominal'])
        self.assertIsNone(x['no_finite_bound'])

    def test_multiple_looks(self):
        x=self.x['repeated_looks']
        self.assertLess(abs(x['single']-.05),.004)
        self.assertGreater(x['naive'],.19)
        self.assertLess(x['bonferroni'],.05)

    def test_strata(self):
        x=self.x['stratified_ranks']
        self.assertLess(abs(x['matched_high_noise']-x['matched_rank']),.005)
        self.assertLess(x['wrong_stratum'],.85)

    def test_shared_bias(self):
        x=self.x['shared_reference_bias']
        self.assertAlmostEqual(x['zero']['max_drift'],.005)
        self.assertAlmostEqual(x['correlated_bias']['max_drift'],.02)
        self.assertLessEqual(max(abs(i) for i in x['correlated_bias']['readouts']), .005+1e-12)

    def test_fold(self):
        x=self.x['nonlinear_reference_fold']
        self.assertAlmostEqual(x['control_at_zero'],x['control_at_drift'])
        self.assertAlmostEqual(x['recovered_from_pair'],x['uncovered_main'])
        self.assertGreater(x['second_at_drift'],.04)
