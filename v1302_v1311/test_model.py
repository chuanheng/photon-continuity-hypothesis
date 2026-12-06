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
