import unittest
import numpy as np
from scipy.stats import binom
from .model import run


class ReferenceTests(unittest.TestCase):
    def test_passive_preparation(self):
        np.testing.assert_allclose(run()['reachable'],((1+np.array([1,-1])*np.sin(.66))/2)**2)

    def test_relative_twirl(self):
        relative,common=run()['twirls']
        self.assertAlmostEqual(relative,(1+np.sin(.66)**2/2)/4)
        self.assertAlmostEqual(common,run()['reachable'][0])

    def test_spectral_overlap(self):
        a,b=run()['orthogonal_ports']
        self.assertAlmostEqual(a,b)
        self.assertAlmostEqual(a,1.49*np.cos(.66)**2/4)

    def test_exact_tail(self):
        r=run()['count_test']; hi,lo=run()['reachable']
        self.assertLessEqual(r['worst_false_positive'],.01)
        self.assertGreater(binom.sf(r['threshold']-2,r['n'],lo+.05),.01)
        self.assertGreater(r['minimum_power'],.99)

    def test_correlated_drift(self):
        self.assertGreater(run()['correlated_drift']['tail_probability'],.05)

    def test_spectral_transfer(self):
        r=run()['spectral_transfer']
        self.assertAlmostEqual(r['phase_gap'],.5)
        self.assertGreater(abs(r['probability_bias']),.005)

    def test_crosstalk(self):
        r=run()['crosstalk']
        self.assertLess(r['recovery_error'],1e-14)
        self.assertGreater(r['condition_number'],1)

    def test_factorial_reset(self):
        r=run()['factorial_reset']
        np.testing.assert_allclose(r['recovered_sigmas'],[.25,.18])
        self.assertEqual(r['visibilities'][-1],1)

    def test_coverage(self):
        r=run()['coverage']
        self.assertAlmostEqual(r['interpolation_bound'],.02)
        self.assertAlmostEqual(r['certified_margin'],.08)

    def test_holdout_family(self):
        r=run()['holdout_family']
        self.assertGreater(r['degree5_error'],1e-5)
        self.assertLess(r['expanded_error'],1e-12)
