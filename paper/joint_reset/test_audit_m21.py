import unittest
import numpy as np
from audit_m21 import C, S, N, interval, gap, study


class Checks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = study()['cases']

    def test_born_vs_score(self):
        X, Z = np.array([[0,1],[1,0]]), np.diag([1,-1])
        rng = np.random.default_rng(132802)
        errors = []
        for _ in range(200):
            v = rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
            rho = v@v.conj().T
            rho /= rho.trace()
            for t in (-1, 1):
                p = np.trace(rho@(np.eye(2)+C*X+t*S*Z)/2)
                k = C+S
                mean = k*((C/k)*np.trace(rho@X)+(S/k)*t*np.trace(rho@Z))
                errors.append(abs(2*p-1-mean))
        print("matrix_max_error", max(errors))
        self.assertLess(max(errors), 1e-14)

    def test_predictable_feedback(self):
        d = self.data['feedback_Z']
        self.assertLess(d['oracle_eta'], d['eta_upper'])
        self.assertLess(d['formal_value'], .005)
        self.assertGreater(self.data['feedback_XZ']['formal_value'], .005)

    def test_pairing(self):
        for mode in ['Z', 'XZ']:
            d = self.data['paired_'+mode]
            self.assertAlmostEqual(d['oracle_gap'], .2*S)
            self.assertGreaterEqual(d['formal_value'], d['oracle_gap'])

    def test_coherence(self):
        z, both = [self.data['coherent_'+m] for m in ['Z','XZ']]
        self.assertAlmostEqual(z['oracle_gap'], .8*C)
        self.assertEqual(z['oracle_eta'], 0)
        self.assertLess(z['formal_value'], .001)
        self.assertGreaterEqual(both['formal_value'], both['oracle_gap'])

    def test_leak_breaks_transfer(self):
        for mode in ['Z', 'XZ']:
            d = self.data['leak_'+mode]
            self.assertAlmostEqual(d['oracle_gap'], S)
            self.assertLess(d['formal_value'], S)

    def test_angle_correlation(self):
        z = self.data['variable_Z']
        both = self.data['variable_XZ']
        self.assertLess(z['oracle_eta'], .01)
        self.assertAlmostEqual(z['oracle_gap'], S/2, delta=.001)
        self.assertGreater(z['oracle_gap'], z['formal_value'])
        self.assertGreaterEqual(both['formal_value'], both['oracle_gap'])

    def test_missing(self):
        a = interval(N, N//2, 0, missing=100, bias=.002)
        for s in (-100,100):
            lo, hi = interval(N, N//2, s)
            self.assertLessEqual(a[0], lo)
            self.assertGreaterEqual(a[1], hi)
        self.assertEqual(interval(N,N//2,0,missing=N//2),(-1.,1.))

    def test_fail_closed(self):
        for args in [(5,0,0), (10,5,6), (10,5,0,1,6), (10,5,float("nan")),
                     (N,10,N-10)]:
            with self.assertRaises(ValueError):
                interval(*args)

    def test_interval_corners(self):
        self.assertAlmostEqual(gap((-.9,-.8),(-.7,.3)),.6)
        self.assertEqual(gap((-1,1),(-1,1)),1.)

    def test_weighted_z(self):
        d = self.data['variable_weighted_Z']
        self.assertAlmostEqual(d['oracle_gap'], S/2, delta=.001)
        self.assertLessEqual(d['oracle_gap'], d['formal_value'])
        self.assertLess(d['formal_value'], .03)
