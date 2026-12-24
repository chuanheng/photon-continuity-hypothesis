import unittest,itertools
from robust import *
from scipy.stats import binom

class Fixed(unittest.TestCase):
    def test_fixture(self):
        self.assertLess(run()['30']['margin'],0)
    def test_angle(self):
        np.testing.assert_allclose([bounds(design(),i)['margin'] for i in range(4)],
            [.0013817034,.000783322,.000306452,-.000048761],atol=1e-9)
    def test_exact(self):
        for k in (1,5,1000):
            self.assertAlmostEqual(binom.sf(k-1,1000,lower(k,1000)),.004)
        self.assertEqual(lower(0,1),0)
    def test_completion(self):
        w=weights(1)
        self.assertAlmostEqual(max(sum(w[i,j] for j,i in enumerate(a)) for a in itertools.product(range(2),repeat=3)),w[2].sum())
        self.assertLess(run()['33']['counter']['margin'],0)
    def test_first(self):
        r=run()['34']
        self.assertEqual(r['first'],43906)
        self.assertLess(r['after'],0)
        self.assertGreater(r['before'],0)
    def test_tv(self):
        t=run()['35']
        self.assertLess(t['relaxed']['margin'],0)
        self.assertGreater(t['combined']['margin'],0)
    def test_erasure(self):
        self.assertEqual(run()['36']['benign'],bounds(design(),1))
    def test_cal(self):
        self.assertAlmostEqual((1-run()['37']['zero_failures']['50000'])**50000,.002)
        for a in [design().astype(float),-design(),np.zeros_like(design())]:
            with self.assertRaises(ValueError): bounds(a,0)
