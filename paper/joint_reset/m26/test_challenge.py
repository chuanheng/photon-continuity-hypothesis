import unittest
from challenge import *
from factorial import fixture
class Challenge(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.d=run()
    def test_mixture(self):
        np.testing.assert_allclose(mix(.1,.2,.02).sum(1),1)
        np.testing.assert_allclose(self.d['88']['d'],design(.1,.2)@beta)
        with self.assertRaises(ValueError):mix(.1,.2,.11)
    def test_refit(self):
        np.testing.assert_allclose(weights(.1,.2,.02),intercept(.1,.2))
        for y in self.d['89']['refits']:self.assertLess(y['error'],1e-14)
    def test_singular(self):
        self.assertEqual(self.d['90']['rank'],3)
        self.assertEqual(self.d['90']['difference'],0)
        with self.assertRaises(ValueError):weights(.5,.5,0)
    def test_box(self):
        d=self.d['91']
        self.assertTrue(d['interval'][0]<d['samples'][0]<0<d['samples'][1]<d['interval'][1])
        np.testing.assert_allclose(np.subtract(d['injected'],d['interval']),.008)
        for q in np.linspace(0,.1,51):
            for signs in itertools.product([-1,1],repeat=4):
                y=weights(.1,.2,q)@(self.d['88']['d']+np.asarray(signs)*d['radius'])
                self.assertTrue(d['interval'][0]-1e-14<=y<=d['interval'][1]+1e-14)
    def test_monitor(self):
        d=self.d['92']
        self.assertAlmostEqual((1-d['zero_upper'])**1000,.001)
        self.assertLess(abs(d['narrow'][0]),.0001)
    def test_heldout(self):
        d=self.d['93']
        self.assertGreater(d['shifted']['lower'],0)
        t=fixture(self.d['88']['d'])
        x=np.concatenate((t,fixture([.051]*4)[:1]))
        r=five(x,2000000,.1,.2,[0,.1],.5)
        self.assertAlmostEqual(r['holdout']['gap'],.006)
        np.testing.assert_allclose(r['baseline'],self.d['91']['interval'])
        with self.assertRaises(ValueError):five(x,2000001,.1,.2,[0,.1],.5)
    def test_blind(self):
        self.assertEqual(max(map(abs,self.d['94']['at_knots'])),0)
        self.assertAlmostEqual(self.d['94']['at_zero'],.005)
    def test_curvature(self):self.assertAlmostEqual(self.d['95']['three_node'],self.d['94']['at_zero'])
    def test_size(self):
        n=self.d['96']['power90']
        for m in [n-1,n]:
            self.assertEqual(2*band(m,.0005)+.001+sqrt(2*log(10)/m)<=.006,m==n)
    def test_D_only(self):
        self.assertAlmostEqual(self.d['97']['E']['gap'],0)
        np.testing.assert_allclose(self.d['97']['fitted'],[.004,.006])
