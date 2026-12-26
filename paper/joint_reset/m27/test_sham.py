from sham import *
import unittest
class Sham(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.t=list(run().values())
    def test_restore(self):
        np.testing.assert_allclose(self.t[0]['naive'],[.004,.006])
        self.assertLess(self.t[0]['corrected'][0],0)
    def test_order(self):
        np.testing.assert_allclose(W@obs(.02,.03,-.01),[.02,0],atol=1e-14)
    def test_maps(self):self.assertAlmostEqual(self.t[2]['odd'],-.0035)
    def test_recovery(self):self.assertAlmostEqual(.006*np.exp(-self.t[3]['threshold_time']),.0006)
    def test_alias(self):self.assertLess(self.t[4]['max_gap'],1e-15)
    def test_transfer(self):
        self.assertLessEqual(self.t[5]['max_joint'],.0006)
        for a,b in [(.3,-.2),(.4,.4)]:self.assertAlmostEqual((abs(a+b)+abs(a-b))/2,max(abs(a),abs(b)))
    def test_roster(self):
        d=self.t[6]
        self.assertAlmostEqual(d['even'][0],.0082-d['radius']-.0008)
        with self.assertRaises(ValueError):audit(d['example']['counts'],1,.001)
    def test_loss(self):
        self.assertAlmostEqual(self.t[7]['extra_unknown']['even'][1]-self.t[6]['even'][1],.0005)
        self.assertAlmostEqual(self.t[7]['odd'],.0005)
    def test_joint(self):
        d=self.t[8]
        self.assertLess(d['full'][0],0)
        self.assertGreater(d['full'][1],.005)
        self.assertAlmostEqual(4*np.exp(-2e6*(d['D_radius']-.0008)**2)+6*np.exp(-2e6*(d['ABC_radius']-.0001)**2),.008)
    def test_power(self):
        n=self.t[9]['power_n']
        for m in (n,n-1):
            self.assertEqual((sqrt(log(500))+sqrt(log(10)))/sqrt(m)+.0016<=.004,m==n)
