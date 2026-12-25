import unittest
from factorial import *
class Four(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.d=run()
    def test_ideal(self):np.testing.assert_allclose(self.d['78']['contrasts'],[.06,.033,.028,.0082])
    def test_abs(self):self.assertAlmostEqual(self.d['79']['abs_fit'][-1],-.04)
    def test_inverse(self):
        for x in [0,.01,.1,.7]:
            np.testing.assert_allclose(intercept(x,.2)@design(x,.2),[1,0,0,0],atol=1e-13)
        with self.assertRaises(ValueError):intercept(1,0)
    def test_corners(self):
        a,b=self.d['81']['range']
        l,h=self.d['81']['sample']
        self.assertTrue(a<l<0<h<b)
        v=np.array(self.d['78']['contrasts'])
        self.assertAlmostEqual(a,intercept(.12,.22)@v)
    def test_failure(self):
        self.assertAlmostEqual(self.d['82']['spurious'],.03*(.06-.0082)/.72)
        self.assertAlmostEqual(self.d['82']['correlated_bias'],.0008/.72)
    def test_cross(self):self.assertAlmostEqual(self.d['83']['consistency'],.01*.72)
    def test_interval(self):
        d=self.d['84']
        self.assertGreater(d['D'][0],0)
        self.assertLess(d['baseline'][0],0)
        self.assertGreater(d['baseline'][1],0)
        with self.assertRaises(ValueError):audit(d['table'],123,[0,.1],[0,.2])
    def test_shift(self):
        np.testing.assert_allclose(np.subtract(self.d['85']['baseline'],self.d['84']['baseline']),.008)
    def test_norm(self):self.assertAlmostEqual(self.d['86']['0.99'],39601)
    def test_register(self):np.testing.assert_allclose(self.d['87']['constant'],self.d['87']['register'],atol=1e-15)
