import unittest
from transfer import *

class Transfer(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r = run()
    def test_hidden(self):
        np.testing.assert_allclose(hidden(0,0),hidden(0,1))
        np.testing.assert_allclose(hidden(.2,1).mean(0),[22/75,8/75,.6])
        np.testing.assert_allclose(hidden(.2,1).sum(1),1)
    def test_projection(self):
        self.assertLess(self.r['89']['bell_error'],1e-13)
        self.assertGreater(self.r['89']['min_gap'],-1e-13)
    def test_saturation(self):
        self.assertLess(self.r['89']['edge_error'],1e-12)
        for q,w,r,s in [(.4,0,.4,.999),(.62,-.15,.75,.98),(.4,.1,.5,.91)]:
            for W in bound(q,w,r,s):
                self.assertAlmostEqual(affinity(virtual(q,w),virtual(r,W)),s)
    def test_zero(self):
        self.assertIsNone(bound(.9,.9,.1,.99))
        self.assertIsNone(bound(0,0,.4,.9))
        self.assertEqual(bound(0,0,.4,.5),[-.4,.4])
        self.assertEqual(bound(1,0,0,0),[0,0])
        with self.assertRaises(ValueError): bound(.1,.2,.4,.9)
    def test_loss(self):
        self.assertAlmostEqual(bound(.001,0,.001,cert)[1],.001)
        self.assertLess(bound(.4,0,.4,cert)[1],.08)
    def test_budget(self):
        b = residual(.001,cert)
        self.assertAlmostEqual(affinity([b,1-b],[.001,.999]),cert)
        self.assertEqual(residual(.8,.1),1)
        self.assertGreater(self.r['91']['amplitude'],.0026)
    def test_reference(self):
        self.assertEqual(self.r['92']['joint'],1)
        self.assertEqual(self.r['92']['local'],0)
        self.assertEqual(self.r['92']['corr'],[1,-1])
    def test_probe(self):
        for a,v in self.r['93'].items():
            M = v*Y
            self.assertAlmostEqual(np.trace(M@(I+cos(float(a)*pi/180)*X+sin(float(a)*pi/180)*Y)/2).real,.002)
    def test_drift(self):
        self.assertEqual(self.r['94']['end'],0)
        self.assertAlmostEqual(self.r['94']['peak'],.4*sin(.16))
    def test_pulse(self):
        self.assertLess(self.r['95']['error'],1e-12)
        self.assertLess(beam(0,0,.05),self.r['89']['threshold'])
    def test_score(self):
        c = self.r['96']['counts']
        self.assertTrue(.998<upper(c)<cert)
        self.assertEqual(upper(c,system=.04),1)
        self.assertEqual(upper([c[0],c[0]]),1)
    def test_missing(self):
        with self.assertRaises(ValueError): upper([[1,0,0],[1,0,0]])
        with self.assertRaises(ValueError): upper([[0,n,0],[0,n,0]])
    def test_quadrature(self):
        self.assertLess(self.r['97']['matched'],1e-12)
        np.testing.assert_allclose(self.r['97']['cross'],[0,.4])
