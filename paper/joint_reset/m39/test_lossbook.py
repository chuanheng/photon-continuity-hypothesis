import unittest
import lossbook as l
import numpy as np

class LossTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.x=l.run()
    def test_public(self):
        self.assertAlmostEqual(self.x['v16.18']['efficiency'],.63)
    def test_vacuum(self):
        self.assertEqual(self.x['v16.19'],dict(two_bits=1.,three_bits=0.))
    def test_post(self):
        self.assertAlmostEqual(self.x['v16.20']['observed'],.126)
    def test_contraction(self):
        self.assertLess(self.x['v16.21']['max_gap'],1e-13)
        self.assertAlmostEqual(self.x['v16.21']['tight'],.3)
    def test_shift(self):
        x=self.x['v16.22']
        np.testing.assert_allclose(x['left'],x['right'])
        self.assertAlmostEqual(x['input'],.2)
    def test_score(self):
        self.assertEqual(len(l.sets),30)
        x=l.example(10000)
        self.assertAlmostEqual(l.bound(**x)['tv'],.00025)
        self.assertEqual(l.bound(**x),l.bound(**dict(x,rows=x['rows'][::-1])))
        self.assertRaises(ValueError,l.bound,**dict(x,n=10))
    def test_scale(self):
        self.assertAlmostEqual(l.plan(.5)/l.plan(1),4,5)
        self.assertEqual(l.bound(**dict(l.example(),eta=0))['ordinary'],1)
    def test_floor(self):
        self.assertIsNone(l.plan(.63,.0007))
    def test_limit(self):
        a,b,c=self.x['v16.23']
        self.assertLess(b['ordinary'],l.L)
        self.assertGreater(c['ordinary'],l.L)
    def test_signal(self):
        p=np.array([1,0,0,0,1])/np.sqrt(2)
        q=p.copy()
        q[0]*=-1
        self.assertAlmostEqual(abs(p@q),0)
        self.assertAlmostEqual(l.tv(p*p,q*q),0)
