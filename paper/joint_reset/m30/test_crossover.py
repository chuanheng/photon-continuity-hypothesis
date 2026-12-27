import unittest
import crossover as c

class CrossTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r=c.run()
    def test_identity(self):
        self.assertLess(self.r['v15.28']['error'],1e-14)
    def test_reverse(self):
        self.assertAlmostEqual((.025-self.r['v15.29']['reverse'])/2,.005)
    def test_counts(self):
        x=self.r['v15.30']
        a,b=x['full']['theta'][0]
        u,v=x['unknown'][0]
        self.assertAlmostEqual(a-u,.0005)
        self.assertEqual(v,b)
        self.assertRaises(ValueError,c.audit,c.example(),1,0)
    def test_tag(self):
        x=self.r['v15.31']
        self.assertEqual(x['main_A'][::3],x['main_B'][::3])
        self.assertAlmostEqual(x['targets'][0]-x['targets'][1],.004)
    def test_corner(self):
        self.assertAlmostEqual(c.compatible(.025,.105,.09,.004)[1],.009)
        self.assertAlmostEqual(c.compatible(0,0,1,.1)[1],.5)
    def test_parity(self):
        self.assertEqual(self.r['v15.33']['even'],[1,0])
        self.assertEqual(self.r['v15.33']['marginal'],[0,0])
    def test_pure(self):
        import numpy as np
        p=4e-8
        v=np.sqrt([1-p,p])
        self.assertAlmostEqual(np.linalg.norm(np.outer(v,v)-np.diag([1,0]),ord='nuc')/2,.0002)
    def test_zero(self):
        for x in self.r['v15.35']:
            p=4e-8 if x['coherent'] else .0002
            self.assertLessEqual(x['upper'],p)
            self.assertGreater(c.null_upper(x['n']-1,.8),p)
    def test_risk(self):
        a,b=self.r['v15.36']['theta']
        self.assertLess((b-a)/2,.0006)
        self.assertAlmostEqual((a+b)/2,.005)
    def test_ordinary(self):
        x=self.r['v15.37']
        a,b=x['certified']
        self.assertLess(a,c.theta(x['ordinary']))
        self.assertGreater(b,c.theta(x['ordinary']))
