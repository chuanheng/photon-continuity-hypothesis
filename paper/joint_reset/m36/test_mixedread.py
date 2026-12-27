import unittest
import mixedread as m
import numpy as np

class MixedTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.x=m.run()
    def test_equal(self):
        self.assertAlmostEqual((1-np.trace(m.state({})@m.state({})))/2,.375)
    def test_purity(self):
        v=self.x['v15.89']
        self.assertAlmostEqual(v['hs2'],v['D']**2)
    def test_rate(self):
        self.assertAlmostEqual(m.swap_bound(16,[.375]*3)*2,m.swap_bound(1,[.375]*3))
    def test_trace(self):
        self.assertLessEqual(self.x['v15.91']['worst'],1e-13)
    def test_omitted(self):
        self.assertAlmostEqual(self.x['v15.92']['invisible'],0)
        self.assertAlmostEqual(self.x['v15.92']['ZZ'],.01)
    def test_counts(self):
        self.assertRaises(ValueError,m.audit,**dict(m.example(),n=1))
        self.assertAlmostEqual(self.x['v15.93']['local'],np.sqrt(15*np.log(120000)/1e8))
    def test_missing(self):
        a,b,c=self.x['v15.94']
        self.assertAlmostEqual(b['local']-a['local'],.0001)
        self.assertGreater(c['ordinary'],.002650825)
    def test_cost(self):
        x=self.x['v15.95']
        for mode,k,j in [('full','full_slots',30),('ZZ','zz_slots',2)]:
            n=x[k]//j
            r=np.sqrt(j/2*np.log(4000*j))
            self.assertLessEqual(r/np.sqrt(n),x['budget'])
            self.assertGreater(r/np.sqrt(n-1),x['budget'])
    def test_basis(self):
        self.assertAlmostEqual(self.x['v15.96']['ZZ'],0)
        self.assertAlmostEqual(self.x['v15.96']['XX'],1)
    def test_margin(self):
        x=self.x['v15.97']
        self.assertGreater(x['zz_margin'],x['full_margin'])
        self.assertGreater(x['full_margin'],0)
        self.assertEqual(x['correlated'],dict(q=[.5]*3,naive=0.,actual=1.))
