import unittest
import overlap as o

class OverlapTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.x=o.run()
    def test_fit(self):
        self.assertAlmostEqual(self.x['v15.68']['phase_deg'],39.4,delta=.3)
    def test_hidden(self):
        self.assertEqual(self.x['v15.69']['ordinary_D'],1)
    def test_product(self):
        self.assertAlmostEqual(o.cap(.125,True),.5)
        self.assertRaises(ValueError,o.cap,-1)
    def test_random(self):
        self.assertLess(self.x['v15.71']['max_gap'],1e-13)
    def test_attain(self):
        for q in [0,1e-6,.1,.5]:
            self.assertAlmostEqual(o.witness(q)['D'],o.cap(q))
            self.assertAlmostEqual(o.witness(q)['q'],q)
    def test_mixed(self):
        self.assertAlmostEqual(o.cap(.25),3**.5/2)
        self.assertEqual(o.cap(.8),1.)
    def test_inverse(self):
        for p in [True,False]:
            n=o.needed(.002,.8,p)
            self.assertLess(o.audit(n,.8,0,p)['ordinary'],.002)
            self.assertGreaterEqual(o.audit(n-1,.8,0,p)['ordinary'],.002)
    def test_zero(self):
        self.assertLess(o.audit(10000000,.8,0)['q'],o.audit(6000000,.8,0)['q'])
        self.assertRaises(ValueError,o.audit,0,.8,0)
    def test_transfer(self):
        x=self.x['v15.76']
        self.assertGreater(x[1]['gap'],0)
        self.assertLess(x[2]['gap'],0)
    def test_threshold(self):
        x=self.x['v15.77']
        self.assertLess(o.audit(x['required'],.8,.0005)['ordinary'],x['main_lower'])
