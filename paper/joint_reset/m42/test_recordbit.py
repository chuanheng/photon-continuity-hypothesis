import unittest
import recordbit as r
import numpy as np

class BitTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.x=r.run()
    def test_label(self):
        self.assertAlmostEqual(r.dilation(.5)['S'],2*np.sqrt(2))
    def test_dilation(self):
        for p in [.5,.7,.95,1]:
            self.assertAlmostEqual(r.dilation(p)['p'],p)
            self.assertAlmostEqual(r.dilation(p)['S'],r.limit(p))
    def test_equality(self):
        self.assertLess(self.x['v16.50']['max_abs_residual'],1e-12)
    def test_inverse(self):
        for p in [.5,.8,.95,1]:
            self.assertAlmostEqual(r.guess(r.limit(p)),p)
        self.assertRaises(ValueError,r.guess,3)
    def test_summary(self):
        x=self.x['v16.52']
        self.assertLess(x['center'],x['minus_one'])
        self.assertLess(x['minus_one'],x['minus_two'])
    def test_loss(self):
        self.assertAlmostEqual(self.x['v16.53'][3]['ceiling'],r.limit(.95))
    def test_selected(self):
        # Local hidden instructions pick one input pair to accept.
        table=[]
        for i in range(4):
            table.append([int(i==j) for j in range(4)])
        self.assertAlmostEqual(np.mean(table),.25)
        self.assertAlmostEqual(np.sum(np.mean(table,0)),1)
    def test_classical(self):
        self.assertLess(self.x['v16.55']['gap'],1e-14)
    def test_signed(self):
        self.assertAlmostEqual(r.test(**r.demo())['worst_score'],2.38)
        d=r.demo()
        d['rows'][0]=[7875,2025,100]
        self.assertAlmostEqual(r.test(**d)['worst_score'],2.36)
        self.assertRaises(ValueError,r.test,1,d['rows'],.95)
    def test_no_floor(self):
        self.assertGreater(r.limit(.5)-r.limit(.95),0)
        self.assertAlmostEqual(r.limit(.50000001),r.limit(.5),13)
