import unittest
import localpair as l
import numpy as np

class PairTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.x=l.run()
    def test_swap(self):
        self.assertLess(self.x['v15.78']['max_error'],1e-13)
    def test_bell(self):
        a=self.x['v15.79']
        np.testing.assert_allclose(a['same'],[.75,0,0,.25],atol=1e-14)
        np.testing.assert_allclose(a['opposite'],[.5,.25,.25,0],atol=1e-14)
    def test_frechet(self):
        self.assertAlmostEqual(l.frechet(.9,.8)[1],.3)
    def test_parity(self):
        self.assertEqual(sum(self.x['v15.81']['reported'][1:3]),0)
    def test_cp(self):
        self.assertAlmostEqual(l.upper(10,0),1-.00025**.1)
        self.assertEqual(l.upper(4,4),1)
    def test_hidden(self):
        self.assertEqual(np.ptp(self.x['v15.83']['event']),1)
    def test_span(self):
        x=self.x['v15.84']
        self.assertAlmostEqual(x['span'],x['difference'])
    def test_action(self):
        for x in self.x['v15.85']:
            self.assertLessEqual(x['attained'],x['span'])
    def test_counts(self):
        a,b,c=self.x['v15.86']
        self.assertLess(a['ordinary'],b['ordinary'])
        self.assertLess(b['ordinary'],c['ordinary'])
        self.assertRaises(ValueError,l.audit,**dict(l.example(),n=1))
    def test_margin(self):
        a=self.x['v15.87']
        self.assertGreater(a[1]['margin'],0)
        self.assertLess(a[-1]['margin'],0)
