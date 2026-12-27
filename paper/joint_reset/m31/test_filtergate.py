import unittest
import filtergate as f
import numpy as np

class FilterTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r=f.run()
    def test_dark(self):
        self.assertAlmostEqual(self.r['v15.38']['floor'],0)
    def test_mix(self):
        self.assertAlmostEqual(self.r['v15.39'][2]['eta'],.38)
        self.assertRaises(ValueError,f.floor,[[0,1],[1,0]])
    def test_cancel(self):
        self.assertAlmostEqual(self.r['v15.40']['alarm'],0)
    def test_binomial(self):
        self.assertAlmostEqual(f.upper(30,0),1-.00025**(1/30))
        self.assertEqual(f.upper(10,3,7),1)
        self.assertRaises(ValueError,f.upper,10,6,5)
    def test_background(self):
        a,b=self.r['v15.42']
        self.assertGreater(a['p'],b['p'])
        self.assertRaises(ValueError,f.audit,1000,0,0,.5,1,.5)
    def test_trace(self):
        self.assertLess(self.r['v15.43']['max_error'],1e-13)
    def test_loss(self):
        self.assertEqual(f.distance(.25,0),.25)
        self.assertEqual(f.distance(.25,1),.5)
    def test_inverse(self):
        for x in self.r['v15.45']:
            self.assertAlmostEqual(f.distance(x['pmax'],x['t']),.0002)
    def test_blind(self):
        self.assertEqual(self.r['v15.46'][-1]['error'],1)
    def test_transfer(self):
        x,y,z=self.r['v15.47']
        self.assertAlmostEqual(y['error']-x['error'],.0001)
        self.assertEqual(z['error'],1)
