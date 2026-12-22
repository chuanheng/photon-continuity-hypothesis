import unittest
from sequential import *

class Sequential(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d=run()
    def test_bet(self):
        self.assertAlmostEqual(fair_boundary()@score,0)
        self.assertGreater((1+stake*(score-budget(.5,1))).min(),0)
        self.assertIsNone(self.d['08']['feedback']['first'])
        self.assertLess(self.d['08']['spliced']['first'],400000)
    def test_quota(self):
        d=self.d['09']
        self.assertLess(abs(d['expected']-d['paired']['mean']),.001)
        self.assertLess(d['paired']['first'],400000)
        self.assertIsNone(d['conditional']['first'])
    def test_op(self):
        self.assertLess(self.d['10']['max_error'],1e-12)
        for p in np.linspace(.49,.51,31):
            self.assertLessEqual(best(p)[0],budget(.010001,0))
    def test_missing(self):
        self.assertLess(self.d['11']['dropped']['first'],400000)
        self.assertIsNone(self.d['11']['filled']['first'])
        for a,n in [([1,2],3),([-2],1),([1.2],1),([8],1)]:
            with self.assertRaises(ValueError): audit(a,n)
    def test_zflip(self):
        self.assertAlmostEqual(preparation(1/3),0)
        self.assertGreater(preparation(0),.007)
        self.assertLess(preparation(.5),0)
    def test_memory(self):
        self.assertAlmostEqual(max(afterpulse(0)),0)
        self.assertGreater(max(afterpulse(.1)),.0003)
    def test_side(self):
        self.assertAlmostEqual(tag(.0001)['distance'],2*sqrt(.9999*.0001))
        self.assertAlmostEqual(tag(0)['guess_gain'],0)
        self.assertAlmostEqual(tag(.5)['guess_gain'],(1-sqrt(.8))/2)
    def test_tilt(self):
        self.assertAlmostEqual(tilt(0),0)
        self.assertGreater(tilt(np.pi/180),.0009)
    def test_rare(self):
        n=self.d['16']['zero_needed']
        self.assertLess((1-tv)**n,.002)
        self.assertGreater((1-tv)**(n-1),.002)
    def test_random_audit(self):
        for s in score:
            self.assertLessEqual(.9*(score.max()-s)-.1*9*np.ptp(score),1e-12)
        self.assertGreater(1-9*stake*np.ptp(score),0)
        a=self.d['17']['ordinary']
        self.assertGreater(a['unchecked'],log(1/alpha))
        self.assertLess(a['checked'],log(1/alpha))
