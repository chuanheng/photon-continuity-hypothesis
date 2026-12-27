import unittest
import timing as t

class TimingTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.x=t.run()
    def test_time(self):
        self.assertEqual(self.x['v15.58'],[3,0,-2])
        self.assertRaises(ValueError,t.margin,1,1,-1,0,0)
    def test_preview(self):
        self.assertAlmostEqual(self.x['v15.59']['tv'],.375)
    def test_tv(self):
        self.assertAlmostEqual(self.x['v15.60']['shift'],.004/.75)
        self.assertLessEqual(self.x['v15.60']['max_gap'],1e-12)
    def test_arm(self):
        self.assertEqual(t.probability(0,.0625,.0625,0),1)
    def test_recovery(self):
        self.assertEqual(t.audit()['interval'],t.R.audit(**t.R.fixture())['interval'])
    def test_relative(self):
        self.assertAlmostEqual(t.probability(.09,.1,0,.1),.1)
        self.assertRaises(ValueError,t.audit,0,1)
    def test_root(self):
        a,b=t.threshold()
        self.assertGreater(t.audit(a)['interval'][0],0)
        self.assertLessEqual(t.audit(b)['interval'][0],0)
    def test_electronics(self):
        self.assertAlmostEqual(t.audit(1e-5)['interval'][0]-t.audit(1e-5,extra=.003)['interval'][0],.003)
    def test_uncertified(self):
        self.assertLess(self.x['v15.66']['clock_only']['interval'][0],0)
    def test_ordinary(self):
        x=self.x['v15.67']
        self.assertLess(x['interval'][0],x['theta'])
        self.assertGreater(x['interval'][1],x['theta'])
