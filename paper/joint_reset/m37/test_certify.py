import unittest
import numpy as np
import certify as c

class CalibrationTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.x=c.run()
    def test_span(self):
        self.assertLessEqual(self.x['v15.98']['max_violation'],1e-12)
        self.assertEqual(c.metrics(c.P),[0.,0.])
    def test_tight(self):
        for row in self.x['v15.99']:
            self.assertAlmostEqual(row['span']**2,8*row['error'],13)
    def test_phase(self):
        self.assertAlmostEqual(self.x['v16.00']['real_shift'],np.sin(.002)/2)
        self.assertAlmostEqual(self.x['v16.00']['phase_blind'],0)
    def test_missing(self):
        self.assertEqual(c.audit(**c.demo(unknown=1)),c.audit(**c.demo(wrong=1)))
        self.assertAlmostEqual(c.upper(100,0),1-(1/8000)**.01)
        self.assertRaises(ValueError,c.audit,**c.demo(unknown=-1))
    def test_drift(self):
        a,b,d=self.x['v16.02']
        self.assertAlmostEqual(d['span']-a['span'],.0002)
        self.assertGreater(b['span'],a['span'])
    def test_plan(self):
        p=c.plan()
        self.assertLessEqual(c.audit(**c.demo())['ordinary'],c.L)
        self.assertGreater(c.audit(**c.demo(wrong=1))['ordinary'],c.L)
        self.assertEqual(p['total'],p['N']+2*p['n'])
    def test_pool(self):
        self.assertEqual(c.plan()['separate'],1137658740)
        self.assertLess(c.plan()['pooled'],c.plan()['separate'])
    def test_pass(self):
        for row in self.x['v16.05']:
            self.assertAlmostEqual(row['one_group']**4,row['four_independent'])
    def test_tags(self):
        self.assertEqual(self.x['v16.06']['uncertified']['ordinary'],1)
    def test_budget(self):
        self.assertGreater(c.plan(c.D-.001)['total'],c.plan()['total'])
        self.assertRaises(ValueError,c.plan,0)
