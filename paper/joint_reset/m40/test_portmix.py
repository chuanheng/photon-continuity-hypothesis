import unittest
import portmix as p
import numpy as np

class PortTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.x=p.run()
    def test_group(self):
        self.assertLess(self.x['v16.28']['max_error'],1e-14)
    def test_cycle(self):
        np.testing.assert_allclose(p.cyclic_example(),[0,1/3],atol=1e-13)
    def test_rank(self):
        self.assertEqual(self.x['v16.30']['singular_port'],2)
        self.assertEqual(self.x['v16.30']['singular_vacuum'],4)
    def test_norm(self):
        self.assertLess(self.x['v16.31']['max_error'],1e-12)
    def test_unknown(self):
        a=p.calibration(100000,[90000,5000,5000,0],[10,99990,0])
        b=p.calibration(100000,[89000,5000,5000,1000],[10,99990,0])
        self.assertAlmostEqual(a['t']-b['t'],.04/3)
        self.assertAlmostEqual(a['s']-b['s'],.01)
        self.assertRaises(ValueError,p.calibration,2,[0,0,1,0],[0,2,0])
    def test_total(self):
        c=self.x['v16.33']
        self.assertAlmostEqual(c['ordinary'],(c['radius']+.0001)/c['gamma']+.0005)
    def test_gate(self):
        self.assertGreater(self.x['v16.34'][-1]['ordinary'],p.l.L)
        self.assertEqual(p.evaluate(**dict(p.example(),light=[0,0,1000000,0]))['ordinary'],1)
    def test_plan(self):
        x=self.x['v16.35']
        self.assertLess(x['plan_worst'],30000000)
        self.assertEqual(x['all_local'],248000000)
    def test_tag(self):
        v=np.array([1,-1,0,0,0])
        self.assertAlmostEqual(np.linalg.norm(np.full((5,5),.2)@v),0)
        self.assertAlmostEqual(np.linalg.norm(p.matrix(.63,.006,.001)@v,1)/2,.628)
    def test_slack(self):
        self.assertAlmostEqual(self.x['v16.37']['slack']*self.x['v16.33']['gamma'],self.x['v16.37']['raw_slack'])
