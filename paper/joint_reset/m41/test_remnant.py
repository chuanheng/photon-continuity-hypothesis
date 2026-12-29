import unittest
import remnant as m
import numpy as np

class RemnantTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r=m.run()
    def test_label(self):
        p=np.array([.2,.3,.5])
        self.assertAlmostEqual(abs(np.outer(p,[.7,.3]).sum(1)-p).max(),0)
    def test_recoil(self):
        self.assertLess(self.r['v16.39']['maximum_defect'],1e-13)
        self.assertAlmostEqual(m.threshold(10,2),2.2)
    def test_angle(self):
        self.assertEqual(m.energy(10,2,0,1),0)
        self.assertLess(m.energy(10,2,.1,1),.1)
        self.assertRaises(ValueError,m.energy,10,2,-.1,0)
    def test_boost(self):
        self.assertLess(self.r['v16.41']['boost_error'],1e-15)
    def test_spin(self):
        for h in [-1,1]:
            self.assertEqual(m.balances(h,1,1),[])
            self.assertEqual(m.balances(h,1,-1),[])
    def test_many(self):
        self.assertEqual([x['count'] for x in self.r['v16.43']],[1,0,2,0,6,0,20])
    def test_external(self):
        self.assertEqual(self.r['v16.44']['required_extra_Jz'],[1,-1])
    def test_floor(self):
        for x in self.r['v16.45']:
            y=x['minimum_detuning']
            self.assertAlmostEqual(y/(y+m.threshold(1e9,2)),x['f'])
    def test_interval(self):
        self.assertLess(self.r['v16.46']['max_fraction'],1e-6)
        self.assertGreater(self.r['v16.46']['max_fraction'],1e-7)
    def test_soft(self):
        self.assertAlmostEqual(self.r['v16.47']['gap_free'][-1],1e-12,16)
