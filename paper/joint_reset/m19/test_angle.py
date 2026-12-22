import unittest
from angle import *

class Axis(unittest.TestCase):
    def test_static(self):
        self.assertAlmostEqual(fixed(a,b),np.sqrt(a*b).sum()*2)
        self.assertAlmostEqual(fixed(np.array([.8]),np.array([.2])),1)
    def test_peak(self):
        self.assertAlmostEqual(drifting(a,b,0),fixed(a,b))
        self.assertAlmostEqual(drifting(a,b,7*rad),1)
        self.assertLess(drifting(a,b,4.59*rad),.9999)
        self.assertGreater(drifting(a,b,4.60*rad),.9999)
    def test_saturation(self):
        d=run()['20']
        self.assertLess(d['saturation_error'],1e-13)
        self.assertGreater(d['min_mixture_slack'],-1e-13)
    def test_support(self):
        for d in (0,1,4,6,12,90):
            y=np.stack([a,b])@np.linalg.inv(G).T
            self.assertAlmostEqual((y*slopes(d*rad)).sum(),drifting(a,b,d*rad))
    def test_counts(self):
        self.assertGreater(observed(sample(),'fixed')['margin'],.0005)
        self.assertGreater(observed(sample(),'drift',rad)['margin'],0)
        self.assertLess(observed(sample(),'drift',2*rad)['margin'],0)
        with self.assertRaises(ValueError): observed(dict(z=[[1]*3]*2,x=[3,2]),'fixed')
    def test_power(self):
        d=power()
        self.assertLess(d['20000000'][0],100)
        self.assertGreater(d['40000000'][1],d['10000000'][1])
        self.assertGreater(d['20000000'][1],d['20000000'][2])
    def test_external_effect(self):
        d=external()['23']
        self.assertLess(d['fit'],1e-13)
        self.assertTrue(0<=min(d['eigen'])<=max(d['eigen'])<=1)
    def test_four(self):
        d=external()['24']
        np.testing.assert_allclose(d['spectrum'],[0,.5,1.5,2],atol=1e-13)
        self.assertAlmostEqual(d['conditional_W'],.83018012)
    def test_input(self):
        d=external()['25']
        self.assertGreater(d['zero'],0)
        self.assertLess(d['zero'],d['reference_only'])
    def test_precursor(self):
        d=external()['26']
        self.assertLess(d['coherent_floor'],d['mixture'])
        self.assertAlmostEqual(d['coherent_norm']**2,.03)
    def test_extensions(self):
        d=external()['27']
        self.assertEqual(d['trace_residual'],0)
        self.assertNotEqual(d['control_plus'],d['control_dephased'])
