import unittest
from joint import *
class Joint(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.r=run()
    def test_raw(self):
        d=self.r['68']
        self.assertAlmostEqual(d['Fminus1']['mean'][2],-.013927622,8)
        self.assertAlmostEqual(d['kappa']['mean'][1],-.004323527,8)
    def test_ideal(self):
        a=np.exp(1j*np.array([0,.4,1.2]))
        r=[abs(sum(a[i] for i in range(3) if j>>i&1))**2+1 for j in range(8)]
        np.testing.assert_allclose(peres(np.array(r)[None,:,None]),0,atol=1e-13)
        with self.assertRaises(ValueError):peres(np.zeros((1,8,1)))
    def test_shift(self):
        d=self.r['69']['thermal']
        self.assertEqual(len(d),6)
        self.assertAlmostEqual(d['B_from_C']['mean'],-28.8625125,5)
    def test_positions(self):
        self.assertEqual(self.r['70']['n'],172)
        self.assertAlmostEqual(self.r['70']['slope'],-7.47617e-6,10)
    def test_loop(self):
        self.assertAlmostEqual(self.r['71']['mass'],.225/.55)
        self.assertAlmostEqual(loop(10)/loop(9),.45)
        self.assertEqual(loop(1,0),0)
    def test_spin(self):
        self.assertAlmostEqual(spin(33.2),.76/exp(1))
        self.assertEqual(spin(42,F=.5),0)
    def test_budget(self):
        d=self.r['73']
        self.assertEqual(d['joint_TV'],1)
        self.assertEqual(*d['marginal'])
        self.assertAlmostEqual(d['coherent_gap'],2*sqrt(1e-6*(1-1e-6)))
        self.assertLess(d['coherent_gap'],bound(1e-6,1e-6))
        with self.assertRaises(ValueError):bound(-1,0)
    def test_alias(self):
        d=self.r['74']
        self.assertEqual(*d['visible'])
        self.assertEqual(d['visible'][0][2],6528319675)
        self.assertAlmostEqual(d['rates'][0],2*d['rates'][1])
    def test_missing(self):
        t=self.r['75']
        self.assertAlmostEqual(t['gap'],.0075)
        with self.assertRaises(ValueError):audit(t['records'],999999,.003)
        self.assertAlmostEqual(audit([[50,0,0,0,50],[0,50,0,0,50]],100,0)['gap'],0)
    def test_power(self):
        n=self.r['76']['per_arm_for_01']
        for x in [n,n-1]:
            self.assertEqual(.003+(sqrt(log(250))+sqrt(log(10)))/sqrt(x)<=.01,x==n)
    def test_channel(self):
        np.testing.assert_allclose(self.r['77']['signal'],self.r['77']['ordinary_alias'],atol=1e-14)
        self.assertEqual(ordinary(0),0)
