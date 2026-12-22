import unittest
from bridge import *

class TestBridge(unittest.TestCase):
    def test_mixed(self):
        self.assertGreater(stress()['min_slack'],-2e-13)
        self.assertAlmostEqual(trace_norm(root(I/2)@root(I/2)),1)
    def test_tag(self):
        v = np.array([1,0,0,1])/sqrt(2)
        self.assertAlmostEqual(v@np.kron(X,I)@v,0)
        self.assertAlmostEqual(v@np.kron(Z,Z)@v,1)
    def test_loss(self):
        self.assertAlmostEqual(branch(.999,.4,.4),.9975)
        self.assertIsNone(branch(.99,.4,.9))
        self.assertIsNone(branch(.1,0,.8))
        self.assertAlmostEqual(branch(.999,.001,.001),0)
    def test_spam(self):
        self.assertAlmostEqual(monitor(-.9998,.0002,.0005),.9991)
        self.assertEqual(monitor(.1,.2,.001),0)
        with self.assertRaises(ValueError): monitor(1.01,0,0)
    def test_sector(self):
        e=.9**2*.001/2
        with self.assertRaises(ValueError): photon(.999,.9,.001)
        self.assertAlmostEqual(photon(.89,.9,.001)*(1-e)+e,.89)
        self.assertEqual(photon(.99,2,1),0)
    def test_geodesic(self):
        d=cos((acos(B)-acos(.9998))/2)
        self.assertAlmostEqual(bridge(.9998,d,d),B)
        self.assertGreater(bridge(.9998,.99995,.99995),B)
        self.assertLess(bridge(.9998,.9997,.9997),B)
    def test_global(self):
        S=sectors([1]*3)
        self.assertAlmostEqual(np.trace(X@S.sum(0)).real,B)
        self.assertAlmostEqual((weights()*measure(S)[2]).sum(),B)
    def test_phase(self):
        S=sectors([1,-1,1])
        self.assertAlmostEqual(abs((S@X).trace(axis1=1,axis2=2)).sum(),B)
        self.assertLess(np.trace(X@S.sum(0)).real,.65)
    def test_tomography(self):
        rng=np.random.default_rng(seed)
        for _ in range(250):
            k=rng.normal(size=(3,2,3))+1j*rng.normal(size=(3,2,3))
            S=k@k.conj().transpose(0,2,1)/np.linalg.norm(k)**2
            P=measure(S)
            np.testing.assert_allclose(invert(P),S,atol=1e-13)
            self.assertLessEqual(np.trace(X@S.sum(0)).real,(weights()*P[2]).sum()+1e-13)
    def test_inconsistent(self):
        p=measure(sectors([0]*3))
        p[0,0,0]+=.01
        with self.assertRaises(ValueError): invert(p)
    def test_leak(self):
        a=adversary()
        self.assertGreater(a['raw_min'],0)
        self.assertAlmostEqual(a['virtual_min'],-.05)
    def test_statistics(self):
        sample=trials()['sample']
        z,x=np.array(sample['z']),np.array(sample['x'])
        d,b=decision(z,x)
        self.assertGreater(d,b)
        self.assertLess(d,decision(z,x,tv=.001)[1])
        with self.assertRaises(ValueError): decision(z-1,x)
        with self.assertRaises(ValueError): decision(z,x.astype(float))
