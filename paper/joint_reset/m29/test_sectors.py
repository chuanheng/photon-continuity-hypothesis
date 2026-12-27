import unittest
import sectors as s
import numpy as np

class SectorTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r=s.run()
    def test_identity(self):
        x=self.r['v15.18']
        self.assertAlmostEqual(x['main']-x['bias'],x['theta'])
    def test_cost(self):
        self.assertEqual(s.slots(6,True)['total'],8068647312)
        self.assertEqual(s.slots(1,True)['total'],368624432)
    def test_vacuum(self):
        self.assertAlmostEqual(self.r['v15.20']['calibrated'],.00020998)
        self.assertRaises(ValueError,s.sectors,[.9,.2,0],0,0,0)
    def test_mode(self):
        self.assertAlmostEqual(self.r['v15.21']['contrast'],.001999999,12)
    def test_sharp(self):
        self.assertLess(self.r['v15.22']['max_attainment_error'],2e-14)
        for a in [0,.2,1]:
            for p in [0,.1,.4,.5,.99,1]:
                A=s.witness(p,a)
                self.assertAlmostEqual(A[0,0],a)
                self.assertLessEqual(np.linalg.norm(A,2),1+1e-14)
    def test_scan(self):
        for row in self.r['v15.23']:
            self.assertGreater(row['coherent'],row['mixed'])
    def test_inverse(self):
        for a in [0,.0002,.0006]:
            for c in [True,False]:
                self.assertAlmostEqual(s.bound(s.limit(.0006,a,c),a,c),.0006,14)
    def test_phase(self):
        for k in range(2,8):
            for d in range(10):
                self.assertAlmostEqual(s.phase(k,d),float(d%k==0))
    def test_joint(self):
        lo,hi=self.r['v15.26']
        self.assertLess(lo['total'],.0006)
        self.assertGreater(hi['total'],.0006)
    def test_missing(self):
        a,b=self.r['v15.27']
        self.assertAlmostEqual(b[1]-a[1],.0001)
        self.assertEqual(a[0],b[0])
        self.assertRaises(ValueError,s.direct,[[[0,0,1]]*2]*2,2,0)
