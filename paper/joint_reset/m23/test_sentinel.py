import unittest
from sentinel import *
class Sentinel(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.r=run()
    def test_conversion(self):
        s=self.r['58']
        self.assertAlmostEqual(.5+s['converted'],s['guessed'])
        self.assertLess(s['design_log'],s['uniform_cost'])
    def test_copy(self):
        self.assertEqual(self.r['59']['copy'],1.)
        self.assertLess(abs(self.r['59']['independent']-.5),.01)
    def test_inverse(self):
        self.assertEqual(upper(10,0,0),10)
        self.assertEqual(upper(10,10,5),5)
        for k in (0,1,5,10):
            u=upper(N,10000,k)
            self.assertGreaterEqual(hypergeom.cdf(k,N,u,10000),risk)
            self.assertLess(hypergeom.cdf(k,N,u+1,10000),risk)
    def test_minimal(self):
        d=self.r['61']
        self.assertGreater(d['at_limit'],0)
        self.assertLess(d['next_margin'],0)
        m=d['min_draw']
        K=d['max_flagged']+1
        for i in [m-1,m]:
            self.assertEqual(1000*comb(N-i,K)<comb(N,K),i==m)
    def test_cluster(self):
        self.assertLess(self.r['62']['uniform_miss'],1e-8)
        self.assertGreater(self.r['62']['systematic_miss'],.9)
    def test_detection(self):
        self.assertEqual(tail0(N,10,30,0),1.)
        self.assertAlmostEqual(tail0(6,2,2,.5),(6+8*.5+.25)/15)
        self.assertGreater(self.r['63']['0.95'],risk)
    def test_common(self):
        self.assertGreater(self.r['64']['common'],.05)
    def test_blind(self):
        self.assertGreater(self.r['65']['1000']['upper'],self.r['61']['max_flagged'])
        self.assertLess(self.r['65']['500']['upper'],self.r['61']['max_flagged'])
    def test_input(self):
        for ids,flags in [([1,1],[]),([2],[1]),([True],[]),([8],[])]:
            with self.assertRaises(ValueError):report(6,ids,flags)
        self.assertLess(self.r['66']['audit']['margin'],0)
    def test_coverage(self):
        r=self.r['67']
        self.assertLessEqual(r['exact_max'],.05)
        self.assertLess(abs(r['misses']-r['theory']*r['runs']),40)
    def test_external(self):
        import switch_check
        c=np.zeros((4,17))
        c[:,12:14]=[[498,479],[20,10],[6,22],[1,2]]
        p=c[:,:14].copy()
        p[:,12:]/=1038
        self.assertEqual(switch_check.tables(c,p)['first'],1038)
        p[0,13]=0
        with self.assertRaises(ValueError):switch_check.tables(c,p)
