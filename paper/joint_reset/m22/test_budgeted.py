import unittest
from budgeted import *
class Budget(unittest.TestCase):
    @classmethod
    def setUpClass(cls): cls.r=run()
    def test_burst(self):
        self.assertGreater(self.r['48']['mean_log'],.006)
        self.assertEqual(self.r['48']['front_hits'],256)
    def test_chord(self):
        r=self.r['49']
        self.assertLess(r['flat'],r['attained_mean'])
        self.assertLessEqual(r['attained_mean'],r['chord'])
    def test_grid(self): self.assertGreaterEqual(self.r['50']['grid_min'],-1e-12)
    def test_jensen(self):
        self.assertEqual(self.r['51']['corrected_hits'],0)
        self.assertGreaterEqual(cap(40,100,10),20*log1p(lam*C/2))
    def test_cap(self):
        self.assertEqual(cap(100,100,2),cap(100,100,2,prefix=True))
        self.assertGreater(cap(10,100,2),cap(10,100,2,prefix=True))
        for args in [(10,9,1),(1,10,-1),(1,10,6)]:
            with self.assertRaises(ValueError):cap(*args)
    def test_mixture(self):
        r=self.r['53']
        self.assertEqual(r['revealed']*.5*r['mixture_probability'],2000)
        self.assertLess(r['conditional_failure_bound'],.0001)
        self.assertGreater(np.array([.5,1/6,1/3])@raw[[0,3,4]]*100000,threshold+cap(100000,2000000,2000))
    def test_frontier(self):
        r=self.r['54']
        self.assertAlmostEqual(log1p(lam*(C*r['with_TV']+.0003)),r['g'])
    def test_cost(self): self.assertLess(self.r['55']['0.1'],self.r['55']['0'])
    def test_restart(self): self.assertAlmostEqual(10*exp(-self.r['56']['ten_restarts']),.008)
    def test_block(self):
        self.assertLess(self.r['57']['block_cap'],1)
        self.assertGreater(self.r['57']['full_cap'],50)
        with self.assertRaises(ValueError):check([-1],10,0)
