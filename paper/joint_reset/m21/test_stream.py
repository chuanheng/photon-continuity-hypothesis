import unittest
from stream import *

class Stream(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r=run()
    def test_parser(self):
        self.assertEqual(self.r['38']['codes'],[0,10,2,3,1,8])
        with self.assertRaises(ValueError):parse(Path(__file__).parents[1]/'m20/fixture.csv',7)
    def test_delete(self):
        l=plan()[1]
        self.assertEqual(l[1],l[2])
        np.testing.assert_allclose(l[9:],np.minimum(l[3:6],l[6:9]))
        self.assertLess(self.r['39']['ordinary_factor'],1)
    def test_operator(self):
        self.assertAlmostEqual(*self.r['40'].values(),places=13)
        for a in [0,1,3,30,90]:
            self.assertAlmostEqual(max(support(.5,a)),0,places=13)
    def test_convex(self):
        for a in [0,1,5,45]:
            b=plan(a,.05,0)[0]
            for p in np.linspace(.45,.55,51):
                self.assertLessEqual(max(support(p,a)),b)
    def test_order(self):
        x,y=self.r['42']['order']
        self.assertAlmostEqual(x['end'],y['end'])
        self.assertEqual(x['first'],179)
        self.assertIsNone(y['first'])
        for a in [[-1],[12],[.5],[]]:
            with self.assertRaises(ValueError):audit(a,1)
    def test_stake(self):
        self.assertEqual(max(self.r['43'],key=self.r['43'].get),'0.16')
        for s in [0,.5]:
            with self.assertRaises(ValueError):plan(stake=s)
    def test_loss(self):
        r=self.r['44']
        self.assertAlmostEqual(r['clean']-r['loss'],r['X']+r['Z'])
    def test_paths(self):
        for key,ref in [('splice','clean'),('loss','loss')]:
            v=self.r['45'][key]
            self.assertLess(abs(v['mean_end']-400000*self.r['44'][ref]),6*v['se'])
    def test_angle(self):
        self.assertGreater(self.r['46']['2'],0)
        self.assertLess(self.r['46']['3'],0)
    def test_leak(self):
        self.assertGreater(self.r['47']['physical_leak'],.006)
        self.assertLess(plan(eps=.5)[1][0]+plan(eps=.5)[1][3:6]@D[:,1],0)
