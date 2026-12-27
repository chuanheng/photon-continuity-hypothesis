import unittest
import routing as r

class RouteTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.x=r.run()
    def test_late(self):
        self.assertAlmostEqual(self.x['v15.48']['late_alarm'],.02375)
    def test_tree(self):
        self.assertAlmostEqual(r.check_tree(),1,13)
    def test_monotone(self):
        v=[x['p'] for x in self.x['v15.50']]
        self.assertTrue(all(a<b for a,b in zip(v,v[1:])))
        self.assertRaises(ValueError,r.bound,1,0,0,.38)
    def test_jensen(self):
        self.assertGreaterEqual(self.x['v15.51']['min_gap'],0)
    def test_estimate(self):
        self.assertAlmostEqual(self.x['v15.52']['estimate'],.005)
    def test_loss(self):
        a,b=self.x['v15.52'],self.x['v15.53']
        self.assertAlmostEqual(a['interval'][0]-b['interval'][0],.0005+b['transfer']-a['transfer'])
        self.assertRaises(ValueError,r.audit,**dict(r.fixture(),n=1))
    def test_design(self):
        grid=self.x['v15.54']
        self.assertLess(grid[-1]['width'],grid[0]['width'])
    def test_search(self):
        for v in self.x['v15.55']:
            self.assertGreater(v['p'],v['fixed'])
    def test_extra(self):
        self.assertLess(self.x['v15.56'][2]['interval'][0],0)
    def test_model(self):
        a=self.x['v15.57']
        self.assertLess(a['lower'],a['matched'])
        self.assertGreater(a['upper'],a['matched'])
