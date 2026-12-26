from probe import *
import unittest
class Probe(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.d=list(run().values())
    def test_bridge(self):
        d=self.d[0]
        self.assertAlmostEqual(d['direct'],d['derived'])
        self.assertAlmostEqual(d['theta'],.001)
    def test_tight(self):
        d=self.d[1]
        self.assertAlmostEqual(d['norm'],sqrt(3)*max(d['six']))
        self.assertLess(d['max_ratio'],sqrt(3))
    def test_z(self):
        self.assertEqual(self.d[2]['Z_only'],0)
        self.assertAlmostEqual(self.d[2]['norm'],.004)
    def test_span(self):
        d=self.d[3]
        self.assertAlmostEqual(d['mismatch'],d['distance']*d['span'])
    def test_input(self):
        d=self.d[4]
        self.assertAlmostEqual(d['missing']['rho']-d['clean']['rho'],sqrt(3)*.0005)
        for m in [1,6]:
            with self.assertRaises(ValueError):budget(zeros(100,m),101,0)
        with self.assertRaises(ValueError):budget(zeros(100,2),100,0)
    def test_size(self):
        for m in (1,6):
            for e in (0,.0002):
                k=need(m,extra=e)['each']
                for n in (k-1,k):
                    self.assertEqual(sqrt(3 if m==6 else 1)*cost(n,m)+e<=.0006,n==k)
    def test_leak(self):
        self.assertAlmostEqual(self.d[6]['coherent'],sqrt(1e-6*(1-1e-6)))
        self.assertAlmostEqual(self.d[6]['incoherent'],0)
    def test_wrong_mix(self):
        self.assertAlmostEqual(self.d[7]['matched'],0)
        self.assertAlmostEqual(self.d[7]['actual'],.002)
    def test_joint(self):
        d=self.d[8]
        self.assertAlmostEqual(d['ideal']['readout']['even'][0]-d['with_floor']['readout']['even'][0],.0002)
        self.assertGreater(d['with_floor']['calibration']['rho'],.0006)
    def test_hidden(self):
        self.assertAlmostEqual(self.d[9]['hidden_signed'],self.d[9]['unseen'])
