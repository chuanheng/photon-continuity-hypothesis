import unittest
from pathlib import Path
import csv
import json
import tempfile
from math import exp
import numpy as np
import witness as w
import challenge as c


class Proof(unittest.TestCase):
    def test_circle(self):
        self.assertEqual(w.C**2+w.S**2,1)
        self.assertEqual(w.V**2+w.W**2,1)

    def test_psd(self):
        for j in range(2):
            for m in w.RATE:
                self.assertTrue(0<w.P[j]<1)
                self.assertGreaterEqual(w.P[j]*(1-w.P[j]),w.ty(m,j,1)**2)
        self.assertEqual(w.P[1]*(1-w.P[1]),w.Y**2)

    def test_operator_identity(self):
        for j in range(2):
            for t,l in w.LABELS:
                def block(m):
                    return [sum(w.kernel(m,i,l)*x/4 for i,x in enumerate(diag))
                            for diag in [(w.P[j],)*2,(1-w.P[j],)*2,
                                         tuple(t*w.ty(m,j,i) for i in (0,1))]]
                self.assertEqual(block('A'),block('B'))

    def test_laws(self):
        for j in range(2):
            for b in 'QXY':
                for m in w.RATE:
                    self.assertEqual(sum(w.latent(m,j,b)),1)
                    self.assertGreaterEqual(min(w.latent(m,j,b)),0)
                self.assertEqual(w.observed('A',j,b),w.observed('B',j,b))

    def test_independent_born(self):
        for m in w.RATE:
            total=0
            for j in range(2):
                for t,i in w.LABELS:
                    z=1j*t*float(w.ty(m,j,i))
                    p=float(w.P[j])
                    rho=np.array([[1-p,z.conjugate()],[z,p]])
                    a,b=2*np.arctan(1/20),2*np.arctan(1/23)
                    ket=np.array([np.sin(a/2),np.exp(1j*t*i*b)*np.cos(a/2)])
                    value=np.vdot(ket,rho@ket)
                    self.assertLess(abs(value-float(w.event(m,j,i))),1e-16)
                    total+=(-1)**j*value/4
            self.assertLess(abs(total-float(w.contrast(m))),1e-16)

    def test_threshold(self):
        self.assertGreater(w.contrast('A'),w.TAU)
        self.assertLess(w.contrast('B'),w.TAU)
        self.assertEqual(w.contrast('A')-w.contrast('B'),w.Y*w.S*w.W/2)

    def test_positive_control(self):
        self.assertEqual(w.mismatch('A'),w.F(501,2000))
        self.assertEqual(w.mismatch('B'),w.ERROR)
        self.assertLess(w.monitor()['all_panels_union'],.01)
        self.assertLess(2*w.tail(64,43,w.F(1,2)),.01)
        self.assertGreater(2*w.tail(64,42,w.F(1,2)),.01)

    def test_binomial_plan(self):
        from scipy.stats import binom
        plan=w.qualification()
        self.assertAlmostEqual(binom.cdf(9,20000,.001),plan['cell_false_accept'],13)
        self.assertAlmostEqual(binom.sf(9,20000,.0002),plan['cell_false_reject'],13)
        self.assertLess(plan['cell_false_accept'],.05/8)
        self.assertGreater(plan['family_power_lower'],.90)

    def test_optical_design(self):
        r=w.monitor()
        bound=lambda n:exp(-n*r['min_signed_mean']**2/2)
        self.assertLessEqual(bound(r['detected_events']),.001)
        self.assertGreater(bound(r['detected_events']-1),.001)


class Exchange(unittest.TestCase):
    def setUp(self):
        folder=tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root=Path(folder.name)
        self.key=dict(labels='AB'*32,seed='132840',numpy=np.__version__)
        self.pub,self.priv=self.root/'first',self.root/'other'
        self.pub.mkdir()
        self.priv.mkdir()
        for name,data in c.build(self.key).items():
            ((self.pub if name in c.PUBLIC else self.priv)/name).write_bytes(data)

    def test_replay(self):
        self.assertEqual(c.verify(self.pub,self.priv),self.key['labels'])
        for name in c.PUBLIC:
            self.assertEqual((self.pub/name).read_bytes(),c.build(self.key)[name])

    def test_scoring(self):
        path=self.root/'test.csv'
        path.write_bytes(c.classify(self.pub,self.priv/'monitor.csv'))
        self.assertGreaterEqual(c.score(self.key['labels'],path)['correct'],62)
        with self.assertRaises(ValueError):
            c.score(self.key['labels'],self.pub/'response.csv')
        path.write_bytes(path.read_bytes().replace(b'R02',b'R01'))
        with self.assertRaises(ValueError):
            c.score(self.key['labels'],path)

    def test_tampering(self):
        (self.priv/'monitor.csv').write_bytes(b'changed')
        with self.assertRaises(ValueError):
            c.verify(self.pub,self.priv)
        with self.assertRaises(ValueError):
            c.classify(self.pub,self.priv/'monitor.csv')

    def test_public_budget(self):
        pub=Path(__file__).parent/'blind'
        manifest=json.loads((pub/'commitment.json').read_bytes())
        for name in ('calibration.csv','response.csv'):
            self.assertEqual(c.digest((pub/name).read_bytes()),manifest[name])
        with (pub/'calibration.csv').open() as f:
            rows=list(csv.DictReader(f))
        self.assertEqual(len(rows),64*24)
        for idx in range(0,len(rows),4):
            part=rows[idx:idx+4]
            self.assertEqual(sum(int(r['plus'])+int(r['minus']) for r in part),4000)
            self.assertEqual([(int(r['direction']),int(r['logged'])) for r in part],list(w.LABELS))
            for r in part:
                self.assertEqual((r['panel'],int(r['history']),r['basis']),
                                 (c.IDS[idx//24],idx//12%2,'QXY'[idx//4%3]))

    def test_integration(self):
        from pairing_m33 import check
        row=check(.5,.0002)
        self.assertLess(row['lower'],.005)
        self.assertGreater(row['upper'],.005)
        self.assertLess(row['max_relogging_error'],1e-14)
