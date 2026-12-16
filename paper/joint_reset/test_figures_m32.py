import csv
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
import figures_m32 as figs
from proof_m31 import run


class DiagramChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.tmp.cleanup)
        cls.root = Path(cls.tmp.name)
        cls.out = run()
        cls.figures = figs.export(cls.out,cls.root)

    def test_readout(self):
        joint=figs.parity()
        for axis in (1,2):
            np.testing.assert_allclose(joint.sum(axis=axis),.5)
        np.testing.assert_allclose(joint[:,0,0]+joint[:,1,1],[1.,0.])

    def test_coherence(self):
        for q,y in figs.curves():
            p=[(np.sqrt(1-q)+s*np.sqrt(q))**2/2 for s in [1,-1]]
            self.assertAlmostEqual(y,p[0]-p[1])

    def test_phase_curves(self):
        data = figs.envelopes()
        self.assertEqual(data.shape,(101,3))
        self.assertTrue(np.all(np.diff(data,axis=0)>=-1e-14))
        self.assertAlmostEqual(data[0,1],data[0,2])
        self.assertAlmostEqual(data[-1,2],self.out['attained'])
        self.assertTrue(np.all(data[:,1] <= data[:,2]+1e-14))

    def test_counterexample(self):
        a,b,c=figs.comparisons(self.out)
        self.assertLess(a,b)
        self.assertLess(b,.005)
        self.assertGreater(c,.005)
        self.assertAlmostEqual(self.out['matching_calibration_error'],0.)

    def test_export(self):
        self.assertEqual(len(self.figures),6)
        for i in range(1,7):
            root=ET.parse(self.root/f'fig{i}.svg').getroot()
            self.assertIn(f'FIG. {i} ',''.join(root.itertext()))
        self.assertTrue((self.root/'figures.pdf').read_bytes().startswith(b'%PDF-'))

    def test_csv(self):
        with (self.root/'data.csv').open() as src:
            rows=list(csv.DictReader(src))
        self.assertEqual(len(rows),320)
        self.assertTrue(all(np.isfinite(float(r['probability_units'])) for r in rows))
        for row in rows[-6:]:
            self.assertAlmostEqual(float(row['probability_units']),
                self.out['socp'][row['input']][row['series']]['value']-self.out['formula']['bound'])
