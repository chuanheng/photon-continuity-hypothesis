import unittest
import numpy as np
from angles_m24 import (A0,A1,B,CAP,H,Q,R,TARGET,U,V,W,X,Y,contrast,direct,
                        drift_witness,effect,formula,robust,study,threshold,witness)


class AngleChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.out = study()

    def test_effect(self):
        for t in [-1,1]:
            e = effect(A1,B,t)
            np.testing.assert_allclose(e@e,e,atol=1e-14)
            self.assertAlmostEqual(np.trace(e).real,1.)

    def test_witness(self):
        for w in [None,W,0,.10,H]:
            rows = witness(w)
            for group in rows:
                for r in group:
                    self.assertGreaterEqual(np.linalg.eigvalsh(r)[0],-1e-13)
                    self.assertAlmostEqual(np.trace(r).real,1.)
                    self.assertLessEqual(np.trace(Q@r).real,CAP)
            d = np.array(rows)[0]-np.array(rows)[1]
            self.assertAlmostEqual(np.trace(Q@d.mean(axis=0)).real,U)
            self.assertAlmostEqual(np.trace(X@d.mean(axis=0)).real/2,V)
            self.assertAlmostEqual(np.trace(Y@d.mean(axis=0)).real/2,0.)
            self.assertAlmostEqual(np.trace(Y@(d[1]-d[0])).real/4,
                                   H if w is None else w)
            self.assertAlmostEqual(contrast(rows,A1,B),formula(A1,B,w))

    def test_phase_limit(self):
        p = np.deg2rad(threshold()['phase_degrees'])
        self.assertAlmostEqual(formula(A1,p),TARGET)
        self.assertLess(formula(A1,p-1e-5),TARGET)
        self.assertGreater(formula(A1,p+1e-5),TARGET)

    def test_tag_limit(self):
        w = threshold()['signed_y']
        self.assertAlmostEqual(robust(w),TARGET)
        self.assertGreater(robust(w+.001),TARGET)
        self.assertLess(robust(w-.001),TARGET)

    def test_interior_phase(self):
        w = .0004
        self.assertGreater(robust(w),formula(A1,B,w))
        self.assertGreater(robust(w),formula(A1,0,w))

    def test_relabel(self):
        rows = witness()
        self.assertAlmostEqual(contrast([g[::-1] for g in rows],A1,B),
            U*np.cos(A1)+np.sin(A1)*(V*np.cos(B)-H*np.sin(B)))

    def test_grid(self):
        for mode,w in [('pooled',None),('paired',W)]:
            diff=robust(w)-self.out['sample_max'][mode]
            self.assertGreaterEqual(diff,0)
            self.assertLess(diff,1e-5)

    def test_optimizers(self):
        cases = self.out['cases']
        for d in cases.values():
            self.assertLess(abs(d['SCS']['value']-d['CLARABEL']['value']),1e-7)
            for solver in ('SCS','CLARABEL'):
                self.assertLess(d[solver]['max_violation'],1e-7)
                if d['exact'] is not None:
                    self.assertAlmostEqual(d[solver]['value'],d['exact'],delta=1e-7)

    def test_angle_counterexample(self):
        ds = []
        for a in (A0,A1):
            r,s = drift_witness(a)
            for z in r+s:
                self.assertGreaterEqual(np.linalg.eigvalsh(z)[0],0.)
            ds.append(r[0]-s[0])
        self.assertAlmostEqual(np.trace(X@(ds[0]+ds[1])).real,0.)
        self.assertGreater(self.out['drift_witness'],TARGET)
        self.assertLess(self.out['drift_witness'],
                        self.out['cases']['varying_pooled_pair']['SCS']['value'])
        self.assertLess(self.out['cases']['varying_stratified']['exact'],TARGET)

    def test_same_shots(self):
        d = self.out['calibration']
        k = np.array(d['counts'])
        n = d['n_per_basis_history']
        r = d['radius']
        self.assertAlmostEqual(16*np.exp(-2*n*r*r),d['alpha'])
        a,b = k[:,:,2]
        stat = abs((a[1]-a[0])-(b[1]-b[0]))/n+2*r
        self.assertAlmostEqual(stat,d['upper']['signed_y'])
        self.assertLess(stat,W)
        self.assertTrue(d['pass_all'])

    def test_domain(self):
        with self.assertRaises(ValueError):
            formula(A1+.01,B)
        with self.assertRaises(ValueError):
            robust(-1)

    def test_polar_budget(self):
        rad = np.deg2rad(threshold()['sufficient_polar_radius_deg'])
        slope = np.sin(A1)+2*np.sqrt(CAP*(1-CAP))
        self.assertAlmostEqual(robust(W)+slope*rad,TARGET)
        self.assertGreater(rad,np.deg2rad(.16))
        self.assertLess(rad,np.deg2rad(.17))
        for a in (A0,A1):
            rows = drift_witness(a)
            for t in (0.,.5,1.):
                center = (1-t)*A0+t*A1
                self.assertLessEqual(abs(contrast(rows,a,B)-contrast(rows,center,B)),
                                     slope*abs(a-center)+1e-14)
