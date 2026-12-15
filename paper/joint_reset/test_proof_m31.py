import unittest
import numpy as np
from proof_m31 import (arc, construction, independent_phase, moments, run, MAX,
                       Q, U, V, W, TARGET, A, f, optimize)


class Verify(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d = run()

    def test_physical(self):
        for j,t,b,w,r,e in construction():
            self.assertGreater(w,0)
            self.assertGreaterEqual(np.linalg.eigvalsh(r)[0],-1e-14)
            self.assertAlmostEqual(np.trace(r).real,1)
            np.testing.assert_allclose(e@e,e,atol=1e-14)

    def test_constraints(self):
        a,b = moments(construction())
        np.testing.assert_allclose(a[:3],[1,0,Q],atol=1e-14)
        np.testing.assert_allclose(b[:3],[1,0,Q-U],atol=1e-14)
        np.testing.assert_allclose((a-b)[2:6],[U,V,0,W],atol=1e-14)

    def test_same_conditional_states(self):
        for j in (0,1):
            for t in (-1,1):
                def conditional(rows):
                    return sum(2*p*r for h,s,b,p,r,e in rows if (h,s)==(j,t))
                np.testing.assert_allclose(conditional(construction()),
                                           conditional(independent_phase()),atol=1e-14)
        self.assertGreater(self.d['attained'],self.d['independent_phase_gap']+.0007)

    def test_full_arc(self):
        self.assertAlmostEqual(self.d['attained'],self.d['dual_value'],places=14)
        self.assertLessEqual(self.d['maximum_sampled_residual'],self.d['exact_residual'])
        self.assertLess(self.d['attained'],TARGET)

    def test_intermediate_arcs(self):
        for limit in np.linspace(0,MAX,41):
            d = arc(limit)
            self.assertTrue(0<=d['weight']<=1)
            a,b = moments(construction(limit))
            self.assertAlmostEqual(a[-1]-b[-1],d['bound'],places=14)
        self.assertAlmostEqual(arc(0)['bound'],U*np.cos(A)+V*np.sin(A))
        self.assertAlmostEqual(optimize(5,'SCS',MAX/2)['value'],arc(MAX/2)['bound'],delta=1e-7)

    def test_grid_programs(self):
        for solvers in self.d['socp'].values():
            for model in solvers.values():
                self.assertLess(model['violation'],1e-7)
                self.assertAlmostEqual(model['value'],arc()['bound'],delta=1e-7)

    def test_polar_perturbation(self):
        self.assertGreater(self.d['polar_attack'],TARGET)
        self.assertLess(self.d['sufficient_radius_deg'],.018)
        self.assertLess(arc()['bound']+np.deg2rad(.0179)*(np.sin(A)+2*f(Q)),TARGET)

    def test_invalid(self):
        for b in (-.01,MAX+.01):
            with self.assertRaises(ValueError):
                arc(b)
