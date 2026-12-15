import unittest
import numpy as np
from bounds_m23 import (I, X, Q, ev, top, tilted, example_cases, random_cases,
                        solve, study)


class Verification(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = study()
        cls.cases = cls.data['cases']

    def test_known_optima(self):
        for name in example_cases():
            row = self.cases[name]
            for k in ('primal','dual','upper','lower'):
                self.assertAlmostEqual(row[k], row['exact'], delta=1e-7)

    def test_repaired_gap(self):
        for row in self.cases.values():
            self.assertLess(row['violation'],1e-10)
            self.assertGreaterEqual(row['gap'],-1e-11)
            self.assertLess(row['gap'],1e-7)

    def test_independent_solver(self):
        errors = []
        for case in example_cases().values():
            row = solve(*case[:-1],solver='CLARABEL')
            errors.extend(abs(row[k]-case[-1]) for k in ('lower','upper'))
        self.assertLess(max(errors),1e-7)
        print('clarabel_max_error', max(errors))

    def test_phase(self):
        a,b = (np.array([np.sqrt(.9999),s*.01]) for s in (1,-1))
        diff = np.outer(a,a)-np.outer(b,b)
        self.assertAlmostEqual(ev(Q,diff),0)
        self.assertAlmostEqual(ev(X/2,diff),self.cases['phase']['exact'])

    def test_hidden_register(self):
        e, fs, _, qop, _, _ = example_cases()['hidden']
        diff = np.kron(I-Q,X)
        self.assertAlmostEqual(ev(e,diff),1.)
        for f in [qop,*fs]:
            self.assertAlmostEqual(ev(f,diff),0.)

    def test_saturation(self):
        for name in ('tilt','extra_X'):
            e,fs,eps,_,q,exact = example_cases()[name]
            def rho(p,sign):
                h = np.sqrt(p*(1-p)) if name == 'tilt' else .005
                return np.array([[1-p,sign*h],[sign*h,p]])
            a,b = rho(q,1),rho(q-eps[0],-1)
            for u in (a,b):
                self.assertLessEqual(top(-u),1e-13)
            for f,t in zip(fs,eps):
                self.assertLessEqual(abs(ev(f,a-b)),t+1e-13)
            self.assertAlmostEqual(ev(e,a-b),exact)

    def test_threshold(self):
        v = self.data['x_limit']
        e,fs,_,qo,q,_ = example_cases()['extra_X']
        for dv in (-.001,.001):
            row = solve(e,fs,[.003,v+dv],qo,q)
            if dv < 0:
                self.assertLess(row['upper'],.005)
            else:
                self.assertGreater(row['lower'],.005)

    def test_same_data(self):
        self.assertLess(self.cases['tilt']['upper'],self.data['separate_bound'])
        self.assertLess(self.cases['extra_X']['upper'],self.cases['tilt']['lower'])

    def test_noncommuting(self):
        for name,(e,fs,eps,qo,q) in random_cases():
            self.assertGreater(np.linalg.norm(e@qo-qo@e),1e-5)
            row = self.cases['dim_'+name]
            y, (a,b) = row['weights'], row['penalties']
            h = e-np.tensordot(y,np.asarray(fs),axes=1)
            bound = np.abs(y)@eps+q*(a+b)+top(h-a*qo)+top(-h-b*qo)
            self.assertAlmostEqual(bound,row['upper'])

    def test_invalid(self):
        for e in [2*I,np.array([[0,1],[0,0]])]:
            with self.assertRaises(ValueError):
                solve(e,[X],[.1],Q,.1)

    def test_joint_controls(self):
        state = (I+X)/2
        for a,b in ((0,0),(1,0),(0,1),(1,1)):
            u = I-Q+np.exp(1j*np.pi*a*b)*Q
            self.assertAlmostEqual(ev(state,u@state@u.conj().T),1-a*b)

    def test_three_routes(self):
        for f in (2*Q-I,X):
            rho = .7*(I+X)/2+.3*Q
            m = ev(f,rho)
            weights = np.array([(1+m)/6,(1-m)/6,1/3,1/3])
            increments = np.array([1.,-1.,-m,0.])
            self.assertAlmostEqual(weights@increments,0.)
            self.assertLessEqual(max(abs(increments)),1.)
