import unittest
import numpy as np
from scipy.linalg import expm
import audit_m9 as m


class Carrier(unittest.TestCase):
    def test_algebra(self):
        for (x,y,z) in (m.J,m.L):
            np.testing.assert_allclose(x@y-y@x,1j*z,atol=1e-14)
        np.testing.assert_allclose(sum(j@j for j in m.L),2*np.eye(3),atol=1e-14)
        for j in m.J:
            np.testing.assert_allclose(j@m.S,0,atol=1.e-14)

    def test_bose_modes(self):
        # c_a^dagger c_b in basis |2,0>, |1,1>, |0,2>.
        np.testing.assert_allclose(m.L[0]+1j*m.L[1],np.diag([np.sqrt(2)]*2,1))
        np.testing.assert_allclose(m.sym@m.ab,m.sym@m.ba)

    def test_transfer(self):
        a=m.transfer()
        self.assertAlmostEqual(a['stored_population'],1)
        self.assertAlmostEqual(a['optical_empty_error'],0)
        for r in a['rows']:
            self.assertAlmostEqual(r['reversed'],np.sin(r['theta'])**2)
            self.assertAlmostEqual(r['ordered']+r['reversed'],1)
            self.assertLess(max(r['collective_error'],r['phase_error']),1e-14)

    def test_alias(self):
        a=m.ordinary_alias()
        self.assertLess(max(r['order_error'] for r in a),1e-15)
        self.assertAlmostEqual(a[2]['y_coherent'],-1)
        self.assertEqual(a[2]['y_incoherent'],0)

    def test_neutral(self):
        for v in np.linspace(0,1,17):
            d=m.defect(*m.neutral(v))
            self.assertAlmostEqual(d['singlet'],v*v)
            self.assertAlmostEqual(d['half_sum_sq'],v*v)
            self.assertAlmostEqual(d['response_ba'],(1+v*v)/2)
            self.assertAlmostEqual(d['commutator'][2],0)
            self.assertLessEqual(max(d['singular_values']),1+1e-14)

    def test_intertwiner(self):
        for out,n in [(m.L,1),(m.neutral(0)[1],2),(m.covariant()[1],3)]:
            self.assertEqual(m.intertwiner_dim(out),n)

    def test_under_rotations(self):
        K,out=m.covariant()
        for r in np.random.default_rng(150902).normal(size=(10,3)):
            np.testing.assert_allclose(expm(-1j*sum(x*j for x,j in zip(r,out)))@K,
                K@expm(-1j*sum(x*j for x,j in zip(r,m.J))),atol=1e-14,rtol=0)

    def test_coherent_recovery(self):
        for K in [m.covariant()[0],m.neutral(1)[0]]:
            z=np.array([1j,2,-1,-3j])/np.sqrt(15)
            np.testing.assert_allclose(K.conj().T@(K@z),z,atol=1e-14)

    def test_partial_access(self):
        u=m.memory_access(m.neutral(1)[0])
        v=m.memory_access(m.covariant()[0])
        self.assertAlmostEqual(u['cell_success'],.5)
        self.assertAlmostEqual(v['cell_success'],.5)
        self.assertAlmostEqual(u['env_success'],1)
        self.assertAlmostEqual(v['env_success'],.5+.5/np.sqrt(3))

    def test_phase_and_key(self):
        for K in (m.neutral(1.)[0],m.covariant()[0]):
            for r in np.linspace(0.,1.,21):
                row=m.phase_trial(K,r)
                self.assertAlmostEqual(row["hidden"],max(r,1-r))
                self.assertAlmostEqual(row["revealed"],1)
                self.assertAlmostEqual(row["fixed"],1-r)
                self.assertAlmostEqual(row["cell"],.5)
                self.assertLess(row["population_change"],1e-14)
        with self.assertRaises(ValueError): m.phase_trial(K,1.1)

    def test_classical_record_survives(self):
        # Encode ab and ba *directly* as basis flag states, rather than T and S.
        K=np.kron(m.sym,m.I[:,0,None])
        K[:,1:3]=np.eye(6)[:,2:4]
        np.testing.assert_allclose(K.T@K,np.eye(4))
        row=m.phase_trial(K,.5)
        self.assertAlmostEqual(row["fixed"],1)
        self.assertAlmostEqual(row["hidden"],1)
        self.assertAlmostEqual(row["cell"],.5)

    def test_capacity(self):
        for n in range(2,9):
            for k in range(1,n+1):
                r=m.capacity(n,k)
                self.assertEqual(r['rank'],1)
                self.assertLess(r['error'],1.e-13)

    def test_defect_arbitrary(self):
        rng=np.random.default_rng(150903)
        for _ in range(100):
            K=rng.normal(size=(3,4))+1j*rng.normal(size=(3,4))
            K/=np.linalg.norm(K,2)
            d=m.defect(K,m.L)
            self.assertLessEqual(d['singlet'],d['half_sum_sq']+1.e-13)


class Decisions(unittest.TestCase):
    def test_inverse(self):
        for q in (.2,.4,.55,.9):
            for p in (.5,.6,.8,.95,1.):
                s=m.response_floor(q,p)
                self.assertGreaterEqual(m.best(q,s)+1e-12,p)
                if s>1e-7 and s>2*q-1+1e-6:
                    self.assertLess(m.best(q,s-1e-7),p)

    def test_domain(self):
        for q,s in ((0,0),(.6,.1),(.9,.6),(.1,-1)):
            with self.assertRaises(ValueError):
                m.best(q,s)
        with self.assertRaises(ValueError):m.neutral(2.)

    def test_zero_and_one(self):
        self.assertEqual(m.best(.5,0),.5)
        self.assertEqual(m.best(1,1),1.)
        self.assertAlmostEqual(m.response_floor(.8,.9),.6)
        self.assertAlmostEqual(m.response_floor(.8,1),.8)

    def test_sdp(self):
        for q,s in [(.45,.01),(.7,.55),(.9,.95)]:
            d=m.povm(q,s)
            self.assertLess(max(d['gap'],d['violation']),1e-7)
            self.assertAlmostEqual(d['formula'],d['realized'])

    def test_memory(self):
        z=m.stress(np.random.default_rng(150904),500)
        self.assertGreaterEqual(z['minimum_slack'],-1.e-12)
        self.assertLess(z['trace_error'],1.e-13)

    def test_counts(self):
        x=m.scores(25000,1000,12000,50000)
        self.assertGreater(x['lower_by_order'],.4)
        self.assertGreater(x['minus_lower'],.69)
        for args in [(0,0,0,0),(2,2,1,4),(0,True,1,3),(-1,0,2,4)]:
            with self.assertRaises(ValueError):m.scores(*args)

    def test_fixed_ordinary(self):
        # IID average of a classical order flip after perfect retrieval.
        p=.13
        a,b=(m.ab@m.T,m.ab@m.S)
        u=np.array([a,b])
        v=np.array([a,-b])
        P=np.outer(u,u)*(1-p)+np.outer(v,v)*p
        Q=np.eye(2)-P
        self.assertAlmostEqual(u@P@u,1-p)
        self.assertAlmostEqual(v@Q@v,1-p)
        self.assertAlmostEqual((P+Q)[1,1],1.)
