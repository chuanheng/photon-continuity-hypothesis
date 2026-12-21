import unittest
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize_scalar
import model as m

class Audit(unittest.TestCase):
    def test_inputs(self):
        np.testing.assert_allclose(m.R.mean(axis=0),m.I/2)
        for r in m.R: np.testing.assert_allclose(r@r,r)
    def test_rotations(self):
        g=np.random.default_rng(210017)
        for _ in range(20):
            u=expm(1j*sum(x*p for x,p in zip(g.normal(size=3),m.P)))
            self.assertAlmostEqual(m.metrics(u@m.dual(.4,.004)@u.conj().T)['W'],m.cap(.4,.004))
        self.assertLess(m.frames()['output_only']['W'],0)
    def test_loss(self):
        a=m.filtering()
        self.assertGreater(a['correct_over_answers']-a['naive'],.05)
        self.assertAlmostEqual(a['filter']['W'],a['filter']['choi_W'])
    def test_label_leak(self):
        f=m.filtering()
        self.assertAlmostEqual(f['honest_Z']['W'],0)
        self.assertAlmostEqual(f['leaked_W'],1/3)
    def test_violation(self):
        with self.assertRaises(ValueError): m.metrics([1.1*m.I])
        with self.assertRaises(ValueError): m.interval(9,3,11,.2)
        with self.assertRaises(ValueError): m.cost(.3,.4)
    def test_rank(self):
        v=m.stress(np.random.default_rng(210018),200)
        self.assertLess(v['max_choi_error'],1.e-13)
        self.assertGreater(v['min_slack'],-1.e-13)
    def test_tight(self):
        for q in (.001,.25,.7,1.):
            for b in np.linspace(0,q/2,21):
                self.assertAlmostEqual(m.metrics(m.dual(q,b))['W'],m.cap(q,b))
    def test_eb(self):
        g=np.random.default_rng(210019)
        for _ in range(50):
            z=g.normal(size=(6,2,2))+1j*g.normal(size=(6,2,2))
            k=z[:,:,:1]@z[:,:1,:]
            k/=np.linalg.norm(k.reshape(-1,2),2)
            self.assertLessEqual(m.metrics(k)['W'],1e-14)
    def test_phase(self):
        p=m.phases()
        self.assertAlmostEqual(p['blind'],0)
        self.assertAlmostEqual(p['flagged'],.004)
        self.assertAlmostEqual(p['coherent'][0],-p['coherent'][2])
    def test_monitor(self):
        a,b=m.monitor()
        self.assertAlmostEqual(a['monitor'],0)
        self.assertGreater(min(a['basis_ratios']),.49)
        self.assertGreater(b['minimum'],.27)
        self.assertAlmostEqual(b['minimum'],b['monitor']/b['accepted'])
    def test_detector(self):
        r=m.detector()
        self.assertAlmostEqual(r['stratified_w'],.08)
        self.assertLess(r['pooled_w'],.061)
    def test_global(self):
        for q,w,b in [(.317,.07,.001),(.9,.3,.0001),(.1,.04,0.)]:
            a=m.profile(q,w,b)
            self.assertAlmostEqual(a['lower'],a['attained'])
            fun=lambda x:np.linalg.norm(m.law(x,m.cap(x,b))-m.law(q,w),1)/2
            r=minimize_scalar(fun,bounds=(0.,1.),method='bounded',options={'xatol':1.e-12})
            self.assertLess(abs(r.fun-a['lower']),2.e-8)
    def test_flagged_lp(self):
        r=m.coverage()
        self.assertAlmostEqual(r['flagged_tv'],(.08-.004)/3)
        self.assertAlmostEqual(sum(r['pauli_fit']),1.)
    def test_cost(self):
        for q in (.01,.4,1.):
            for w in np.linspace(0,q,100):
                self.assertAlmostEqual(m.cap(q,m.cost(q,w)),w)
    def test_superoperator(self):
        for lam in (0.,.2,.61,1.):
            k,left=m.storage(.4,lam)
            self.assertAlmostEqual(left,0.)
            for x in (m.I,*m.P):
                a=sum(t@x@t.conj().T for t in k)
                np.testing.assert_allclose(a,.4*((1+lam)*x+(1-lam)*m.Z@x@m.Z)/2,atol=1e-14)
    def test_all_cells(self):
        self.assertLess(max(t['max_cell'] for t in m.alias()),1e-14)
    def test_counts(self):
        for key,rows in m.trials(np.random.default_rng(210016)).items():
            for s in rows:
                np.testing.assert_array_equal(np.sum(s['by_input'],axis=0),s['counts'])
                self.assertEqual(sum(s['counts']),120000)
                if key=='low': self.assertLess(s['promise_margin'],0)
                else: self.assertGreater(s['gap_lower'],0)
    def test_sensitivity(self):
        b=m.interval(34792,12923,120000,.0005)
        self.assertGreater(b['excess'],0)
        self.assertLess(m.interval(34792,12923,120000,.01)['excess'],0)
        self.assertLess(m.interval(34792,12923,120000,.0005,.02)['excess'],0)
    def test_external(self):
        import review,json
        from pathlib import Path
        data=json.loads(Path(__file__).with_name('counts.json').read_text())
        out=review.review(data)
        s=m.trials(np.random.default_rng(210016))['high']
        for key,t in zip('AB',s):
            self.assertAlmostEqual(out[key]['distance_lower'],t['gap_lower'])
            self.assertAlmostEqual(out[key]['shortfall'],-t['promise_margin'])
        data['A']['counts']['Y+'][1]+=1
        with self.assertRaises(ValueError): review.review(data)
