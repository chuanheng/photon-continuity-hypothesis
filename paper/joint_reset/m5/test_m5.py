from fractions import Fraction as F
import unittest
import numpy as np
from math import sqrt
import audit as m


def physical(j,t,l,wrong,model):
    d,b=m.split(j,model)
    if not wrong:
        d,b=m.P[j]-d,m.A-b
    mass=m.E if wrong else 1-m.E
    y=float(b)*t*(2*l-1)*(-1)**j
    return np.array([[float(mass-d),-1j*y],[1j*y,float(d)]])


class Check(unittest.TestCase):
    def test_positive(self):
        for model in ['independent','dependent']:
            for pair in m.witness(model)['det']:
                for x in pair:
                    self.assertGreater(F(x),0)

    def test_same_logs_and_confusion(self):
        for j in [0,1]:
            for t in [-1,1]:
                for l in [0,1]:
                    x=[]
                    for model in ['independent','dependent']:
                        blocks=[physical(j,t,l,w,model) for w in [False,True]]
                        self.assertAlmostEqual(blocks[1].trace(),.05)
                        self.assertAlmostEqual(blocks[0].trace(),.95)
                        x.append(sum(blocks))
                    np.testing.assert_allclose(*x,atol=2e-16,rtol=0)

    def test_conditional_independence(self):
        for j in [0,1]:
            for model in ['independent','dependent']:
                a=physical(j,1,0,False,model)/.95
                b=physical(j,1,1,True,model)/.05
                if model=='independent':
                    d,y=m.split(j,model)
                    self.assertEqual(d/m.E,(m.P[j]-d)/(1-m.E))
                    self.assertEqual(-y/m.E,(m.A-y)/(1-m.E))
                    np.testing.assert_allclose(a,b,atol=2e-16,rtol=0)
                else:
                    self.assertGreater(np.linalg.norm(a-b),.1)

    def test_born_and_joint_score(self):
        a,b=2*np.arctan(1/20),2*np.arctan(1/23)
        for model in ['independent','dependent']:
            val,mu=0,0
            for j in (0,1):
                for t in (-1,1):
                    q=(np.exp(1j*t*b)-1)/abs(np.exp(1j*t*b)-1)
                    obs=np.array([[0,q.conjugate()],[q,0]])
                    for i in (0,1):
                        ket=np.array([np.sin(a/2),np.cos(a/2)*np.exp(1j*t*i*b)])
                        for l in (0,1):
                            rho=physical(j,t,l,i!=l,model)
                            val+=(-1)**j*np.vdot(ket,rho@ket)/4
                            if i!=l:
                                mu+=(-1)**j*(2*l-1)*np.trace(obs@rho)/8
            self.assertLess(abs(val-m.witness(model)['D']),1e-16)
            self.assertLess(abs(mu-m.witness(model)['joint_mean']),1e-16)
            self.assertLess(abs(float(m.BASE+m.K*m.A)-m.J*mu-val),1e-16)

    def test_crossing(self):
        self.assertLess(F(m.witness('independent')['contrast']),m.T)
        self.assertGreater(F(m.witness('dependent')['contrast']),m.T)
        e=m.boundary()
        self.assertLess(m.bounds(e-1e-7)[1],.005)
        self.assertGreater(m.bounds(e+1e-7)[1],.005)

    def test_cones(self):
        for e in (.01,.025,.05,.25,.5):
            np.testing.assert_allclose(m.conic(e),m.bounds(e),rtol=0,atol=1e-8)

    def test_endpoint_and_reflection(self):
        np.testing.assert_allclose(m.bounds(0),[float(m.BASE+m.K*m.A)]*2,atol=1e-15,rtol=0)
        for e in np.linspace(0,1,101):
            np.testing.assert_allclose(np.array(m.bounds(e))+m.bounds(1-e)[::-1],
                                       2*float(m.BASE),atol=1e-14,rtol=0)
        with self.assertRaises(ValueError):
            m.bounds(-.01)

    def test_full_range_extrema(self):
        for j in range(2):
            p=float(m.P[j])
            h=sqrt(p*(1-p)-float(m.A)**2*(1-m.RATIO**2))
            e=(1-float(m.A)*m.RATIO/h)/2
            self.assertAlmostEqual(m.disk(j,e)[0],-e*h,12)

    def test_worst_case_constants(self):
        lo,hi=m.bounds(.05)
        self.assertLess(lo,m.witness('independent')['D'])
        self.assertGreater(hi,m.witness('dependent')['D'])
        self.assertGreater(hi-float(m.T),.0001)

    def test_design(self):
        out=m.falsification(np.random.default_rng(52))
        self.assertLessEqual(out['points'][0]['exact'],out['alpha'])
        self.assertGreater(out['next_size'],out['alpha'])
        self.assertGreater(out['points'][2]['exact'],.999)
        for p in out['points']:
            self.assertLess(abs(p['exact']-p['rejected']/m.REPS),.015)

    def test_upper_inversion(self):
        out=m.falsification(np.random.default_rng(51))
        from scipy.stats import binom
        self.assertAlmostEqual(binom.cdf(out['n']//2,out['n'],
                               (1+out['balanced_example_upper'])/2),out['alpha'],10)
        self.assertLess(out['balanced_product_upper'],out['minimum'])

    def test_ordinary_refit(self):
        for d in (-.002,0,.002,.004,.006):
            probs=[.35+(-1)**j*d/2 for j in [0,1]]
            self.assertAlmostEqual(.5*(probs[0]+1-probs[1]),(1+d)/2)
            # Diagonal qubit preparation from a classical memory, unitary-free.
            states=[np.diag([1-p,p]) for p in probs]
            self.assertAlmostEqual(np.trace(np.diag([0,1])@(states[0]-states[1])),d)

    def test_controlled_seed(self):
        for name in ['independent','dependent']:
            row=m.score_study(np.random.default_rng(911),name)
            self.assertLess(row['miss'],m.REPS*.02)
            self.assertGreater(row['below' if name=='independent' else 'above'],m.REPS*.95)
