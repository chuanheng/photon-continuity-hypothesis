from math import cos, exp, log, sqrt, pi
from itertools import product
import unittest
import numpy as np
import audit_m6 as a
from score_m6 import score


class IdentityChecks(unittest.TestCase):
    def test_storage(self):
        for theta in np.linspace(0,pi/2,23):
            r=a.storage(theta)
            self.assertLess(r['error'],1e-14)
            self.assertEqual(r['commutator'],0)
            self.assertAlmostEqual(r['swap'],cos(theta)**2,14)

    def test_placement(self):
        d=a.direct_witness()
        self.assertEqual((d['carried'],d['external']),(0.,1.))

    def test_adaptive(self):
        base,_=a.adaptive(0)
        for theta in [1e-4,.03,.4]:
            p,err=a.adaptive(theta)
            self.assertEqual(len(p),64)
            self.assertGreater(p.min(),0)
            self.assertAlmostEqual(p.sum(),1,13)
            self.assertLess(np.linalg.norm(p-base,1)/2,6*theta)
            self.assertLess(err,1e-13)

    def test_swap_operator(self):
        for d,T in product([2,3,4],[.03,.25,.5,.78]):
            w,idx=a.occupations(d,T)
            op=w[idx].conj().T@w[idx]
            ref=(T**2+(1-T)**2)*np.eye(d*d)-2*T*(1-T)*a.swap(d)
            np.testing.assert_allclose(op,ref,atol=1e-14,rtol=0)

    def test_antisymmetric(self):
        u=np.array([0.,1.,-1.,0.])/sqrt(2)
        w,k=a.occupations(2,.5)
        self.assertAlmostEqual(np.linalg.norm(w[k]@u)**2,1.,14)
        self.assertEqual(a.max_accuracy(-1,1),.5)

    def test_mixed(self):
        d=a.check_mixed(np.random.default_rng(88),100)
        self.assertLess(d['fock_error'],1e-14)
        self.assertGreaterEqual(d['minimum_slack'],-1e-14)

    def test_random_readers(self):
        for q,p in product([.01,.25,.8,1.],[.5,.61,.9,1.]):
            self.assertAlmostEqual(a.max_accuracy(a.ceiling(q,p),q),p,6)
        self.assertAlmostEqual(a.ceiling(.8,.9),.68)
        self.assertAlmostEqual(a.max_accuracy(.76,.8),.8570714214271424)

    def test_povm(self):
        for q in [.2,.8,1.]:
            d=a.optimal_reader(.76,q)
            self.assertLess(d['violation'],1e-7)
            self.assertLess(d['error'],1e-7)

    def test_saturation(self):
        # Independent constructive Gram witness with separate skip amplitudes.
        for s,q in product([0.,.14,.76,.92,1.],[.2,.8,1.]):
            p=a.max_accuracy(s,q)
            u,v=sqrt(q*p),sqrt(q*(1-p))
            skip=1-q
            overlap=0. if skip==0 else min(1.,max(0.,(s-2*u*v)/skip))
            x=[u,v,sqrt(skip),0.]
            y=[v,u,sqrt(skip)*overlap,sqrt(skip*(1-overlap**2))]
            self.assertAlmostEqual(np.dot(x,y),s,7)
            self.assertAlmostEqual(np.dot(y,y),1.,13)

    def test_repetition(self):
        r=a.repeated()
        self.assertAlmostEqual(r['fresh'],r['analytic_14'],13)
        self.assertGreater(r['tied'],.97)
        self.assertLess(r['fresh'],.76)
        self.assertAlmostEqual(r['product_10000'],r['limit'],5)
        for p,m in r['first_incompatible_at_076'].items():
            b=a.ceiling(1.,float(p))
            self.assertLess(b**m,.76)
            self.assertGreaterEqual(b**(m-1),.76)

    def test_conditional_tree(self):
        # The next errors depend on the previous answer. No IID factorization.
        def law(bit):
            states={'':1.}
            for _ in range(5):
                out={}
                for prefix,w in states.items():
                    q=.85 if prefix.endswith('?') else .95
                    p=.91 if prefix.endswith(str(bit)) else .94
                    for y,f in [(str(bit),q*p),(str(1-bit),q*(1-p)),('?',1-q)]:
                        out[prefix+y]=w*f
                states=out
            return np.array([states[key] for key in sorted(states)])
        self.assertLess(a.overlap(law(0),law(1)),a.ceiling(.85,.91)**5)

    def test_loss(self):
        r=a.selective_loss()
        self.assertEqual(r['pre_swap']+r['pre_perfect_response'],1.)
        self.assertEqual(r['passed_perfect_response'],0.)

    def test_optical_refit(self):
        for s in (.01,.25,.76,1.):
            w,idx=a.occupations(2,.5)
            # Ordinary pair of linear polarizations with suitable relative angle.
            beta=np.arccos(sqrt(s))
            inp=np.array([cos(beta),np.sin(beta),0,0])
            self.assertAlmostEqual(np.linalg.norm(w[idx]@inp)**2,(1-s)/2,13)


class TestDesign(unittest.TestCase):
    def test_frozen(self):
        self.assertTrue(score(250000,250000,5000,1200)['above_threshold'])
        self.assertFalse(score(250000,250000,5000,1400)['above_threshold'])
        for args in [(1,2,0,0),(1,499999,2,0),(1,499999,-1,0),(1,499999,0,True)]:
            with self.assertRaises(ValueError):
                score(*args)

    def test_log_product(self):
        k=np.array([5000,1200,493800])
        self.assertAlmostEqual(k@a.log_factors(a.DELTA),
                              score(249000,251000,*map(int,k[:2]))['log_product'],12)
        with self.assertRaises(ValueError):
            a.log_factors(.1,bet=.5)

    def test_tail(self):
        # Brute force enumerate the binomial mixture, using independent SciPy PMFs.
        from scipy.stats import binom
        n=190
        p,t=.85,.05
        i=np.arange(n+1)
        total=0.
        for j in i:
            k=i[:n-j+1]
            v=np.stack([np.full_like(k,j),k,n-j-k],1)@a.log_factors(a.DELTA)
            total+=binom.pmf(j,n,p/2)*binom.pmf(k,n-j,t/(2-p))[v>log(200)].sum()
        self.assertGreater(total,0)
        self.assertAlmostEqual(total,a.exact_tail(n,p,t,a.DELTA)['probability'],11)

    def test_power_and_null(self):
        r=a.exact_tail(500000,.02,.0048,a.DELTA)
        self.assertAlmostEqual(r['probability'],.997650163274,9)
        self.assertLess(r['omitted'],3e-14)
        self.assertLess(a.exact_tail(500000,.02,.0059,a.DELTA)['upper_with_tail'],.005)

    def test_pathwise_normalizer(self):
        # Two-step adaptive law. First mean is above budget, average always below.
        probs=[[.02,.002,.978],[.01,.010,.980],[.01,.012,.978]]
        f=np.exp(a.log_factors(a.DELTA))
        total=0.
        for i,j in product(range(3),repeat=2):
            p=np.array(probs[0])
            q=np.array(probs[1+i%2])
            self.assertLess((p@f)*(q@f),1.)
            total+=p[i]*q[j]*f[i]*f[j]/((p@f)*(q@f))
        self.assertAlmostEqual(total,1.,13)

    def test_unresolvable_alias(self):
        r=a.calibrated_alias()
        for candidate in r['candidates']:
            np.testing.assert_allclose(candidate['null_law'],r['matched_law'],atol=1e-15,rtol=0)
            self.assertAlmostEqual(sum(candidate['null_law']),1)
            self.assertTrue(0<candidate['test_transmission']<=1)
        self.assertGreater(r['candidates'][1]['required_signed_bias'],a.DELTA)
        b=r['candidates'][2]
        self.assertLess(b['required_signed_bias'],a.DELTA)
        self.assertAlmostEqual(b['c'],a.repeated()['fresh'],13)
        self.assertAlmostEqual(b['required_signed_bias'],.00017105043783680832,14)

    def test_apparent_dip(self):
        self.assertEqual(a.direct_witness()['selector_apparent_visibility'],.76)
        self.assertGreater(a.DELTA,.0)
        self.assertLess(.32*.02-.0048,.02-.0048)
