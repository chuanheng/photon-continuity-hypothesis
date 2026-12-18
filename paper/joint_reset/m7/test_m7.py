import unittest
from math import sqrt,log
import numpy as np
import audit_m7 as m
from score_m7 import score

class Evidence(unittest.TestCase):
    def test_public_inputs(self):
        p=m.read()
        self.assertEqual(p['su']['omit_halfwidth_ns'],25)
        self.assertEqual(p['nakav']['window_ns'],1)
        self.assertEqual(p['nakav']['fidelities'],[.822,.838,.796,.838])
        self.assertEqual(p['davidson']['window_ns'],3.5)

    def test_m6(self):
        self.assertAlmostEqual(m.reader(.8,.9),.68)
        self.assertAlmostEqual(m.reader(1,.60)**14,.75144747810816)

    def test_time_order(self):
        for v in [0.,.3,.7,1.]:
            r=m.time_bins(v)
            np.testing.assert_allclose(r['ratios'],[1-v,1+v],atol=1e-15)
            self.assertLess(r['ordered_input_overlap'],1e-28)
            self.assertAlmostEqual(r['integrated'],1.)

    def test_ratio(self):
        self.assertAlmostEqual(m.required_gamma(.3,1.7,.68),68/63)
        for g in (1.,1.05,1.2,5):
            s=m.floor_tag(.3,1.7,g)
            self.assertAlmostEqual(m.required_gamma(.3,1.7,s),g)
        self.assertEqual(m.floor_tag(.3,1.7,6),0.)

    def test_noise_and_routing(self):
        # Unknown common throughput cancels, an unequal one can hide an .68 tag.
        x,y=.30/(1-.68),1.7/(1+.68)
        self.assertAlmostEqual(y/x,68/63)
        for gain in (.1,1.,12.):
            self.assertAlmostEqual(m.floor_tag(gain*x*.32,gain*y*1.68,y/x),.68)

    def test_invalid(self):
        for f,args in [(m.reader,(1,.1)),(m.time_bins,(2,)),(m.odds_cap,(.3,-.1)),
                       (m.required_gamma,(0,1,.1)),(m.need_reference,(1,.2))]:
            with self.assertRaises(ValueError):
                f(*args)

class Optics(unittest.TestCase):
    def test_ideal_published(self):
        for z in np.linspace(0,1,101):
            o=m.ideal(z)
            self.assertAlmostEqual(o['fidelity'],(1+z)/(4-2*z))
            self.assertAlmostEqual(o['success'],(2-z)/9)
            self.assertAlmostEqual(o['joint'],(1+z)/18)
            self.assertAlmostEqual(m.odds_cap(z,.25),o['fidelity'])

    def test_general_operators(self):
        rng=np.random.default_rng(150702)
        # Entangled output vectors allowed. Coherences bounded sector by sector.
        for _ in range(250):
            u,v=rng.normal(size=(2,9))+1j*rng.normal(size=(2,9))
            z=rng.uniform()*np.exp(1j*rng.normal())
            rho=m.tagged(u,v,z)
            ref=m.route(u,v,0.)
            self.assertLess(np.linalg.norm(rho-m.route(u,v,z)),1.e-12)
            for sign in (-1,1):
                w=abs(z)*ref+sign*(rho-ref)
                self.assertGreater(np.linalg.eigvalsh(w)[0],-1.e-12)

    def test_tight(self):
        for c in np.linspace(0,1,51):
            r=m.route(m.kron(m.H,m.H),m.kron(m.V,m.V),c)
            self.assertAlmostEqual(m.bell(r)/np.trace(r),m.geometry(c))

    def test_inversion(self):
        for c in [0,.12,.5,.68,.955]:
            for x in np.linspace(0,1,31):
                self.assertAlmostEqual(m.need_reference(c,m.odds_cap(c,x)),x)
        self.assertAlmostEqual(m.need_reference(.68,.796),.42635243706481)

    def test_nonproduct_exception(self):
        # Preexisting entanglement invalidates the .5 ceiling, even at zero overlap.
        rho=m.route(m.PHI,np.zeros(4),0.)
        self.assertAlmostEqual(m.bell(rho),1.)

    def test_mixtures(self):
        rng=np.random.default_rng(150703)
        sig,ref=np.zeros((2,4,4),complex)
        for _ in range(75):
            a,b=rng.normal(size=(2,4))
            sig+=m.route(a,b,rng.uniform(-.68,.68))
            ref+=m.route(a,b,0.)
        self.assertLessEqual(m.bell(sig)/np.trace(sig).real,m.odds_cap(.68,m.bell(ref)/np.trace(ref).real))

    def test_hidden_class(self):
        # Constraint only on unweighted average overlap fails under selective loss.
        self.assertLess(.25*1+.75*0,.68)
        f=(.25*m.ideal(1)['joint'])/(.25*m.ideal(1)['success'])
        self.assertGreater(f,m.geometry(.68))

    def test_spam(self):
        for f in [.5,.796,.822,.838,.96]:
            r=m.naive_fake(f)
            self.assertAlmostEqual(r['reconstructed'],f)
            self.assertLess(r['max_probability_error'],1e-14)
            if f>.5:
                self.assertGreater(r['coincidence_equal'],r['coincidence_unequal'])

    def test_operators(self):
        rng=np.random.default_rng(150704)
        r=m.random_audit(rng,300)
        self.assertLess(r['max_matrix_error'],1.e-14)
        self.assertGreaterEqual(min(r['minimum_slack']),-1.e-13)

class Design(unittest.TestCase):
    def test_pauli(self):
        x=np.array([[0,1],[1,0]])
        y=np.array([[0,-1j],[1j,0]])
        z=np.diag([1,-1])
        p=sum((np.eye(4)+s*np.kron(a,a))/2 for s,a in [(1,x),(-1,y),(1,z)])/3
        np.testing.assert_allclose((3*p-np.eye(4))/2,m.outer(m.PHI,m.PHI),atol=1e-15)

    def test_logs(self):
        r=score(20000,2000,20000,20000,1978000,1960000)
        self.assertAlmostEqual(r['log_product'],17.52031080292207)
        self.assertFalse(score(20000,6400,20000,20000,1973600,1960000)['crosses'])

    def test_bad_counts(self):
        for x in [(0,)*6,(0,0,0,0,0,4000000),(-1,1,0,0,1,3999999),
                  (True,0,0,0,1999999,2000000)]:
            with self.assertRaises(ValueError):
                score(*x)

    def test_bet(self):
        r=m.test_plan(np.random.default_rng(150705),reps=20)
        for case in r['cases']:
            pr=np.array(case['probabilities'])
            self.assertAlmostEqual(sum(pr),1)
            self.assertAlmostEqual(case['mean'],.09*(case['tag']-.68)/18)
            factors=1+r['bet']*(np.array(r['scores'])-r['delta'])
            self.assertGreater(min(factors),0.)
            if case['tag']==.68:
                self.assertLess(pr@factors,1)

    def test_feedback(self):
        # Two gates, first mean over budget, terminal average always within budget.
        z=np.array([2.,-1.,-3.36,1.68,0.])
        f=1+.009*(z-.0002)
        p=np.array([.05,.02,.01,.01,.91])
        self.assertGreater(p@f,1)
        total=0.
        for i in range(5):
            q=np.array([0.,0.,.03+.02*(i%2),0.,.97-.02*(i%2)])
            self.assertLess((p@f)*(q@f),1.)
            total+=p[i]*f[i]/(p@f)*sum(q*f)/(q@f)
        self.assertAlmostEqual(total,1)
