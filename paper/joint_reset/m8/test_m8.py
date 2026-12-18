import unittest
import numpy as np
import audit_m8 as m

class Checks(unittest.TestCase):
    def test_passive(self):
        x=m.passive_erasure()
        np.testing.assert_allclose([x[k] for k in ('success','f','F','route_overlap')],[.5,.5,1,0])

    def test_incompatible(self):
        x=m.incompatible()
        self.assertAlmostEqual(x['commutator'],.5)
        self.assertAlmostEqual(x['unread']-x['after'],.5)
        self.assertEqual(x['order_accuracy'],1)

    def test_feedforward(self):
        x=m.delayed_eraser()
        self.assertAlmostEqual(x['before'],.5)
        self.assertAlmostEqual(x['feedforward'],1.)
        np.testing.assert_allclose(x['x_branch_probabilities'],[.5,.5])

    def test_all_trials_selected(self):
        F=.838
        r=.5/F
        A,B=m.construct([.5,r-.5],[0.,0.],[0,1-r],[0,r-1])
        y=m.stats(A,B)
        self.assertAlmostEqual(y['q'],r)
        self.assertAlmostEqual(np.linalg.norm((A+B)[:,2]),0.)
        self.assertAlmostEqual(np.linalg.norm((A+B)[:,:2])**2,r)
        self.assertAlmostEqual(y['F'],F)

    def test_exact(self):
        for h in [.1,.3,.5,.7]:
            for F in np.linspace(h,1,13):
                a=m.saturate(F,h)
                self.assertAlmostEqual(m.upper(F,h),a['q'])
                self.assertAlmostEqual(a['F'],F)
                self.assertAlmostEqual(a['f'],h)
                self.assertAlmostEqual(a['p'],1.)

    def test_known_rate(self):
        self.assertAlmostEqual(m.fixed(.838,.5,1),.324)
        self.assertAlmostEqual(m.fixed(.838,.5,.5/.838),.5/.838)
        with self.assertRaises(ValueError):m.fixed(.838,.3,1.)

    def test_bruteforce(self):
        for F in [.53,.796,.838,1]:
            for h in [.27,.5]:
                r=np.linspace(.0001,2*h/F,15001)
                bound=1-abs(r*F-h)-abs(r*(1-F)-(1-h))
                self.assertAlmostEqual(max(bound),m.upper(F,h),3)

    def test_error(self):
        self.assertAlmostEqual(m.upper(.838,.5,.02,.02),.52/.818)
        self.assertEqual(m.upper(.2,.5),1)
        with self.assertRaises(ValueError):m.upper(-1,.5)

    def test_random(self):
        x=m.random_joint(np.random.default_rng(150802),500)
        self.assertLess(x['excess'],1.e-11)
        self.assertGreaterEqual(x['minimum_slack'],-1.e-11)

    def test_dual(self):
        for F,h in [(.838,.5),(.838,.3),(.796,.5)]:
            for q in [.8,1.]:
                d=m.optimize(F,h,q)
                self.assertLess(d['check'],2.e-7)
                self.assertAlmostEqual(d['dual']['upper'],d['p_max'],7)
                self.assertLessEqual(d['p_max'],m.analytic(F,h,q)+1.e-7)

    def test_fixed_reference(self):
        a=m.optimize(.838,.5,.8,1)
        self.assertAlmostEqual(a['r'],1)
        self.assertAlmostEqual(a['p_max'],(1+np.sqrt(1-(.476/.8)**2))/2,7)

    def test_price(self):
        self.assertLess(m.analytic(.838,.30,.80),.844)
        self.assertGreater(m.analytic(.838,.50,.80),.90)

    def test_matrix(self):
        for g in np.geomspace(.03,5,12):
            for w in [.162,.5,.838]:
                top=np.linalg.eigvalsh([[0,w],[w,-g]])[-1]
                self.assertAlmostEqual(top,(np.hypot(g,2*w)-g)/2,13)

    def test_outcomes(self):
        for p in [.5,.8,.96,1]:
            x=m.stats(*m.construct([.6*p,.4*p],[.6*(1-p),.4*(1-p)],[0,0],[0,0]))
            self.assertAlmostEqual(x['p'],p)
            self.assertAlmostEqual(x['F'],.6)

    def test_impossible(self):
        with self.assertRaises(ValueError):m.construct([.5,.5],[0,0],[0,0],[.01,0])
        with self.assertRaises(ValueError):m.analytic(.8,.4,.8,0)
