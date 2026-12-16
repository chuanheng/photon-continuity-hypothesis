import unittest
import numpy as np
import compare_m33 as m


class Calibration(unittest.TestCase):
    def test_radius(self):
        for b in np.linspace(0,m.MAX,101):
            self.assertAlmostEqual(m.reduction(b),m.arc(b)['transverse'],15)

    def test_joint_probabilities(self):
        for _,ind,shift,rate in m.SCENARIOS:
            _,law = m.experiment(ind,shift,rate)
            self.assertGreaterEqual(law.min(),0)
            np.testing.assert_allclose(law.sum(axis=-1),np.tile(m.MASS,(2,3,1)),atol=1e-14)

    def test_calibration_match(self):
        a,x = m.experiment(True,0,0)
        b,y = m.experiment(False,0,0)
        np.testing.assert_allclose(x[:,:,:2]+x[:,:,2:],y[:,:,:2]+y[:,:,2:],atol=1e-14)
        self.assertAlmostEqual(b,m.arc()['bound'],14)
        self.assertGreater(b-a,.0008)
        self.assertAlmostEqual(m.mean(y,m.MARG[:,None]),a,14)

    def test_adversary(self):
        d,x = m.experiment(False,.0002,.5)
        self.assertGreater(d,m.TARGET)
        self.assertLess(m.mean(x,m.COEF),m.TARGET)
        self.assertAlmostEqual(d,m.arc()['bound']+.0002*m.C,14)

    def test_inverse_and_envelope(self):
        for rate in [0,.01,.125,.5,.9,.99,1]:
            d,x = m.experiment(False,.0002,rate)
            self.assertLessEqual(abs(m.mean(x,m.COEF)-d),
                                 1e-14+rate*m.S*(1-m.cos(m.MAX)+m.sin(m.MAX)))
            if rate<1:
                self.assertAlmostEqual(m.mean(x,m.weights(rate)),d,13)
        with self.assertRaises(ValueError):
            m.weights(1)

    def test_each_budget(self):
        _,x = m.experiment(False,0,0)
        ns,counts = m.sample(x,1000000,np.random.default_rng(m.SEED),101)
        self.assertEqual(counts.shape,(101,2,3,4,2))
        np.testing.assert_array_equal(counts.sum(axis=(-2,-1)),np.tile(ns,(101,2,1)))
        np.testing.assert_allclose(counts.mean(axis=0)/ns[None,:,None,None],x,atol=.002)

    def test_expected_counts(self):
        for _,i,s,r in m.SCENARIOS:
            d,x = m.experiment(i,s,r)
            ns = np.array([900000,90000,10000])
            counts = x[None]*ns[None,:,None,None]
            l,u = m.pooled(counts,ns,m.weights(r))
            self.assertAlmostEqual(float((l+u)[0]/2),d,14)
            l,u = m.stratified(counts)['strata_H']
            self.assertAlmostEqual(float((l+u)[0]/2),m.mean(x,m.COEF),14)

    def test_no_counts(self):
        empty = np.zeros((2,2,3,4,2),dtype=int)
        for lo,hi in [*m.stratified(empty).values(),m.merged_cp(empty)]:
            self.assertTrue(np.all(lo < -1) and np.all(hi > 1))

    def test_cp_edges(self):
        lo,hi = m.exact_cells(np.array([[0],[10]]),np.array([[10],[10]]),np.array([1.]))
        np.testing.assert_allclose([lo[0],hi[1],hi[0],lo[1]],
                                   [0,1,1-.025**.1,.025**.1],atol=1e-14)

    def test_identified_interval(self):
        from pairing_m33 import run
        for row in run():
            self.assertLess(row['lower'],m.TARGET)
            self.assertGreater(row['upper'],m.TARGET)
            self.assertGreater(row['critical_rate_for_observed_log'],0)
            self.assertLess(row['critical_rate_for_observed_log'],row['replacement'])
            self.assertGreater(row['min_block_eigenvalue'],-1e-14)
            self.assertLess(row['beyond_endpoint_eigenvalue'],-1e-10)
            self.assertLess(row['max_curve_error'],1e-14)
            self.assertLess(row['max_relogging_error'],1e-14)

    def test_two_realizations(self):
        from pairing_m33 import blocks,replace,contrast
        rho,e = blocks(.0002)
        logged = replace(rho,.5)
        d,law = m.experiment(False,.0002,.5)
        self.assertAlmostEqual(contrast(rho,e),d,14)
        self.assertAlmostEqual(contrast(logged,e),m.mean(law,m.COEF),14)
        np.testing.assert_allclose(replace(logged,0),logged,atol=1e-15)

    def test_audit_boundary(self):
        from pairing_m33 import audit
        self.assertLess(audit()['combined'],m.TARGET)
        self.assertGreaterEqual(audit(checks=2352)['combined'],m.TARGET)
        self.assertLess(audit(checks=2353)['combined'],m.TARGET)
        self.assertAlmostEqual((1-audit()['zero_mismatch_limit'])**3000,.01/6,14)

    def test_small_run(self):
        d,x = m.experiment(False,.0002,0)
        result = m.benchmark(x,d,0,10**9,np.random.default_rng(87),200)
        for key in ('paired_H','strata_H','strata_CP','merged_CP'):
            self.assertGreaterEqual(result[key]['covered'],185)
            self.assertLessEqual(result[key]['certified'],15)
        self.assertEqual(result['product_H']['certified'],200)


if __name__ == '__main__':
    unittest.main()
