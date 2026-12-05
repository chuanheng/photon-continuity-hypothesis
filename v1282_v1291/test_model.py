import unittest
import numpy as np
from .model import run


class TestBlindControls(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d=run()

    def test_missingness(self):
        x=self.d['missing_binary']
        self.assertAlmostEqual(x['complete_case'], .04)
        self.assertAlmostEqual(x['min'], -.0464)
        self.assertAlmostEqual(x['max'], .1536)

    def test_replicate(self):
        x=self.d['replicated_reset_measurement']
        self.assertLess(abs(x['replicate']-.08),.001)
        self.assertLess(x['naive'],.05)
        self.assertLess(x['with_shared_error'],.062)

    def test_order(self):
        x=self.d['block_hysteresis_randomization']
        self.assertAlmostEqual(x['fixed'],.01)
        self.assertLess(abs(x['average_randomized']),.0003)
        self.assertGreater(x['average_with_label_carry'],.011)

    def test_coverage(self):
        x=self.d['block_coverage']
        self.assertLess(x['coverage_naive'],.65)
        self.assertLess(abs(x['coverage_blocks']-.95),.015)

    def test_gate_bounds(self):
        x=self.d['calibrated_gate_bounds']
        self.assertAlmostEqual(x['lo'][0],.01)
        self.assertAlmostEqual(x['hi'][0],.012/.65)
        self.assertLess(x['combined'][0],x['point_plugin'])
        self.assertLess(x['point_plugin'],x['combined'][1])

    def test_migration(self):
        x=self.d['blind_instrument_migration']
        self.assertTrue(np.all(np.array(x['target'])<x['src']))
        self.assertGreater(x['max_migration_bias'],.1)

    def test_ordinary_path_rank(self):
        x=self.d['control_rank_after_stratification']
        self.assertAlmostEqual(x['identical_baseline_residual'],0.)
        self.assertAlmostEqual(x['swap_aux_mismatch'],.02465)
        self.assertEqual((x['baseline_rank'],x['aux_rank'],x['uncontrolled_aux_rank']),(1,2,1))

    def test_envelope(self):
        a,b=self.d['convex_instrument_envelope']['cases']
        A=np.array([[.8,.3,.2],[.2,.7,.4],[.4,.3,.8]])
        y=[.032,.039,.041]
        for row in a,b:
            self.assertAlmostEqual(row['residual'],np.max(abs(A@row['witness']-y)))
            self.assertLessEqual(row['witness'][-1],row['thirdmax']+1e-12)
        self.assertGreater(a['residual'],.006)
        self.assertLess(b['residual'],1e-12)

    def test_cluster_n(self):
        x=self.d['effective_independent_blocks']
        self.assertAlmostEqual(x['variance_ratio'],37+2/3)
        self.assertLess(x['perfectly_correlated_eff'],3.2)

    def test_error_allocation(self):
        x=self.d['two_stage_error_allocation']
        self.assertGreater(x['wrong_type1'],.065)
        self.assertLess(abs(x['corrected_type1']-.05),.003)
