import unittest
import numpy as np
from .model import run


class RobustDesignTests(unittest.TestCase):
    def test_paired_blocks(self):
        r=run()['paired_blocks']; self.assertLess(r['paired_rmse'],r['unpaired_rmse'])
    def test_control_variate(self):
        r=run()['control_variate']; self.assertGreater(r['beta'],.8); self.assertLess(r['variance_ratio'],.2)
    def test_composite_tail(self):
        r=run()['composite_tail']; self.assertEqual(r['worst'],r['tails'][0]); self.assertGreater(r['worst'],.09)
    def test_spectral_envelope(self): self.assertAlmostEqual(run()['spectral_envelope']['total_bound'],.03)
    def test_crosstalk_interval(self): self.assertGreater(run()['crosstalk_interval']['width'],.005)
    def test_reset_interaction(self):
        r=run()['reset_interaction']; self.assertLess(r['visibility'],r['factorized']); self.assertAlmostEqual(r['log_interaction'],-.55*.25*.18)
    def test_holdout_order(self):
        r=run()['holdout_order']; self.assertGreater(r['ordered_error'],r['random_error'])
    def test_calibration_leakage(self):
        r=run()['calibration_leakage']; self.assertLess(r['shared_rmse'],1e-14); self.assertGreater(r['independent_rmse'],.1)
    def test_optional_stopping(self):
        r=run()['optional_stopping']; self.assertLess(abs(r['fixed']-.05),.01); self.assertGreater(r['optional'],.25)
    def test_compound_null(self):
        r=run()['compound_null']; self.assertLess(r['full_distance'],1e-14); self.assertGreater(r['restricted_distance'],.02)
