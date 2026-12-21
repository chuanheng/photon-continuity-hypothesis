import unittest,numpy as np,m13_model as m
class M13(unittest.TestCase):
 def test_schema(self): self.assertEqual(m.q1_schema(np.random.default_rng(1),10)['fields'],10)
 def test_time(self): self.assertGreater(m.q2_timebase(np.random.default_rng(2),100)['p99_ns'],0)
 def test_cal(self): self.assertGreaterEqual(m.q3_calibration(np.random.default_rng(3),4)['sd'],0)
 def test_blank(self): self.assertGreater(m.q4_blank_pool(np.random.default_rng(4),4,1000)['pooled'],0)
 def test_drift(self): self.assertTrue(-1<=m.q5_drift_classification(np.random.default_rng(5),100)['lag1']<=1)
 def test_rank(self): self.assertEqual(m.q6_crosstalk_rank(.02)['rank'],2)
 def test_scan(self): self.assertGreater(m.q7_bypass_scan()['peak_to_peak'],.07)
 def test_neg(self): self.assertGreater(m.q8_negative(np.random.default_rng(6),1000)['upper_99_5'],0)
 def test_random(self): self.assertEqual(m.q9_random_effects(np.random.default_rng(7),6,10)['labs'],6)
 def test_profile(self): self.assertTrue(np.isfinite(m.q10_profile(np.random.default_rng(8),100)['z']))
