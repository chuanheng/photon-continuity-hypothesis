import unittest,numpy as np,m14_model as m
class M14(unittest.TestCase):
 def test_grid(self): self.assertLess(m.q1_grid_distance()['min_tv'],.01)
 def test_minimax(self): self.assertGreaterEqual(m.q2_minimax()['max'],m.q2_minimax()['min'])
 def test_profile(self): self.assertTrue(.45<=m.q3_profile(np.random.default_rng(1),100)['profile_argmin']<=.6)
 def test_holdout(self): self.assertGreaterEqual(m.q4_holdout(np.random.default_rng(2),100)['test_tv'],0)
 def test_channel(self): self.assertGreater(m.q5_instrument_channel()['tv'],0)
 def test_intervention(self): self.assertGreater(m.q6_intervention()['interventional_gap'],m.q6_intervention()['observational_gap'])
 def test_commutator(self): self.assertAlmostEqual(m.q7_commutator(0)['ordinary_phase_commutator_norm'],0)
 def test_bound(self): self.assertAlmostEqual(m.q8_symmetry_bound(.01)['max_identity_signal'],.01)
 def test_cv(self): self.assertEqual(len(m.q9_crossval(np.random.default_rng(3),100)['mse']),5)
 def test_threshold(self): self.assertTrue(np.isfinite(m.q10_threshold(np.random.default_rng(4))['z']))
