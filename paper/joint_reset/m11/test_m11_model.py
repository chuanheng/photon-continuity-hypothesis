import unittest,numpy as np,m11_model as m
class M11(unittest.TestCase):
 def test_residual(self):
  for e in np.linspace(0,1,11): self.assertAlmostEqual(m.q1_reset_residual(float(e))['distance'],e)
 def test_capacity(self): self.assertEqual(m.q2_env_capacity(8)['capacity_bits'],3)
 def test_twirl(self): self.assertAlmostEqual(m.q3_phase_twirl(64)['offdiag_abs'],0,places=14)
 def test_crosstalk(self): self.assertAlmostEqual(m.q4_crosstalk(.2,.2)['determinant'],.6)
 def test_delay(self): self.assertEqual(m.q5_delayed_log(10)['peak_index'],10)
 def test_phase(self): self.assertAlmostEqual(m.q6_coherent_reset(np.pi/2)['population_tv'],0)
 def test_energy(self): self.assertAlmostEqual(m.q7_energy_closure(.8,.02)['upper_with_calibration'],.22)
 def test_kernel(self): self.assertGreater(m.q8_causal_kernel(.1)['mean_time'],0)
 def test_blind(self): self.assertAlmostEqual(m.q9_basis_blindness(np.pi/2)['z_probability'],.5)
 def test_power(self): self.assertGreater(m.q10_power(np.random.default_rng(170002),n=5000)['normal_power'],.99)
