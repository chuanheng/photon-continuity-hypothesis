import unittest, numpy as np, m10_model as m
class M10(unittest.TestCase):
 def test_pure_loss_complement(self):
  for e in np.linspace(0,1,11):
   d=m.q1_pure_loss(float(e)); self.assertAlmostEqual(d['system'],e); self.assertAlmostEqual(d['environment'],1-e)
 def test_gad_trace(self):
  for g in np.linspace(0,1,6):
   for p in (.1,.5,.9):
    o=m.gadrho(m.qstate(0),float(g),p); self.assertAlmostEqual(np.trace(o).real,1); self.assertAlmostEqual(np.trace(o@o).real,1-2*o[0,1].real**2,delta=1)
 def test_thermal_fixed(self):
  for p in (.1,.3,.8): self.assertAlmostEqual(m.q3_fixed_point(.7,p)['dist'],0,places=14)
 def test_markov(self):
  for r in m.q4_markov_decay(.8,.3,[0,.25,1,2]): self.assertAlmostEqual(r['dist'],r['expected'],places=12)
 def test_reset(self):
  self.assertAlmostEqual(m.q5_reemit_after_reset(.2,.3,.8)['after_reset'],0)
 def test_balance(self):
  self.assertAlmostEqual(m.q6_detailed_balance(.5)['log_ratio'],0)
 def test_landauer(self):
  self.assertGreater(m.q7_landauer(.5)['heat_lower_bound'],m.q7_landauer(.1)['heat_lower_bound'])
 def test_redundancy(self):
  for e in (.0,.1,.3):
   a=m.q8_redundancy(e)['rows']; self.assertGreaterEqual(a[-1]['mutual_bits']+1e-12,a[0]['mutual_bits'])
 def test_petz(self):
  for e in (.0,.1,.3,.49): self.assertAlmostEqual(m.q9_petz_classical(e)['recovered_accuracy'],1-e)
 def test_drift(self):
  d=m.q10_drift_counterexample(np.random.default_rng(160002)); self.assertTrue(-1<=d['fixed_block_autocorrelation']<=1)
