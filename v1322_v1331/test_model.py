import unittest
from .model import run


class TestPartialOpticalAudit(unittest.TestCase):
    @classmethod
    def setUpClass(cls): cls.x=run()

    def test_visibility_envelope(self):
        x=self.x['spectral_amplitude_vs_phase']
        self.assertAlmostEqual(x['unit_phase_bound'],x['grid_max'])
        self.assertLess(x['unit_phase_bound'],.44)
        self.assertLess(x['uncorrected_visibility'], x['grid_max'])

    def test_ratio(self):
        x=self.x['ratio_pilot_bias']
        self.assertGreater(x['mean_ratio'],1.1*x['plug_in'])
        self.assertLess(abs(x['expected_ratio']-x['mean_ratio']),.0001)

    def test_erasure(self):
        x=self.x['erasure_joint_observation']
        self.assertAlmostEqual(x['heralded_fidelities'][0],x['heralded_fidelities'][1])
        self.assertAlmostEqual(x['heralded_fidelities'][0],.95)
        self.assertAlmostEqual(x['unconditional_trace_distance'],.51)

    def test_swap(self):
        x=self.x['detector_swap_interaction']
        self.assertAlmostEqual(x['interaction'],-.04)
        self.assertLess(x['setting_gaps'][1],0.)
        self.assertGreater(x['setting_gaps'][0],0.)
        self.assertAlmostEqual(x['additive_max_error'],.01)
