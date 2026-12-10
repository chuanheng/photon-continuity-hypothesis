import unittest

from .reset_budget import joint_reset_witness


class TestJointReset(unittest.TestCase):
    def test_ordinary_counterexample_and_observable_threshold(self):
        result = joint_reset_witness()
        self.assertAlmostEqual(result["marginal_distance"], 0.)
        self.assertAlmostEqual(result["joint_distance"], 1.)
        self.assertGreater(result["ordinary_gap"], .024)
        self.assertLessEqual(result["ordinary_gap"], result["ordinary_bound"])
        self.assertGreater(result["lower_gap_95"], result["ordinary_bound"])
