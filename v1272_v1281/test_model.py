import unittest
import numpy as np
from .model import run


class TestIndependentCalibration(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.results = run()

    def test_bandwidth(self):
        x=self.results["phase_transfer"]
        self.assertGreater(x["mean_overlap2"][0]-x["mean_overlap2"][1],.24)
        np.testing.assert_allclose(x["mean_overlap2"],x["theory"],atol=.005)

    def test_phase_cycle(self):
        x=self.results["phase_cycle"]
        self.assertGreater(x["unpaired_error"],.01)
        self.assertLess(x["paired_error"],1e-14)

    def test_rearming(self):
        x=self.results["rearm_rank"]
        self.assertEqual(x["full_rank"],4)
        self.assertAlmostEqual(x["joint_prediction_error"],.015)
        self.assertAlmostEqual(x["joint_interaction"],-.015)
