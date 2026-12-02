import unittest

from .model import run


class OpticalControls(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = run()

    def test_loss_return(self):
        result = self.data["coherent_loss_return"]
        self.assertAlmostEqual(result["return_amplitude"], 1.)
        self.assertAlmostEqual(result["fresh_amplitude"], .64)
        self.assertAlmostEqual(result["fresh_added_thermal"], .1476)

    def test_dead_time(self):
        result = self.data["detector_dead_time"]
        self.assertAlmostEqual(result["next_given_click"], 0.)
        self.assertAlmostEqual(result["stationary"], result["exact"], delta=.004)

    def test_entanglement(self):
        rows = self.data["entanglement_witness"]["rows"]
        self.assertGreater(rows[0][2], 0)
        self.assertLess(rows[1][2], 0)
        self.assertGreater(rows[2][1], .5)

    def test_reset(self):
        result = self.data["imperfect_reset"]
        self.assertAlmostEqual(result["recovered_x"], .15)
        self.assertAlmostEqual(result["coherent_leakage"], .05)

    def test_phase_noise(self):
        result = self.data["non_gaussian_phase"]
        self.assertGreater(result["gaussian"][1]-result["binary"][1], .25)

    def test_carryover(self):
        result = self.data["order_carryover"]
        self.assertEqual([result["alternating"][0], result["balanced_lags"][0]], [1,2])
        self.assertAlmostEqual(result["balanced_lags"][2][1], .14)

    def test_drift(self):
        result = self.data["drift_reference_budget"]
        self.assertLess(result["same_block_rms"], result["stale_rms"]/3)

    def test_local_oscillator(self):
        result = self.data["finite_local_oscillator"]
        self.assertAlmostEqual(result["quadrature_mean"], 4., delta=.025)
        self.assertAlmostEqual(result["quadrature_variance"], result["exact_variance"], delta=.03)

    def test_saturation(self):
        result = self.data["saturation_g2"]
        self.assertAlmostEqual(result["incident_g2"], 1.)
        self.assertAlmostEqual(result["click_g2"][0], 1.)
        self.assertLess(result["saturated_count_proxy"], .7)

    def test_heldout(self):
        result = self.data["heldout_decay"]
        self.assertAlmostEqual(result["two_mode_hankel"], result["lag2_variance_formula"])
        self.assertGreater(result["one_mode_error"], .1)
