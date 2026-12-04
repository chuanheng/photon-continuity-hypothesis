import unittest
from .model import run


class TestJointControls(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r = run()

    def test_window(self):
        x=self.r["detection_window"]
        self.assertAlmostEqual(x["measured"],x["analytic"],delta=.004)
        self.assertGreater(x["ideal"]-x["analytic"],.08)

    def test_dephasing(self):
        x=self.r["independent_dephasing"]
        self.assertLess(x["coherence"],.5*x["coherence_no_dephasing"])
        self.assertAlmostEqual(x["trace_error"],0.)

    def test_reversal(self):
        x=self.r["reference_reversal"]
        self.assertAlmostEqual(x["odd_real"],.23)
        self.assertNotAlmostEqual(x["power_odd"],.23)

    def test_background(self):
        x=self.r["shared_background"]
        self.assertAlmostEqual(x["covariance"],.08,delta=.004)
        self.assertAlmostEqual(x["independently_shifted"],0.,delta=.004)

    def test_slew(self):
        x=self.r["reversal_hysteresis"]
        self.assertAlmostEqual(x["naive"],.24)
        self.assertAlmostEqual(x["direct"],.18)

    def test_chirp(self):
        x=self.r["chirped_overlap"]
        self.assertAlmostEqual(x["overlap2"],x["theory"],places=12)
        self.assertGreater(x["hom_coincidence"],.18)

    def test_dark(self):
        x=self.r["dark_loss_inversion"]
        self.assertAlmostEqual(x["inverse"],.3)
        self.assertGreater(x["naive"]-.3,.15)

    def test_monitor(self):
        x=self.r["monitor_conditioning"]
        self.assertGreater(x["conditioned"]-x["unconditional"],.1)

    def test_extinction(self):
        x=self.r["extinction_bound"]
        self.assertAlmostEqual(x["maximum_shift"],.01407)
        self.assertAlmostEqual(x["minimum_shift"],-.01393)

    def test_joint(self):
        x=self.r["joint_heldout_fit"]
        self.assertGreater(x["restricted_holdout"],.01)
        self.assertLess(x["expanded_holdout"],1e-12)
