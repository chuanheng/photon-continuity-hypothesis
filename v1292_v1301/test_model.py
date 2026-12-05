import unittest
from .model import run


class TestPartialAudit(unittest.TestCase):
    @classmethod
    def setUpClass(cls): cls.x=run()

    def test_random_audit(self):
        x=self.x['audit_missing']
        self.assertGreater(x['zero_positive_max'],5)
        self.assertLess(x['zero_positive_max'],12)
        self.assertLess(x['maximum_noncoverage'],.05)
        self.assertAlmostEqual(x['maximum_noncoverage'],x['next_value_zero_probability'])

    def test_shared_measurement(self):
        x=self.x['shared_error_interval']
        self.assertLess(x['interval'][0],x['naive'])
        self.assertLess(x['naive'],.08)
        self.assertGreater(x['interval'][1],.08)
        self.assertAlmostEqual(x['compatible_slope'],.08)

    def test_cluster_day(self):
        x=self.x['day_as_cluster']
        self.assertLess(x['coverage_block'],.8)
        self.assertLess(abs(x['coverage_day']-.95),.012)
