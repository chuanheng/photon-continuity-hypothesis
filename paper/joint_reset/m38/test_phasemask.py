import unittest
import numpy as np
import phasemask as p

class PhaseTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.x=p.run()
    def test_dephase(self):
        self.assertLess(self.x['v16.08']['max_error'],1e-13)
        np.testing.assert_array_equal(p.signs.T@p.signs,4*np.eye(4))
    def test_shared(self):
        self.assertAlmostEqual(self.x['v16.09']['shared'],1)
    def test_tv(self):
        self.assertEqual(self.x['v16.10']['distribution_tv'],1)
        self.assertEqual(len(p.subsets),14)
    def test_unknown(self):
        rows=[[2,1,0,0,1],[0,1,2,0,1]]
        x=p.audit(4,rows,0,0,0)
        self.assertEqual(x['score'],.75)
        z=p.audit(8,[[1,1,1,1,4],[2,2,2,2,0]],0,0,0)
        self.assertEqual(z['score'],.375)
        self.assertEqual(z['missing_floor'],z['score'])
        self.assertEqual(x,p.audit(4,rows[::-1],0,0,0))
        self.assertRaises(ValueError,p.audit,5,rows,0,0,0)
    def test_bias(self):
        for row in self.x['v16.12']:
            self.assertAlmostEqual(row['observed'],2*row['tv'])
    def test_informed(self):
        self.assertAlmostEqual(self.x['v16.13']['informed'],1)
    def test_buffer(self):
        d=self.x['v16.14']
        self.assertLess(d['center_success'],d['equal_success'])
        self.assertGreater(d['equal_success'],.9)
        self.assertLessEqual((np.sqrt(np.log(56000))+np.sqrt(np.log(560)))/np.sqrt(d['n']),p.D)
    def test_runtime(self):
        x=self.x['v16.15']
        self.assertAlmostEqual(x['hours'][0]['combined']/x['hours'][2]['combined'],100)
    def test_loss(self):
        self.assertAlmostEqual(self.x['v16.16']['after'],0)
        self.assertAlmostEqual(self.x['v16.16']['diagonal_after'],1)
    def test_design(self):
        self.assertRaises(ValueError,p.design,0)
        self.assertGreater(p.design(p.D-.001)['buffered'],p.design()['buffered'])
