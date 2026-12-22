import unittest
from tempfile import TemporaryDirectory
from missing import *

class Missing(unittest.TestCase):
    def test_X(self):
        d=run()['28']
        self.assertAlmostEqual(missed_x(d['U'],d['peak']),d['peak'])
        self.assertLess(d['peak'],.9999)
        self.assertGreater(d['min_slack'],0)
        with self.assertRaises(ValueError): missed_x(1,1.1)
    def test_Z(self):
        d=run()['29']
        z=np.array(d['raw'])
        latent=z[:2]+np.array([[2,0,0],[0,2,0]])/150
        np.testing.assert_allclose(latent[0],latent[1])
        np.testing.assert_allclose(latent@G.T,[[.11,.09,.3]]*2)
        self.assertAlmostEqual(d['min_loss'],z[2].sum())
        self.assertAlmostEqual(d['naive'],run()['28']['U'])
        self.assertEqual(d['corrected'],1.)
    def test_box(self):
        rng=np.random.default_rng(seed+1)
        for _ in range(1000):
            z=rng.dirichlet(np.ones(9)).reshape(3,3)
            t=rng.random(3)*z[2]
            v=(w*(z[:2]+[t,z[2]-t])).sum()
            r=envelope(z)
            self.assertLessEqual(v,r['naive']+r['debit']+1e-13)
    def test_fixture(self):
        a=read(Path(__file__).with_name('fixture.csv'),6)
        self.assertEqual(a[1,2,1],1)
        self.assertEqual(a[0,2,2],1)
        self.assertAlmostEqual(diagnose(a)['h'],2/3)
    def test_reject(self):
        src=Path(__file__).with_name('fixture.csv').read_text()
        with TemporaryDirectory() as d:
            f=Path(d)/'a.csv'
            for x in (src.replace('4,Z','3,Z'),src.replace('N','drop'),src.replace('?,','',1),src.replace('X,','Z,'),src.replace('slot','id')):
                f.write_text(x)
                with self.assertRaises(ValueError): read(f,6)
            f.write_text(src)
            with self.assertRaises(ValueError): read(f,7)
