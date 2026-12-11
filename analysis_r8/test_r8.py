import unittest
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from run_all import (GridFit, fit1, fit2_profile, project, serial_ratio, rom,
                     detect, tone_search, read_data, whit, aicc, fitted_max_score)
from legacy import external_ratio, Q

class R8Tests(unittest.TestCase):
    def test_dataset(self):
        r,s=read_data(Path(__file__).parent.parent/'data')
        self.assertEqual(len(r),202)
        self.assertEqual(s.run_id.nunique(),201)
    def test_rom_eigenvalues_and_crossing(self):
        for eta in [.01,.1,1,10,100]:
            for chi in [.25,1,4]:
                f,s=rom(eta,chi)
                A=np.array([[-1.,1.],[1./chi,-(1+eta)/chi]])
                poles=np.sort(-1/np.linalg.eigvals(A));np.testing.assert_allclose(poles,[f,s],rtol=1e-10)
                self.assertAlmostEqual(1-(expm(A*s*external_ratio(f/s))@np.ones(2))[0],Q,places=10)
    def test_serial_bounds(self):
        for b in [.1,.2,.5,1.]:
            self.assertAlmostEqual(serial_ratio(1,b),external_ratio(b),places=10)
            self.assertGreater(serial_ratio(3,b),serial_ratio(2,b));self.assertGreater(serial_ratio(2,b),serial_ratio(1,b))
        self.assertEqual(serial_ratio(0,.5),1.)
    def test_positive_modes(self):
        t=np.arange(0,4,.05);y=20+4*np.exp(-t/.18)+2*np.exp(-t/1.1)
        rss,c,mu=project(t,y,[.18,1.1]);np.testing.assert_allclose(c,[20,4,2],atol=1e-9);self.assertLess(rss,1e-20)
        g=fit2_profile(t,y,ngrid=25);self.assertAlmostEqual(g['fast'],.18,places=4);self.assertAlmostEqual(g['slow'],1.1,places=3)
        _,c,_=project(t,20-2*np.exp(-t/.18),[.18]);self.assertEqual(c[-1],0)
    def test_tone_and_grid(self):
        t=np.arange(112)*.0312;nu=2-50*.0312;y=250+9*np.exp(-t/.24)+.2*np.cos(2*np.pi*nu*np.arange(len(t)))
        g=fit1(t,y,nu=nu);self.assertAlmostEqual(g['tau'],.24,places=6);gf=GridFit(t,nu,1024);self.assertAlmostEqual(gf.estimate(y)[0],.24,places=4);self.assertAlmostEqual(tone_search(y-(250+9*np.exp(-t/.24))),nu,places=5)
    def test_delay_scaling(self):
        t=np.arange(112)*.0312;y=250+9*np.exp(-t/.24)+np.random.default_rng(1).normal(0,.1,len(t));f=fit1(t,y)
        a=detect(t,f,None,0,.1,0);b=detect(t,f,None,0,.1,.0312)
        self.assertAlmostEqual(b/a,np.exp(.0312/(.1*f['tau'])),places=10)
    def test_boot_grid(self):
        t=np.arange(112)*.0312;mu=250+9*np.exp(-t/.24);r=np.random.default_rng(10).normal(0,.1,(5,len(t)));y=mu+r;gf=GridFit(t,ngrid=1024);est=gf.estimate(y);ref=np.array([fit1(t,z)['tau'] for z in y]);np.testing.assert_allclose(est,ref,atol=1e-4)
        b=gf.boot(y,gf.fitted(y,est),5,20,np.random.default_rng(2));self.assertEqual(b.shape,(5,20));self.assertTrue(np.isfinite(b).all())
    def test_fitted_search(self):
        t=np.arange(112)*.0312;g=GridFit(t);r=np.random.default_rng(12);Y=250+9*np.exp(-t/.24)+r.normal(0,.1,(12,len(t)));ratios=np.geomspace(.05,.9,10);v=fitted_max_score(g,Y,ratios);self.assertEqual(v.shape,(12,));self.assertTrue(np.isfinite(v).all());self.assertTrue((v>=0).all())
    def test_whitening(self):
        x=np.array([1.,2.,4.]);np.testing.assert_allclose(whit(x,.5),[np.sqrt(.75),1.5,3])
    def test_aicc(self):
        self.assertGreater(aicc(1,100,6),aicc(1,100,4))
if __name__=='__main__':unittest.main()
