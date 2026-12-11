import unittest
import numpy as np
from scipy.linalg import expm
from analyse import fit, external_ratio, bootstrap_grid, Q, crossing
class Tests(unittest.TestCase):
    def test_fit(self):
        t=np.arange(1,150)*.0312;y=250+9*np.exp(-t/.24)
        self.assertAlmostEqual(fit(t,y)[0],.24,places=7)
        self.assertAlmostEqual(fit(t,y+.2*t,True)[0],.24,places=7)
    def test_nonunique(self):
        for f in [.024,.1,.12]:
            ls,lf=1/.24,1/f;a=(ls+lf)/2;b=np.sqrt((a-ls)*(lf-a));d=ls+lf-a
            C=np.diag([1,(a/b)**2]);g=a;h=C[1,1]*d-g;K=np.array([[g,-g],[-g,g+h]])
            A=-np.linalg.solve(C,K);e,v=np.linalg.eig(A);slow=v[:,np.argmax(e)];slow*=np.sign(slow[0]);self.assertTrue((slow>0).all());self.assertGreater(h,0)
            t=.24*external_ratio(f/.24);self.assertAlmostEqual((np.ones(2)-expm(A*t)@np.ones(2))[0],Q,places=10)
            self.assertAlmostEqual((expm(A*t)@slow)[0]/slow[0],np.exp(-t/.24),places=10)
    def test_limits(self):
        self.assertEqual(external_ratio(0),1);self.assertAlmostEqual(external_ratio(1),2.14619322,places=7);self.assertTrue(np.all(np.diff([external_ratio(x) for x in np.linspace(0,1,40)])>0))
    def test_boot_grid(self):
        t=np.arange(100)*.0312;mu=250+9*np.exp(-t/.24);res=.1*np.random.default_rng(3).normal(size=len(t));r=np.random.default_rng(4);x=bootstrap_grid(t,mu,res,5,50,r)
        from analyse import blocks
        r=np.random.default_rng(4);ref=np.array([fit(t,mu+blocks(r,res,5))[0] for _ in range(50)]);self.assertLess(np.max(abs(x-ref)),.0001)
    def test_crossing(self):
        t=np.linspace(0,240,2401);y=200+60*np.exp(-t/20);v,*_=crossing(t,y);self.assertLess(abs(v-20),.2)
if __name__=='__main__':unittest.main()
