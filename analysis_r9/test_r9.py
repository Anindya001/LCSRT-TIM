import os
os.environ['OPENBLAS_NUM_THREADS']='2'
import unittest
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import expm
from estimator import ext,PairGrid,bootstrap
from historical import tables
class TestR9(unittest.TestCase):
    def test_original(self):
        self.assertAlmostEqual(float(ext(11.1,58)),brentq(lambda t:(58*np.exp(-t/58)-11.1*np.exp(-t/11.1))/46.9-np.exp(-1),58,100),places=8)
    def test_limits(self):
        self.assertAlmostEqual(float(ext(0,1)),1,places=9);self.assertAlmostEqual(float(ext(1,1)),2.1461932206,places=8)
    def test_state_space(self):
        for f,s in [(0.01,1),(.5,1),(.999999,1)]:
            A=np.array([[-1/f,0],[1/s,-1/s]]);x=expm(A*float(ext(f,s)))@np.ones(2);self.assertAlmostEqual(x[1],np.exp(-1),places=7)
    def test_fit(self):
        t=np.linspace(0,6,220);y=30+4*np.exp(-t/.2)+8*np.exp(-t/1.2);g=PairGrid(t);f=g.fit(y);self.assertAlmostEqual(f['fast'],.2,places=4);self.assertAlmostEqual(f['slow'],1.2,places=4)
    def test_signed(self):
        t=np.linspace(0,6,220);y=30-.5*np.exp(-t/.2)+8*np.exp(-t/1.2);g=PairGrid(t,signed=True);f=g.fit(y);self.assertAlmostEqual(f['fast'],.2,places=4);self.assertLess(f['amp_fast'],0)
    def test_null(self):
        t=np.linspace(0,6,220);y=30+8*np.exp(-t/1.2);g=PairGrid(t);f=g.fit(y);self.assertFalse(f['identified'])
    def test_batch(self):
        t=np.linspace(0,6,220);y=30+4*np.exp(-t/.2)+8*np.exp(-t/1.2);g=PairGrid(t);p=g.batch(np.vstack([y,y+100]));np.testing.assert_allclose(p,np.tile([.2,1.2],(2,1)),rtol=.04)
    def test_historical(self):
        a,b,c,d=tables();self.assertEqual((len(a),len(b),len(c),len(d)),(45,12,5,16));self.assertAlmostEqual(a[(a.current_A==1)&(a.heating_s==120)].rise_K.iloc[0],49.1);self.assertEqual(b.loc[(b['T']==350)&(b.v==5),'workbook_summary_ms'].iloc[0],300)
if __name__=='__main__':unittest.main()
