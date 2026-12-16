"""Experimental-only ROM consistency analysis.
Source: archived water_summary.csv and reconstruction.csv.
No external numerical thermal calibration is used. The four modal pairs are
records passing the archived combined numerical screens. All fits are
descriptive, not independent identification of physical thermal parameters.
"""
import numpy as np
from scipy.optimize import least_squares

from pathlib import Path
import pandas as pd
ROOT=Path(__file__).resolve().parent.parent

def trend(p,n):
    return p[0]+p[1]/(1+n/p[2])

def fit_trend(n,y):
    return least_squares(lambda p:trend(p,n)-y,[.22,.48,90],
                         bounds=([0,0,.01],[10,10,1e5]),
                         xtol=1e-13,ftol=1e-13,gtol=1e-13).x

def rms(x):
    return np.sqrt(np.mean(np.asarray(x)**2))

def invariant(p,s):
    k,t0=np.polyfit(p,s,1)
    return t0,k,1/(k*t0-1)

def analyse():
    water=pd.read_csv(ROOT/'data/water_summary.csv').sort_values('rpm')
    rec=pd.read_csv(ROOT/'data/reconstruction.csv')
    selected=rec[(rec.medium=='Water')&rec.identified&rec.reportable&rec.all_scenarios_identified].copy()
    assert set(selected.run_id)=={'WATER-175','WATER-177','WATER-179','WATER-191'}
    n=water.rpm.to_numpy();med=water['median'].to_numpy()
    p=fit_trend(n,med)
    t0,k,chi=invariant(selected.fast.to_numpy()*selected.slow.to_numpy(),
                       selected.fast.to_numpy()+selected.slow.to_numpy())
    return water,selected,p,t0,k,chi

if __name__=="__main__":
    water,z,p,t0,k,chi=analyse()
    n=water.rpm.to_numpy();med=water['median'].to_numpy()
    loo=[trend(fit_trend(np.delete(n,i),np.delete(med,i)),n[i])-med[i] for i in range(len(n))]
    P=z.fast.to_numpy()*z.slow.to_numpy();S=z.fast.to_numpy()+z.slow.to_numpy()
    ii=[invariant(np.delete(P,i),np.delete(S,i))[0] for i in range(4)]
    u=t0/z.slow;beta=z.fast/z.slow
    pr=beta**2*(1-u)/(u-beta)
    print('Empirical fit:',p,'RMS ms:',1000*rms(trend(p,n)-med),'LOO RMS ms:',1000*rms(loo))
    print('Invariant tau0 kappa chi:',t0,k,chi,'RMS ms:',1000*rms(S-t0-k*P))
    print('Leave-one-record-out intercept range ms:',1000*min(ii),1000*max(ii))
    print(pd.DataFrame({'run_id':z.run_id,'cutoff_ratio':pr,'first_sample_ratio':z.amp_fast/z.amp_slow}).to_string(index=False))
