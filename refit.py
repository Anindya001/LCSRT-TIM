"""Recompute Fig. 3(a) and Fig. 4 directly from the released observations.
Estimator and endpoint rule from LCSRT-TIM commit ae384dd0ff26.
"""
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']: os.environ[k]='1'
from pathlib import Path
import hashlib,lzma
import pandas as pd
import numpy as np
from scipy.ndimage import median_filter
from estimator import PairGrid
D=Path(__file__).resolve().parent/'data'
Q=1-np.exp(-1)
def crossing(t,y,tail=20,median=5):
    t=np.asarray(t)-t[0]; y=np.asarray(y); duration=t[-1]
    last=y[t>=duration-min(tail,.2*duration)]; a=np.median(y[:3]); b=np.median(last)
    shift=np.median(last[len(last)//2:])-np.median(last[:len(last)//2]); span=b-a
    if abs(span)<15 or abs(shift)>.03*abs(span):return np.nan,a,b,shift
    z=(median_filter(y,size=median,mode='nearest')-a)/span
    i=np.flatnonzero(z>=Q)
    if len(i)==0 or i[0]==0:return np.nan,a,b,shift
    j=i[0];return t[j-1]+(Q-z[j-1])*(t[j]-t[j-1])/(z[j]-z[j-1]),a,b,shift


s=D/'samples.csv.xz'
assert hashlib.sha256(lzma.decompress(s.read_bytes())).hexdigest()=='de2faf0ef9511542b23cd5d3891c4ddcb4cb9d6925762842c8d63f8e2eac4b9e'
raw=pd.read_csv(s); meta=pd.read_csv(D/'runs.csv')
assert len(raw)==151327 and raw.run_id.nunique()==201
runs=raw.groupby('run_id')
out=[]; traces={}; fits=[]
for r in meta.itertuples():
    if r.run_id not in runs.groups:continue
    df=runs.get_group(r.run_id)
    y=df.temperature_C.to_numpy()
    t=df.time_s.to_numpy();t=t-t[0]
    assert np.all(np.diff(t)>0)
    if r.protocol=='LCSR':
        use=t<={'Water':4.,'Sodium':3.5,'Air':np.inf}[r.medium]
        fit=PairGrid(t[use],n=64).fit(y[use])
        fits.append(dict(run_id=r.run_id,**{k:fit[k] for k in ('tau1','slow','fast','t63','tail','identified')}))
    if r.medium!='Air' or r.campaign!='Base workbook':continue
    cut=t<=240
    v,a,b,_=crossing(t[cut],y[cut])
    vfull=crossing(t,y)[0]
    out.append(dict(run_id=r.run_id,T=r.nominal_C,protocol=r.protocol,short=v,full=vfull))
    if r.nominal_C==250:
        traces[r.run_id]=pd.DataFrame(dict(run_id=r.run_id,protocol=r.protocol,t_s=t[cut],normalised=(median_filter(y[cut],size=5,mode='nearest')-a)/(b-a)))
A=pd.DataFrame(out)
assert len(A)==103
F=pd.DataFrame(fits)
F.to_csv(D/'primary_refits.csv',index=False)
R=pd.read_csv(D/'reconstruction.csv')
j=F.merge(R,on='run_id',suffixes=('','_arch'))
assert len(j)==131
print('Identified count',F.identified.sum(),'of',len(F))
print('Stable crossing max difference (s)',(j.t63-j.t63_arch).abs()[j.reportable].max())
assert (j.identified==j.identified_arch).all()
C=A.groupby(['T','protocol']).short.median().unstack()
selected=[]
for name,g in A[A['T']==250].groupby('protocol'):
    best=g.loc[(g.short-C.loc[250,name]).abs().idxmin(),'run_id']
    selected.append(traces[best])
pd.concat(selected).to_csv(D/'air_250.csv',index=False)
L=A.query("protocol=='LCSR'").merge(F,on='run_id')
P=A.query("protocol=='Plunge'")
assert len(L)==33 and len(P)==35
U=L.groupby('T').agg(n=('run_id','size'),one=('tau1','median'),tail=('tail','median'),exact=('t63','median'))
U['plunge_median']=P.groupby('T').full.median()
U=U.join(C.rename(columns={'Plunge':'plunge_240','Reverse plunge':'reverse_240','LCSR':'lcsr_240'}))
for label in ('one','exact','tail'):
    err=U[label]-U.plunge_median
    U['error_'+label+'_pct']=err*100/U.plunge_median
    print(label,'RMS',np.sqrt(np.mean(err**2)),'MARE',U['error_'+label+'_pct'].abs().mean())
print(U.round(3).to_string())
U.to_csv(D/'air_recalculated.csv')

# For effective time constants, restrict logged time before resetting the clock.
# The two-pole reconstruction above uses elapsed time after resetting the clock.
from scipy.optimize import minimize_scalar
electrical=[]
for r in meta.itertuples():
    if r.run_id not in runs.groups or r.protocol!='LCSR' or r.medium=='Air':continue
    frame=runs.get_group(r.run_id)
    cut=frame.time_s<={'Water':4.,'Sodium':3.5}[r.medium]
    x=frame.time_s.to_numpy()[cut]; x=x-x[0]
    b=frame.temperature_C.to_numpy()[cut]
    def loss(tau):
        e=np.exp(-x/tau)
        e-=e.mean()
        res=b-b.mean()-e*((e@b)/(e@e))
        return res@res
    fit=minimize_scalar(loss,bounds=(.001,5),method='bounded',options={'xatol':1.e-12})
    assert fit.success
    electrical.append(dict(run_id=r.run_id,n_logged=len(x),effective_s=fit.x))
v=pd.DataFrame(electrical)
v.to_csv(D/'electrical_refits.csv',index=False)
comparison=v.merge(pd.read_csv(D/'effective_decay_uncertainty.csv'),on='run_id',validate='1:1')
assert len(comparison)==43
print('Maximum one-mode deviation (s)',abs(comparison.effective_s-comparison.tau_s).max())
