"""Exploratory third-mode check, not calibrated model selection or a reported crossing."""
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
from pathlib import Path
import sys,itertools
import numpy as np
import pandas as pd
from scipy.optimize import nnls,minimize,brentq
from scipy.linalg import expm
ROOT=Path(__file__).resolve().parent;sys.path.insert(0,str(ROOT.parent/'analysis_r8'))
import run_all as r8

def serial_crossing(p):
    p=np.asarray(p);A=np.diag(-1/p);A[np.arange(1,len(p)),np.arange(len(p)-1)]=1/p[1:];return brentq(lambda t:(expm(A*t)@np.ones(len(p)))[-1]-np.exp(-1),0,40*max(p))

def main():
    out=ROOT/'results';r,S=r8.read_data(ROOT.parent/'data');F=pd.read_csv(out/'reconstruction.csv').set_index('run_id');rows=[]
    for a in r.itertuples():
        if a.run_id not in F.index:continue
        d=S[S.run_id==a.run_id];t=d.time_s.to_numpy();y=d.temperature_C.to_numpy();t=t-t[0]
        m=np.ones(len(t),bool) if a.medium=='Air' else t<=(4 if a.medium=='Water' else 3.5);t=t[m];y=y[m];z=y-y.mean();n=len(t);lo=np.log(np.min(np.diff(t))/4);hi=np.log(t[-1]*10);grid=np.linspace(lo,hi,12)
        def calc(x):
            X=np.exp(-t[:,None]/np.exp(x));X-=X.mean(axis=0)
            try:c,rss=nnls(X,z,maxiter=100);return rss*rss,c
            except (RuntimeError,np.linalg.LinAlgError):return np.inf,np.zeros(3)
        starts=[(calc(np.array(x))[0],x) for x in itertools.combinations(grid,3)]
        f=F.loc[a.run_id];pair=np.log([f.fast,f.slow]);starts.extend((calc(np.sort(np.r_[pair,q]))[0],np.sort(np.r_[pair,q])) for q in grid if np.min(abs(pair-q))>.001)
        best=min(starts,key=lambda x:x[0]);base=max(best[0],1e-15)
        for _,x in sorted(starts,key=lambda x:x[0])[:3]:
            sol=minimize(lambda z:calc(z)[0]/base,x,method='SLSQP',bounds=[(lo,hi)]*3,constraints=[{'type':'ineq','fun':lambda z:np.diff(z)-1e-4}],options={'maxiter':80,'ftol':1e-10})
            val=calc(sol.x)[0]
            if sol.success and val<best[0] and min(np.diff(sol.x))>=.000099:best=(val,sol.x)
        rss,c=calc(best[1]);p=np.exp(best[1]);a2=r8.aicc(f.rss,n,6);a3=r8.aicc(rss,n,8);edge=bool(p[0]<=np.exp(lo)*1.01 or p[-1]>=np.exp(hi)*.99 or min(c)<1e-5*max(c.sum(),1e-12) or max(p[:-1]/p[1:])>.95)
        rows.append(dict(run_id=a.run_id,medium=a.medium,rss3=rss,delta_aicc_3_vs_2=a2-a3,fast=p[0],middle=p[1],slow=p[2],amp_fast=c[0],amp_middle=c[1],amp_slow=c[2],boundary_or_degenerate=edge,t63_candidate=serial_crossing(p)))
    D=pd.DataFrame(rows);D.to_csv(out/'model_order_3.csv',index=False);A=pd.read_csv(out/'reconstruction.csv');A=A[(A.medium=='Air')&(A.campaign=='Base workbook')][['run_id','T']].merge(D,on='run_id');Q=A.groupby('T').t63_candidate.median().rename('three_candidate_median').reset_index();Q.to_csv(out/'air_three_mode_comparison.csv',index=False);print(D.groupby('medium').agg(n=('run_id','size'),favours_3=('delta_aicc_3_vs_2',lambda x:(x>10).sum()),boundary=('boundary_or_degenerate','sum')).to_string())
if __name__=='__main__':main()
