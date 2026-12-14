"""Exploratory sodium flow analysis. Inputs are the frozen R18 electrical fit tables.
No estimate is an external fluid-step time. Run with Python 3.10+.
"""
import math
from pathlib import Path
from itertools import permutations
import numpy as np
import pandas as pd
from scipy.stats import t, chi2, f

D=Path(__file__).resolve().parent/'data'
data=pd.read_csv(D/'effective_decay_uncertainty.csv').query("medium=='Sodium'").sort_values(['T','v'])
fits=pd.read_csv(D/'fit_sensitivity.csv')
assert len(data)==12 and not data.duplicated(['T','v']).any()
for k in (1,5,10):
    sd=fits.query("kind=='bootstrap' and mode=='raw' and block==@k").set_index('run_id').bootstrap_sd_s
    data['u'+str(k)]=1000*data.run_id.map(sd)
data['ms']=1000*data.tau_s
data['tone']=1000*data.tone_tau_s
for name,mode,drift in [('drift','raw',True),('tone_drift','tone',True)]:
    ss=fits.query("kind=='scenario' and mode==@mode and window_s==3.5 and omit_s==0 and drift==@drift")
    data[name]=1000*data.run_id.map(ss.set_index('run_id').tau_s)
data['historical']=data.run_id.map(pd.read_csv(D/'sodium_comparison.csv').set_index('run_id').thesis_ms)
def analyse(a,col='ms',perm=True):
    z=a['T'].to_numpy()
    y=a[col].to_numpy()
    groups=[z==i for i in sorted(set(z))]
    v=a.v.to_numpy()
    span=np.ptp(v)
    x=v-v.mean()
    assert all(abs(x[g].sum())<1e-10 for g in groups)
    X=np.column_stack([*groups,x])
    df=len(a)-len(groups)-1
    pinv=np.linalg.pinv(X)
    b=pinv@y
    e=y-X@b
    delta=b[-1]*span
    se=span*np.sqrt(e@e/df/(x@x))
    robust=span*np.linalg.norm(pinv[-1]*e/(1-np.diag(X@pinv)))
    out=dict(v_min=min(v),v_max=max(v),temperature='common' if len(groups)>1 else str(int(z[0])),fit=col,n=len(y),
             slope=b[-1],change_ms=delta,df=df,se_ms=se,hc3_se_ms=robust)
    for level in [90,95]:
        h=t.ppf(.5+level/200,df)*se
        out['lo'+str(level)]=delta-h
        out['hi'+str(level)]=delta+h
    for label,u in [('ols',se),('hc3',robust)]:
        for pc in [5,10]:
            out[f'{label}_tost_{pc}pct']=t.sf((2.5*pc-abs(delta))/u,df)
    if len(groups)==2:
        full=np.column_stack([X,x*groups[0]])
        resid=y-full@np.linalg.lstsq(full,y,rcond=None)[0]
        out['interaction_p']=f.sf((e@e/(resid@resid)-1)*(df-1),1,df-1)
    if perm:
        # Enumerate every within-temperature relabelling under exchangeability.
        dist=np.array([0.0])
        for g in groups:
            vals=np.array(list(permutations(y[g])))@x[g]
            dist=np.add.outer(dist,vals).ravel()
        assert len(dist)==math.prod(math.factorial(sum(g)) for g in groups)
        out.update(permutations=len(dist),permutation_p=np.mean(abs(dist)>=abs(y@x)-1e-9))
    if col=='ms':
        # Conditional precision only. No variance for independent run effects is included.
        for k in [1,5,10]:
            w=1/a['u'+str(k)].to_numpy()**2
            Q=sum(w[g]@((y[g]-np.average(y[g],weights=w[g]))**2) for g in groups)
            out.update({f'Q{k}':Q,f'Q{k}_p':chi2.sf(Q,len(y)-len(groups))})
    return out

rows=[]
for lo,hi in [(0,5),(0,6),(0,7),(3,6)]:
    a=data[data.v.between(lo,hi)]
    for u in [a,*[g for _,g in a.groupby('T')]]:
        rows.append(analyse(u))
    for col in ['tone','drift','tone_drift','historical']:
        if a[col].notna().all(): rows.append(analyse(a,col,False))
results=pd.DataFrame(rows)
results.to_csv(D/'flow_tests.csv',index=False)
print(results.query("fit=='ms' or (v_max==6 and v_min==0)").round(5).to_string(index=False))
