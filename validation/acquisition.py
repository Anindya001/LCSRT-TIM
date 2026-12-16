"""Reproduce record-based thresholds and fixed-delay score validation (Section IV).
The published archive contains the input observations. No physical fast pole is inferred.
Measured relay settling: 5 ms nominal, 10 ms worst case; zero is ideal.
Additional ADC/software latency is not separately characterised.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import csv, hashlib, io, json, lzma, argparse
import numpy as np
import pandas as pd
from scipy.stats import norm
from scipy.special import ndtr
from scipy.optimize import brentq, minimize_scalar
from numba import njit

ROOT=Path(__file__).resolve().parent.parent
DATA=ROOT/'data'
OUT=ROOT/'generated'/'acquisition'
OUT.mkdir(parents=True,exist_ok=True)
DIGEST='de2faf0ef9511542b23cd5d3891c4ddcb4cb9d6925762842c8d63f8e2eac4b9e'
DELAYS=(0,5,10)
RATIOS=(.02,.1,.25,.5,.8,.95)
N=1000
def load():
    raw=lzma.decompress((DATA/'samples.csv.xz').read_bytes())
    assert hashlib.sha256(raw).hexdigest()==DIGEST
    ch={r[0]:float(r[4]) for r in list(csv.reader((DATA/'channel.csv').open()))[1:]}
    groups={}
    for r in csv.DictReader(io.StringIO(raw.decode())):
        if r['run_id'].startswith('SODIUM-') and float(r['time_s'])<=3.5:
            groups.setdefault(r['run_id'],[]).append((float(r['time_s']),float(r['temperature_C'])))
    assert len(groups)==12 and sum(map(len,groups.values()))==1336
    for id,v in groups.items():
        a=np.array(v)
        yield id,a[:,0]-a[0,0],a[:,1],ch[id]

def unit(x): return x/np.linalg.norm(x)
def center(x): return x-x.mean(axis=-1,keepdims=True)
def project(x,bs):
    for b in bs: x=x-(x@b)*b
    return x

def closest(t,y,bs):
    """Positive-amplitude one-mode witness; feasible, not certified global minimum."""
    yc=project(y,bs)
    def fit(tau):
        ec=project(np.exp(-t/tau),bs)
        A=max(0.,yc@ec/(ec@ec));r=yc-A*ec
        return (r@r,A,y-r,r,tau)
    grid=np.geomspace(.001,5,241)
    ec=np.exp(-t[None,:]/grid[:,None])
    for b in bs: ec-=np.outer(ec@b,b)
    rss=yc@yc-np.maximum(0,ec@yc)**2/np.sum(ec*ec,axis=1)
    j=np.argmin(rss);a,b=grid[max(0,j-1)],grid[min(240,j+1)]
    for k in range(55):
        p=a+(b-a)/3;q=b-(b-a)/3
        if fit(p)[0]<fit(q)[0]:b=q
        else:a=p
    return min(fit((a+b)/2),fit(grid[j]),key=lambda x:x[0])

def threshold(t,tau,sd,beta,M=53,bs=None):
    """Local projected information, first-sample amplitude."""
    if bs is None: bs=[unit(np.ones(len(t)))]
    e=unit(project(np.exp(-t/tau),bs))
    der=unit(project(t*np.exp(-t/tau),[*bs,e]))
    f=project(np.exp(-t/(beta*tau)),[*bs,e,der])
    return (norm.ppf(1-.05/(2*M))+norm.ppf(.8))*sd/np.linalg.norm(f)

def external_increment(beta):
    """Exact two-pole serial response increment relative to a physical slow pole."""
    return 100*(brentq(lambda u:(np.exp(-u)-beta*np.exp(-u/beta))/(1-beta)-np.exp(-1),1,4)-1)

def deterministic():
    rows=[]; records=[]
    grid=np.geomspace(.02,.95,61)
    grid[0],grid[-1]=.02,.95
    ratios=np.unique(np.r_[grid,.02,.04,.05,.1,.25,.5,.8,.95,1-np.exp(-.05)])
    assert len(ratios)==68
    # Explicitly retain the plotted endpoints, independent of round-off in geomspace.
    for id,t,y,freq in load():
        C=unit(np.ones(len(t)));rss,A,mu,resid,tau=closest(t,y,[C]);sd=np.sqrt(rss/(len(t)-3))
        tone=[C]
        for trig in (np.sin,np.cos):tone.append(unit(project(trig(2*np.pi*freq*t),tone)))
        trss,*_=closest(t,y,tone);st=np.sqrt(trss/(len(t)-5))
        records.append(dict(record=id,n=len(t),tau_reference_ms=tau*1000,residual_sd_K=sd,first_sample_threshold_K=threshold(t,tau,sd,.1),tone_same_sd_K=threshold(t,tau,sd,.1,bs=tone),tone_reduced_sd_K=threshold(t,tau,st,.1,bs=tone)))
        for b in ratios:
            a=threshold(t,tau,sd,b);z=external_increment(b)
            for d in DELAYS:
                rows.append(dict(record=id,n=len(t),tau_reference_ms=tau*1000,residual_sd_K=sd,beta=b,relay_settling_ms=d,first_sample_threshold_K=a,cutoff_threshold_K=a*np.exp(d/(1000*b*tau)),relative_external_increment_pct=z))
    pd.DataFrame(records).to_csv(OUT/'reference_fits.csv',index=False)
    R=pd.DataFrame(rows);R.to_csv(OUT/'record_thresholds.csv',index=False)
    S=R.groupby(['beta','relay_settling_ms']).agg(median_K=('cutoff_threshold_K','median'),min_K=('cutoff_threshold_K','min'),max_K=('cutoff_threshold_K','max'),external_increment_pct=('relative_external_increment_pct','first')).reset_index().rename(columns={'relay_settling_ms':'delay_ms'})
    S.to_csv(OUT/'record_threshold_summary.csv',index=False)
    assert len(R)==2448 and len(S)==204
    design=[]
    for fs in (16,32,64,128,256):
        t=np.arange(int(np.floor(1.25*fs))+1)/fs
        a=threshold(t,.25,1.,.1,M=1)
        for d in DELAYS:design.append(dict(sampling_Hz=fs,delay_ms=d,cutoff_amplitude_over_noise=a*np.exp(d/25)))
    pd.DataFrame(design).to_csv(OUT/'sampling_design.csv',index=False)
    # Compare plotted points, not floating-point identities of the dense grid.
    ref=pd.read_csv(DATA/'submission'/'record_threshold_summary.csv')
    for row in ref[ref.beta.isin([.02,.05,.1,.25,.5,.8,.95])].itertuples():
        z=S[(S.beta==row.beta)&(S.delay_ms==row.delay_ms)].iloc[0]
        assert np.allclose(z[['median_K','min_K','max_K','external_increment_pct']].to_numpy(float),[row.median_K,row.min_K,row.max_K,row.external_increment_pct],rtol=1e-5,atol=1e-5)
    assert np.allclose(pd.DataFrame(design).cutoff_amplitude_over_noise,pd.read_csv(DATA/'submission'/'sampling_design.csv').cutoff_amplitude_over_noise,rtol=1e-6)
    print('PASS: 12 records, 1336 timestamps, all plotted local thresholds and sampling-design points.')
    return S

@njit
def noise(state,spare,has,kind,n,N,sigma,resid):
    a=np.empty((N,n))
    for i in range(N):
        if kind==0:
            for j in range(n):
                if has:
                    z=spare;has=False
                else:
                    state=(1664525*state+1013904223)&0xffffffff;u=(state+.5)/4294967296
                    state=(1664525*state+1013904223)&0xffffffff;v=(state+.5)/4294967296
                    r=np.sqrt(-2*np.log(u));z=r*np.cos(2*np.pi*v);spare=r*np.sin(2*np.pi*v);has=True
                a[i,j]=sigma*z
        else:
            j=0
            while j<n:
                state=(1664525*state+1013904223)&0xffffffff;start=int(((state+.5)/4294967296)*n)
                for k in range(min(5,n-j)):
                    a[i,j]=resid[(start+k)%n];j+=1
    return a,state,spare,has

def bank(t):
    C=unit(np.ones(len(t)));E=[];Q=[]
    for tau in np.geomspace(.025,2,121):
        e=unit(center(np.exp(-t/tau)));der=unit(project(t*np.exp(-t/tau),[C,e]));E.append(e)
        Q.append(np.array([unit(project(np.exp(-t/(tau*b)),[C,e,der])) for b in np.linspace(.02,.98,53)]))
    return np.array(E),np.array(Q)

def score(Y,E,Q,sigma):
    yy=center(Y);idx=np.argmax(np.maximum(0,yy@E.T),axis=1);out=np.empty(len(yy))
    for k in np.unique(idx):
        m=idx==k;out[m]=np.max(np.abs(yy[m]@Q[k].T)/sigma,axis=1)
    return out

def monte_carlo():
    """Conditionally calibrated score test. Common draws across the delay cases."""
    rng=(20261216,0.,False);records=[];power=[]
    legacy=json.loads((ROOT/'validation'/'legacy_reference.json').read_text())
    for id,t,y,freq in load():
        n=len(y);dt=t[-1]/(n-1);C=unit(np.ones(n))
        rss,A,mu,resid,ts=closest(t,y,[C]);sigma=np.sqrt(rss/(n-3));resid=center(resid);E,Q=bank(t)
        def draw(kind):
            nonlocal rng
            a,*r=noise(*rng,kind,n,N,sigma,resid);rng=tuple(r);return a
        cg=np.sort(score(mu+draw(0),E,Q,sigma))[949];cb=np.sort(score(mu+draw(1),E,Q,sigma))[949]
        ng=np.mean(score(mu+draw(0),E,Q,sigma)>cg);nb=np.mean(score(mu+draw(1),E,Q,sigma)>cb);obs=score(y[None,:],E,Q,sigma)[0]
        records.append(dict(id=id,n=n,tau_raw_ms=ts*1000,raw_sd_K=sigma,gaussian_null_rate=ng,block5_null_rate=nb,observed_exceeds_block5=bool(obs>cb)))
        old=next(q for q in legacy['records'] if q['id']==id)
        assert abs(ts*1000-old['tau_raw_ms'])<.001
        assert abs(ng-old['gaussian_null_rate'])<=.00101 and abs(nb-old['block5_null_rate'])<=.00101
        for beta in RATIOS:
            eg=draw(0);eb=draw(1);tf=ts*beta
            for delay in (dt,0,.005,.010):
                Af=2*np.exp(-delay/tf);alt=mu+Af*np.exp(-t/tf)
                D=np.sqrt(closest(t,alt,[C])[0])/sigma
                p=dict(id=id,beta=beta,delay_ms=delay*1000,first_fast_K=Af,witness_distance=D,gaussian_power_upper=float(ndtr(D-norm.ppf(.95))),gaussian_detector_power=float(np.mean(score(alt+eg,E,Q,sigma)>cg)),block5_detector_power=float(np.mean(score(alt+eb,E,Q,sigma)>cb)))
                if delay==dt:
                    # Historical one-sample delay is only a regression test.
                    q=next(q for q in legacy['power'] if q['id']==id and q['beta']==beta)
                    assert abs(p['gaussian_power_upper']-q['gaussian_power_upper'])<1e-6
                    assert abs(p['gaussian_detector_power']-q['gaussian_detector_power'])<=.00101 and abs(p['block5_detector_power']-q['block5_detector_power'])<=.00101
                else:power.append(p)
    R=pd.DataFrame(power);R.to_csv(OUT/'fixed_delay_record_power.csv',index=False)
    pd.DataFrame(records).to_csv(OUT/'conditional_null_validation.csv',index=False)
    S=R.groupby(['delay_ms','beta']).agg(median_gaussian_upper=('gaussian_power_upper','median'),upper_min=('gaussian_power_upper','min'),upper_max=('gaussian_power_upper','max'),records_upper_below_0p8=('gaussian_power_upper',lambda x:int((x<.8).sum())),median_gaussian_score_power=('gaussian_detector_power','median'),median_block_score_power=('block5_detector_power','median')).reset_index()
    S.to_csv(OUT/'fixed_delay_summary.csv',index=False)
    ref=pd.read_csv(DATA/'submission'/'fixed_delay_summary.csv')
    assert np.allclose(S[['delay_ms','beta','median_gaussian_upper','upper_min','upper_max','records_upper_below_0p8']],ref[['delay_ms','beta','median_gaussian_upper','upper_min','upper_max','records_upper_below_0p8']],atol=1e-6,rtol=0)
    assert np.allclose(S[['median_gaussian_score_power','median_block_score_power']],ref[['median_gaussian_score_power','median_block_score_power']],atol=.00101,rtol=0)
    assert sum(r['observed_exceeds_block5'] for r in records)==8
    print('PASS: fixed-delay Monte Carlo, legacy regression, eight conditional block-score exceedances.')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--thresholds-only',action='store_true',help='Skip the supporting Monte Carlo validation')
    args=parser.parse_args()
    deterministic()
    if not args.thresholds_only:monte_carlo()
