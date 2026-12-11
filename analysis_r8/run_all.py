#!/usr/bin/env python3
"""LCSRT-TIM R8: independent regeneration from curated observations.
All uncertainty intervals are conditional; model scenarios are not probabilities.
Run from any directory; see README_R8.md. No external data access.
"""
import os
for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[v]='2'
import argparse, hashlib, json, platform, sys
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.optimize import minimize, minimize_scalar, brentq
from scipy.stats import norm, chi2, linregress, kruskal, t as student
from scipy.linalg import expm
from scipy.signal import periodogram
from scipy.special import gammainc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from legacy import fit, crossing, external_ratio, save, Q, COL

SEED=2026
EXPECTED='de2faf0ef9511542b23cd5d3891c4ddcb4cb9d6925762842c8d63f8e2eac4b9e'

def read_data(path):
    p=path/'samples.csv'
    if not p.exists():p=path/'samples.csv.xz'
    import lzma
    raw=lzma.decompress(p.read_bytes()) if p.suffix=='.xz' else p.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:raise ValueError('Sample digest differs from released R7 data')
    s=pd.read_csv(p); r=pd.read_csv(path/'runs.csv'); counts=s.groupby('run_id').size()
    assert r.run_id.is_unique and not s.duplicated(['run_id','source_row']).any()
    assert (r.run_id.map(counts).fillna(0)==r.available_n).all()
    assert len(s)==151327 and len(counts)==201 and np.isfinite(s[['time_s','temperature_C']]).all().all()
    assert s.groupby('run_id').time_s.apply(lambda x:np.all(np.diff(x)>0)).all()
    return r,s

def whit(a,rho):
    """AR(1) innovation whitening with stationary first observation."""
    a=np.asarray(a); return np.concatenate([a[:1]*np.sqrt(1-rho*rho),a[1:]-rho*a[:-1]],axis=0)

def design(t,taus,drift=False,nu=None):
    n=len(t); B=[np.ones(n)]
    if drift:B.append(t/t[-1])
    if nu is not None:B.extend([np.cos(2*np.pi*nu*np.arange(n)),np.sin(2*np.pi*nu*np.arange(n))])
    return np.column_stack(B+[np.exp(-t/a) for a in taus]),len(B)

def project(t,y,taus,drift=False,nu=None,rho=0):
    """Exact active-set enumeration for <=2 nonnegative amplitudes; baseline/tone free."""
    X,k=design(t,taus,drift,nu); U=whit(X,rho); v=whit(y,rho)
    best=(np.inf,None,None)
    for mask in range(1<<len(taus)):
        ids=list(range(k))+[k+j for j in range(len(taus)) if mask>>j&1]
        z=np.linalg.lstsq(U[:,ids],v,rcond=None)[0]
        if np.any(z[k:]<0):continue
        c=np.zeros(X.shape[1]);c[ids]=z; rr=v-U@c; rss=rr@rr
        if rss<best[0]:best=(rss,c,X@c)
    return best

def fit1(t,y,drift=False,nu=None,rho=0):
    t=np.asarray(t)-t[0];y=np.asarray(y)
    if not drift and nu is None and rho==0:
        tau,mu,res,base,amp,*_=fit(t,y);return dict(tau=tau,mu=mu,res=res,rss=res@res,amp=amp,baseline=base)
    lo,hi=np.log([np.min(np.diff(t))/100,t[-1]*100]); grid=np.linspace(lo,hi,48)
    obj=lambda x:project(t,y,[np.exp(x)],drift,nu,rho)[0]
    j=np.argmin([obj(x) for x in grid]);q=minimize_scalar(obj,bounds=(grid[max(0,j-1)],grid[min(j+1,len(grid)-1)]),method='bounded')
    tau=np.exp(q.x);rss,c,mu=project(t,y,[tau],drift,nu,rho)
    return dict(tau=tau,mu=mu,res=y-mu,rss=rss,amp=c[-1],baseline=c[0],coef=c)

def lag(r):
    return float(np.corrcoef(r[:-1],r[1:])[0,1])

def fit2_profile(t,y,rho=0,ngrid=43,slow_max_factor=10):
    """Ordered positive-amplitude modes; explicit finite search domain.
    The profiled likelihood is diagnostic, not a calibrated confidence interval.
    """
    t=np.asarray(t)-t[0];y=np.asarray(y);lo=np.log(np.min(np.diff(t))/4);hi=np.log(t[-1]*slow_max_factor)
    # Grid then multiple local refinements; coincident/single-mode boundaries allowed.
    grid=np.linspace(lo,hi,ngrid); vals=[];starts=[]
    for j,z in enumerate(grid):
        ff=np.linspace(lo,z,max(2,j+1))
        fun=lambda x:project(t,y,np.exp([x,z]),rho=rho)[0]
        vv=np.array([fun(x) for x in ff]);k=int(vv.argmin());x=ff[k]
        if ff[-1]>ff[0]:
            o=minimize_scalar(fun,bounds=(ff[max(0,k-1)],ff[min(k+1,len(ff)-1)]),method='bounded');x=o.x
        val=fun(x); vals.append((np.exp(z),np.exp(x),val));starts.append((val,x,z))
    obj=lambda x:project(t,y,np.exp(x),rho=rho)[0]
    best=min(starts);bestx=np.array(best[1:]);bestv=best[0]
    for _,x,z in sorted(starts)[:5]:
        sol=minimize(obj,[x,z],method='SLSQP',bounds=[(lo,hi)]*2,constraints=[{'type':'ineq','fun':lambda a:a[1]-a[0]}],options={'maxiter':100,'ftol':1e-11})
        if sol.x[0]<=sol.x[1]+1e-9 and obj(sol.x)<bestv:bestx=np.sort(sol.x);bestv=obj(bestx)
    fast,slow=np.exp(bestx);rss,c,mu=project(t,y,[fast,slow],rho=rho)
    # Densify the local profile around the optimum, including exact optimum.
    for z in np.unique(np.clip(bestx[1]+np.r_[-.35,-.2,-.1,-.05,-.02,0,.02,.05,.1,.2,.35],lo,hi)):
        fun=lambda x:project(t,y,np.exp([x,z]),rho=rho)[0]
        ff=np.linspace(lo,z,30);vv=np.array([fun(x) for x in ff]);k=int(vv.argmin());x=ff[k]
        if ff[-1]>ff[0]:x=minimize_scalar(fun,bounds=(ff[max(0,k-1)],ff[min(k+1,len(ff)-1)]),method='bounded').x
        vals.append((np.exp(z),np.exp(x),fun(x)))
    v=np.array(sorted(vals));
    # Nominal LR support for slow constant, calibrated only in regular IID cases.
    lr=len(t)*np.log(np.maximum(v[:,2],rss)/max(rss,1e-30));ok=lr<=chi2.ppf(.95,1)
    # Include continuous optimum so narrow support isn't lost to discrete grid.
    support=np.r_[v[ok,0],slow]
    return dict(fast=fast,slow=slow,amp_fast=c[-2],amp_slow=c[-1],rss=rss,mu=mu,res=y-mu,
                profile_lo=support.min(),profile_hi=support.max(),upper_hit=bool(ok[-1] or slow>=.99*np.exp(hi)),
                lower_hit=bool(fast<=1.01*np.exp(lo)),profile=np.column_stack([v,lr]),domain_hi=np.exp(hi))

def aicc(rss,n,k):
    return n*np.log(max(rss,1e-30)/n)+2*k+2*k*(k+1)/(n-k-1)

def tone_search(r):
    n=np.arange(len(r));r=r-r.mean()
    def obj(v):
        X=np.column_stack([np.cos(2*np.pi*v*n),np.sin(2*np.pi*v*n)]);c=np.linalg.lstsq(X,r,rcond=None)[0];rr=r-X@c;return rr@rr
    gr=np.linspace(.30,.499,500);j=np.argmin([obj(x) for x in gr]);q=minimize_scalar(obj,bounds=(gr[max(0,j-1)],gr[min(len(gr)-1,j+1)]),method='bounded')
    return q.x

class GridFit:
    """Vectorised positive-amplitude profile fit on reusable log grid.
    Optional known-frequency nuisance tone. Quadratic refinement in log(tau).
    """
    def __init__(self,t,nu=None,ngrid=512):
        self.t=t-t[0];self.nu=nu;self.B=design(self.t,[],nu=nu)[0];self.Q=np.linalg.qr(self.B)[0]
        self.g=np.linspace(np.log(np.min(np.diff(t))/100),np.log(self.t[-1]*100),ngrid)
        E=np.exp(-self.t[None,:]/np.exp(self.g[:,None]));E-=E@self.Q@self.Q.T;E/=np.maximum(np.linalg.norm(E,axis=1,keepdims=True),1e-30);self.E=E
    def estimate(self,Y):
        Y=np.atleast_2d(Y);Z=Y-Y@self.Q@self.Q.T;score=np.maximum(Z@self.E.T,0)**2;j=score.argmax(axis=1);k=np.clip(j,1,len(self.g)-2);i=np.arange(len(Y));a,b,c=score[i,k-1],score[i,k],score[i,k+1];d=a-2*b+c
        shift=np.divide(.5*(a-c),d,out=np.zeros(len(Y)),where=abs(d)>1e-25);shift=np.clip(shift,-1,1);shift[j!=k]=0
        return np.exp(self.g[j]+shift*(self.g[1]-self.g[0]))
    def fitted(self,Y,tau):
        E=np.exp(-self.t[None,:]/tau[:,None]);P=E-E@self.Q@self.Q.T;Z=Y-Y@self.Q@self.Q.T;A=np.maximum(0,(Z*P).sum(1)/np.maximum((P*P).sum(1),1e-30));D=Y-A[:,None]*E
        return A[:,None]*E+D@self.Q@self.Q.T
    def boot(self,Y,mu,block,B,rng):
        n=Y.shape[-1];R=Y-mu;R-=R.mean(axis=1,keepdims=True);o=[]
        for i in range(0,len(Y),16):
            m=min(16,len(Y)-i);idx=(rng.integers(n,size=(m,B,int(np.ceil(n/block)),1))+np.arange(block))%n;idx=idx.reshape(m,B,-1)[:,:,:n]
            draws=mu[i:i+m,None,:]+R[i+np.arange(m)[:,None,None],idx];o.append(self.estimate(draws.reshape(-1,n)).reshape(m,B))
        return np.concatenate(o)

def fitted_max_score(gf,Y,ratios):
    """Maximum absolute projected score after re-fitting the null for each draw.
    The frequency is fixed (if supplied); simulated calibration is case specific.
    """
    scores=[]
    for i in range(0,len(Y),64):
        z=Y[i:i+64];tau=gf.estimate(z);mu=gf.fitted(z,tau);res=z-mu
        e=np.exp(-gf.t[None,:]/tau[:,None]);B=np.broadcast_to(gf.B,(len(z),*gf.B.shape))
        J=np.concatenate([B,e[:,:,None],(gf.t[None,:]/tau[:,None]*e)[:,:,None]],axis=2)
        U=np.linalg.qr(J,mode='reduced')[0]
        q=np.exp(-gf.t[None,None,:]/(tau[:,None,None]*ratios[None,:,None]))
        q=q-np.einsum('bgj,bnj->bgn',np.einsum('bgn,bnj->bgj',q,U),U)
        sd=np.linalg.norm(res,axis=1)/np.sqrt(z.shape[1]-J.shape[2]);den=np.maximum(np.linalg.norm(q,axis=2)*sd[:,None],1e-30)
        scores.extend(np.max(np.abs(np.einsum('bgn,bn->bg',q,res)/den),axis=1))
    return np.asarray(scores)

def calibrate_search(cache,args):
    """Independent null calibration/validation and alternative draws, refitting each null."""
    rng=np.random.default_rng(args.seed+1907);tt,yy,f,ft,nu=cache['SODIUM-160'];ratios=np.unique(np.r_[np.geomspace(.05,.9,50),.1,.2,.5]);crit=norm.ppf(1-.05/(2*len(ratios)));rows=[]
    for case,ref,known,tone in [('white',f,None,False),('known_tone',ft,nu,True),('ignored_tone',ft,None,True)]:
        gf=GridFit(tt,known,512);sd=np.std(ref['res'],ddof=5 if tone else 3);base=ref['baseline']+ref['amp']*np.exp(-tt/ref['tau']);amp_t=np.linalg.norm(ft['coef'][1:3]) if tone else 0
        def simulate(beta=.1,amp=0):
            z=base+amp*np.exp(-tt/(beta*ref['tau']))+rng.normal(0,sd,(args.mc,len(tt)))
            if tone:z+=amp_t*np.cos(2*np.pi*nu*np.arange(len(tt))+rng.uniform(0,2*np.pi,(args.mc,1)))
            return fitted_max_score(gf,z,ratios)
        cal=simulate();c95=np.quantile(cal,.95);val=simulate()
        rows.append(dict(case=case,beta=0,amplitude_K=0,relative_amplitude=0,local_threshold_K=np.nan,calibration_critical=c95,bonferroni_critical=crit,calibrated_reject=np.mean(val>c95),bonferroni_reject=np.mean(val>crit),n=args.mc))
        for beta in [.1,.2,.5]:
            # Local reference threshold based on the same estimator's nuisance structure.
            ref_for_score=ft if known is not None else f
            th=detect(tt,ref_for_score,known,0,beta,G=len(ratios))
            for factor in [.5,1.,1.5]:
                val=simulate(beta,factor*th);rows.append(dict(case=case,beta=beta,amplitude_K=factor*th,relative_amplitude=factor,local_threshold_K=th,calibration_critical=c95,bonferroni_critical=crit,calibrated_reject=np.mean(val>c95),bonferroni_reject=np.mean(val>crit),n=args.mc))
    return pd.DataFrame(rows)

def detect(t,f,nu,rho=0,ratio=.1,delay=0,G=50):
    t=t-t[0];e=np.exp(-t/f['tau']);X,k=design(t,[f['tau']],nu=nu);J=np.column_stack([X,t/f['tau']*e]);J=whit(J,rho)
    q=whit(np.exp(-(t+delay)/(ratio*f['tau'])),rho);v=q-J@np.linalg.lstsq(J,q,rcond=None)[0];sd=np.linalg.norm(whit(f['res'],rho))/np.sqrt(len(t)-J.shape[1]);
    return (norm.ppf(1-.05/(2*G))+norm.ppf(.8))*sd/max(np.linalg.norm(v),1e-30)

def serial_ratio(m,b):
    if m==0 or b==0:return 1.
    # CTMC transient generator for serial stages; stable even at equal poles.
    rates=1/np.r_[1.,np.repeat(b,m)]; A=np.diag(-rates)+np.diag(rates[:-1],1)
    return brentq(lambda x:expm(A*x)[0].sum()-np.exp(-1),0,100*(1+m*b))

def rom(eta,chi):
    z=1+(1+chi)/eta;p=chi/eta;s=(z+np.sqrt(z*z-4*p))/2;return p/s,s

def group_stats(a):
    return a.agg(['count','median','min','max','std'])

def run(args):
    data=Path(args.data);out=Path(args.out);figs=Path(args.figures);out.mkdir(parents=True,exist_ok=True);figs.mkdir(parents=True,exist_ok=True)
    r,s=read_data(data);rng=np.random.default_rng(args.seed); by={k:g for k,g in s.groupby('run_id',sort=False)}
    A=[];F=[];V=[];P=[];M=[];D=[];C=[];T=[];cache={};B=args.bootstrap
    for a in r.itertuples():
        if a.run_id not in by:continue
        z=by[a.run_id];t=z.time_s.to_numpy();y=z.temperature_C.to_numpy()
        if a.medium=='Air':
            m=t-t[0]<=240;t=t[m];y=y[m];v,i,f,shift=crossing(t,y);alt=[crossing(t,y,tail=h,median=k)[0] for h in [10,20,30] for k in [3,5,7]];alt=np.array(alt);ok=np.isfinite(alt)
            A.append(dict(run_id=a.run_id,T=a.nominal_C,protocol=a.protocol,campaign=a.campaign,crossing_s=v,initial_C=i,terminal_C=f,tail_shift_K=shift,scenario_lo_s=np.min(alt[ok]) if ok.any() else np.nan,scenario_hi_s=np.max(alt[ok]) if ok.any() else np.nan,valid_scenarios=ok.sum()));continue
        window=3.5 if a.medium=='Sodium' else 4.;m=t<=window+1e-9;tt=t[m];yy=y[m];tt=tt-tt[0];f=fit1(tt,yy);dt=np.mean(np.diff(tt));rho=lag(f['res']);nu=None;ft=f
        if a.medium=='Sodium':
            nu=tone_search(f['res']);ft=fit1(tt,yy,nu=nu);pred=2-50*dt;fp=fit1(tt,yy,nu=pred)
            C.append(dict(run_id=a.run_id,T=a.nominal_C,v=a.velocity_m_s,dt_ms=dt*1000,peak_Hz=nu/dt,predicted_Hz=pred/dt,alias_interval_ms=(2-nu)/50*1000,grid_alias_ratio=dt/((2-nu)/50),tone_K=np.linalg.norm(ft['coef'][1:3]),residual_reduction=1-ft['rss']/f['rss'],lag_before=rho,lag_after=lag(ft['res']),tau_shift_ms=(ft['tau']-f['tau'])*1000,fixed_alias_shift_ms=(fp['tau']-f['tau'])*1000,sd_after_K=np.std(ft['res'],ddof=5)))
        # Main and tone-adjusted conditional bootstrap; alternative windows/baselines separate.
        ci={}; sc=[]
        for mode,model,nuisance in [('raw',f,None)]+([('tone',ft,nu)] if nu is not None else []):
            gf=GridFit(tt,nuisance,1024)
            for b in [1,5,10]:
                dist=gf.boot(yy[None,:],model['mu'][None,:],b,B,rng)[0];lo,hi=np.quantile(dist,[.025,.975]);ci[(mode,b)]=(lo,hi)
                V.append(dict(run_id=a.run_id,kind='bootstrap',mode=mode,block=b,window_s=window,omit_s=0,drift=False,tau_s=model['tau'],lo_s=lo,hi_s=hi,bootstrap_sd_s=np.std(dist,ddof=1),n=B))
            for w in [2.,window]:
                for omit in [0.,.125]:
                    for drift in [False,True]:
                        m=(t<=w+1e-9)&(t>=omit);h=fit1(t[m],y[m],drift=drift,nu=nuisance);sc.append(h['tau']);V.append(dict(run_id=a.run_id,kind='scenario',mode=mode,block=np.nan,window_s=w,omit_s=omit,drift=drift,tau_s=h['tau'],n=m.sum()))
        cl,ch=ci[('raw',5)]; blo=min(x[0] for x in ci.values());bhi=max(x[1] for x in ci.values());slo,shi=min(sc),max(sc)
        F.append(dict(run_id=a.run_id,medium=a.medium,T=a.nominal_C,v=a.velocity_m_s,rpm=a.rpm,H=a.heating_s,n=len(tt),dt_s=dt,tau_s=f['tau'],tone_tau_s=ft['tau'],amplitude_K=f['amp'],residual_sd_K=np.std(f['res'],ddof=3),lag1=rho,ci_lo_s=cl,ci_hi_s=ch,block_lo_s=blo,block_hi_s=bhi,scenario_lo_s=slo,scenario_hi_s=shi))
        for beta in np.unique(np.r_[np.geomspace(.05,.9,50),.1,.2,.5]):
            for mode,model,nn in [('raw',f,None)]+([('tone',ft,nu)] if nu is not None else []):
                for cov,rr in [('iid',0),('ar1',np.clip(lag(model['res']),-.95,.95))]:
                    D.append(dict(run_id=a.run_id,mode=mode,cov=cov,beta=beta,threshold_K=detect(tt,model,nn,rr,beta,G=53),threshold_delay1_K=detect(tt,model,nn,rr,beta,dt,G=53)))
        if a.medium=='Water':
            for cov,rr in [('iid',0),('ar1',np.clip(rho,-.9,.9))]:
                g=fit2_profile(tt,yy,rr,ngrid=39);one=fit1(tt,yy,rho=rr)
                delta=aicc(one['rss'],len(tt),4)-aicc(g['rss'],len(tt),6)
                M.append(dict(run_id=a.run_id,rpm=a.rpm,H=a.heating_s,cov=cov,fast_s=g['fast'],slow_s=g['slow'],amp_fast_K=g['amp_fast'],amp_slow_K=g['amp_slow'],delta_aicc=delta,profile_lo_s=g['profile_lo'],profile_hi_s=g['profile_hi'],upper_hit=g['upper_hit'],lower_hit=g['lower_hit'],domain_hi_s=g['domain_hi']))
                for slow,fast,rss,lr in g['profile']:P.append(dict(run_id=a.run_id,cov=cov,slow_s=slow,fast_s=fast,rss=rss,diagnostic_lr=lr))
        T.extend(dict(run_id=a.run_id,t_s=x,y_C=z,fit_C=m,tone_fit_C=n,residual_K=u,tone_residual_K=v) for x,z,m,n,u,v in zip(tt,yy,f['mu'],ft['mu'],f['res'],ft['res']))
        cache[a.run_id]=(tt,yy,f,ft,nu)
    A,F,V,P,M,D,C,T=map(pd.DataFrame,(A,F,V,P,M,D,C,T)); print('Completed record fits',len(A),len(F),flush=True)
    for name,df in [('air_crossings',A),('fits',F),('fit_sensitivity',V),('water_profiles',P),('water_models',M),('detection',D),('channel',C),('traces',T)]:df.to_csv(out/(name+'.csv'),index=False)
    # Air ratio, independent repeat bootstrap (no fictitious pairing), campaign comparison.
    base=A[(A.campaign=='Base workbook') & A.crossing_s.notna()]; ag=base.groupby(['T','protocol']).crossing_s.agg(['count','median','min','max']).reset_index(); ag.to_csv(out/'air_summary.csv',index=False)
    ratios=[]; campaigns=[]
    for temp,g in base.groupby('T'):
        x=g[g.protocol=='LCSR'].crossing_s.to_numpy();y=g[g.protocol=='Plunge'].crossing_s.to_numpy()
        if len(x)*len(y)==0:continue
        draw=np.median(rng.choice(x,(10000,len(x))),axis=1)/np.median(rng.choice(y,(10000,len(y))),axis=1);lo,hi=np.quantile(draw,[.025,.975]);ratios.append(dict(T=temp,ratio=np.median(x)/np.median(y),lo=lo,hi=hi,n_lcsr=len(x),n_plunge=len(y)))
    for temp,g in A[(A.protocol=='LCSR')&A.crossing_s.notna()].groupby('T'):
        z=g.groupby('campaign').crossing_s; med=z.median();groups=[q.to_numpy() for _,q in z]
        if len(med)>1:campaigns.append(dict(T=temp,campaigns=len(med),relative_spread_pct=100*(med.max()-med.min())/med.mean(),p_raw=kruskal(*groups).pvalue))
    R=pd.DataFrame(ratios);K=pd.DataFrame(campaigns);order=np.argsort(K.p_raw);adj=np.maximum.accumulate(K.p_raw.to_numpy()[order]*(len(K)-np.arange(len(K))));K['p_holm']=np.nan;K.loc[order,'p_holm']=np.minimum(1,adj)
    R.to_csv(out/'air_ratios.csv',index=False);K.to_csv(out/'air_campaigns.csv',index=False)
    W=F[(F.medium=='Water')&(F.H==60)];S=F[F.medium=='Sodium'];wg=W.groupby('rpm').tau_s.agg(['count','median','min','max','std']).reset_index();wg.to_csv(out/'water_summary.csv',index=False)
    # Explicit uncertainty layers; no unjustified RSS over epistemic scenarios.
    layers=F.merge(V[(V.kind=='bootstrap')&(V['mode']=='raw')&(V.block==5)][['run_id','bootstrap_sd_s']],on='run_id')
    layers['clock_example_032pct_s']=layers.tau_s*.0032 # sensitivity only, not calibrated uncertainty
    layers['scenario_minus_s']=layers.tau_s-layers.scenario_lo_s;layers['scenario_plus_s']=layers.scenario_hi_s-layers.tau_s
    layers.to_csv(out/'uncertainty_layers.csv',index=False)
    # Combined sensitivity envelope: conditional visible-pole intervals are not structural bounds on an effective fit.
    E=[]
    for row in S.itertuples():
        for m in [0,1,2,3]:
            for beta in [.1,.2,.5,1.]:
                ratio=serial_ratio(m,beta);E.append(dict(run_id=row.run_id,m=m,beta=beta,ratio=ratio,conditional_lower_s=row.ci_lo_s,conditional_upper_s=row.ci_hi_s*ratio,scenario_lower_s=row.scenario_lo_s,scenario_upper_s=row.scenario_hi_s*ratio))
    E=pd.DataFrame(E);E.to_csv(out/'external_envelopes.csv',index=False)
    # Parametric MC: explicit noise/phase assumptions; no empirical calibration claim.
    MC=[];bias=[];power=[]
    for case,runid,tone,known in [('sodium_tone_ignored','SODIUM-160',True,False),('sodium_tone_modelled','SODIUM-160',True,True),('sodium_white_equal_variance','SODIUM-160',False,False),('water_white','WATER-192',False,False)]:
        tt,yy,f,ft,nu=cache[runid];ref=ft if tone else f; true=ref['tau'];amp=ref['amp'];n=len(tt);mu=ref['baseline']+amp*np.exp(-tt/true);sd=np.std(ft['res'] if tone else f['res'],ddof=5 if tone else 3);am=np.linalg.norm(ft['coef'][1:3]) if tone else 0;Y=mu+rng.normal(0,sd,(args.mc,n));
        if tone:Y+=am*np.cos(2*np.pi*nu*np.arange(n)+rng.uniform(0,2*np.pi,(args.mc,1)))
        gf=GridFit(tt,nu if known else None,512);est=gf.estimate(Y);fm=gf.fitted(Y,est)
        for block in [1,5,10]:
            boot=gf.boot(Y,fm,block,args.mc_boot,rng);lo,hi=np.quantile(boot,[.025,.975],axis=1);cover=np.mean((lo<=true)&(hi>=true));MC.append(dict(case=case,block=block,n=args.mc,B=args.mc_boot,true_ms=true*1000,coverage=cover,coverage_se=np.sqrt(cover*(1-cover)/args.mc),bias_ms=np.mean(est-true)*1000,sd_ms=np.std(est,ddof=1)*1000,mean_width_ms=np.mean(hi-lo)*1000))
        print('MC',case,flush=True)
    tt,yy,f,ft,nu=cache['SODIUM-160'];base=f['baseline']+f['amp']*np.exp(-tt/f['tau']);gf=GridFit(tt,None,1024);sd=np.std(f['res'],ddof=3)
    for beta in [.1,.2,.5]:
        threshold=detect(tt,f,None,0,beta,G=53); e=np.exp(-tt/(beta*f['tau']));J=design(tt,[f['tau']])[0];J=np.column_stack([J,tt/f['tau']*np.exp(-tt/f['tau'])]);q=e-J@np.linalg.lstsq(J,e,rcond=None)[0];q/=np.linalg.norm(q)
        for amp in np.unique(np.r_[np.linspace(0,10,41),threshold]):
            z=base+amp*e;h=fit1(tt,z);noise=rng.normal(0,sd,(args.mc,len(tt)));Y=z+noise;est=gf.estimate(Y);score=((Y-base)@q)/sd;power.append(dict(beta=beta,amplitude_K=amp,local_threshold_K=threshold,score_power=np.mean(abs(score)>norm.ppf(1-.05/(2*53))),bias_ms=np.mean(est-f['tau'])*1000));bias.append(dict(beta=beta,amplitude_K=amp,local_threshold_K=threshold,bias_ms=(h['tau']-f['tau'])*1000,rms_misfit_K=np.sqrt(np.mean(h['res']**2))))
    MC,Bias,Power=map(pd.DataFrame,(MC,bias,power));MC.to_csv(out/'mc_coverage.csv',index=False);Bias.to_csv(out/'hidden_bias.csv',index=False);Power.to_csv(out/'hidden_power.csv',index=False)
    SEARCH=calibrate_search(cache,args);SEARCH.to_csv(out/'mc_fitted_search.csv',index=False)
    # Sampling/noise sensitivity under a fixed illustrative single-mode model.
    sn=[]
    for dt in [.005,.01,.02,.0312,.05,.1]:
        t=np.arange(0,3.5+1e-9,dt);true=.24;mu=9*np.exp(-t/true);gf=GridFit(t,ngrid=512)
        for sd in [.05,.1,.2]:
            Y=mu+rng.normal(0,sd,(args.mc,len(t)));est=gf.estimate(Y);sn.append(dict(dt_ms=dt*1000,noise_K=sd,bias_ms=np.mean(est-true)*1000,sd_ms=np.std(est,ddof=1)*1000,rmse_ms=np.sqrt(np.mean((est-true)**2))*1000))
    SN=pd.DataFrame(sn);SN.to_csv(out/'sampling_sensitivity.csv',index=False)
    # ROM dimensionless modes and geometric scaling (illustrative, not measured h).
    rr=[]
    for chi in [.25,1,2,4]:
        for eta in np.geomspace(.01,100,121):
            fast,slow=rom(eta,chi);rr.append(dict(chi=chi,eta=eta,fast=fast,slow=slow,t63=slow*external_ratio(fast/slow)))
    ROM=pd.DataFrame(rr);ROM.to_csv(out/'rom.csv',index=False)
    dia=[]
    # Geometrically similar radial cylinders, fixed length, constant properties/h: C~d², g~constant, A~d.
    for eta0 in [.1,1,10]:
        for d in np.linspace(.5,4,71):
            k=d/2;fast,slow=rom(eta0*k,2);f0,s0=rom(eta0,2);dia.append(dict(d_mm=d,eta_at_2mm=eta0,t63_ratio=k*k*slow*external_ratio(fast/slow)/(s0*external_ratio(f0/s0))))
    DIA=pd.DataFrame(dia);DIA.to_csv(out/'diameter_sensitivity.csv',index=False)
    # Results and effect size summary.
    s5=S[S.v<=5];sw=W[W.rpm>0];reg=linregress(np.log(sw.rpm),np.log(sw.tau_s));regv=linregress(s5.v,s5.tau_s*1000);pool=[g.tau_s.to_numpy() for _,g in W.groupby('rpm') if len(g)>1];dof=sum(len(x)-1 for x in pool);pooled=np.sqrt(sum(((x-x.mean())**2).sum() for x in pool)/dof);mi=M[M['cov']=='iid'];ma=M[M['cov']=='ar1'];c5=C[C.v<=5];c6=C[C.v<=6];pub=pd.read_csv(data/'published_air.csv');diff=pub.lcsr_published_s-pub.plunge_s
    summary=dict(seed=args.seed,observations=len(s),runs=int(s.run_id.nunique()),air_eligible=int(A.crossing_s.notna().sum()),air_ratio_range=[R.ratio.min(),R.ratio.max()],air_campaign_spread_pct=[K.relative_spread_pct.min(),K.relative_spread_pct.max()],air_campaign_p_raw_lt05=int((K.p_raw<.05).sum()),air_campaign_p_holm_lt05=int((K.p_holm<.05).sum()),air_published_mean_abs_relative_pct=100*np.mean(abs(diff)/pub.plunge_s),air_published_rms_s=np.sqrt(np.mean(diff**2)),water_static_ms=1000*wg.loc[wg.rpm==0,'median'].iloc[0],water_1000_ms=1000*wg.loc[wg.rpm==1000,'median'].iloc[0],water_pooled_sd_ms=1000*pooled,water_pooled_dof=dof,water_log_slope=reg.slope,water_log_slope_ci=[reg.slope-student.ppf(.975,len(sw)-2)*reg.stderr,reg.slope+student.ppf(.975,len(sw)-2)*reg.stderr],water_delta_aicc_iid_gt10=int((mi.delta_aicc>10).sum()),water_delta_aicc_ar1_gt10=int((ma.delta_aicc>10).sum()),water_profile_upper_hit_iid=int(mi.upper_hit.sum()),water_profile_upper_hit_ar1=int(ma.upper_hit.sum()),water_slow_range_iid=[mi.slow_s.min(),mi.slow_s.max()],sodium_mean_ms=1000*s5.tau_s.mean(),sodium_sd_ms=1000*s5.tau_s.std(),sodium_slope_ms_per_m_s=regv.slope,sodium_slope_ci=[regv.slope-student.ppf(.975,len(s5)-2)*regv.stderr,regv.slope+student.ppf(.975,len(s5)-2)*regv.stderr],sodium_7m_s=S[S.v==7][['T','tau_s','scenario_lo_s','scenario_hi_s']].to_dict('records'),alias_ratio_mean=c6.grid_alias_ratio.mean(),alias_ratio_sd=c6.grid_alias_ratio.std(),tone_shift_max_ms=c6.tau_shift_ms.abs().max(),lag_before_range=[c5.lag_before.min(),c5.lag_before.max()],lag_after_range=[c5.lag_after.min(),c5.lag_after.max()],versions={'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'pandas':pd.__version__,'matplotlib':matplotlib.__version__})
    (out/'summary.json').write_text(json.dumps(summary,indent=2,default=lambda x:x.item())+'\n')
    plot_all(figs,A,ag,R,K,F,V,P,M,D,C,T,E,MC,Bias,Power,SN,ROM,DIA,wg,SEARCH)
    print(json.dumps(summary,indent=2,default=lambda x:x.item()),flush=True)

def plot_all(p,A,ag,R,K,F,V,P,M,D,C,T,E,MC,Bias,Power,SN,ROM,DIA,wg,SEARCH):
    def fig(n=2,h=3.25):return plt.subplots(1,n,figsize=(7.15,h),squeeze=False)
    def label(ax,x,y,title):ax.set(xlabel=x,ylabel=y,title=title)
    f,axs=fig();a,b=axs[0]
    for i,(name,g) in enumerate(ag.groupby('protocol')):
        z=A[(A.campaign=='Base workbook')&(A.protocol==name)];a.scatter(z['T'],z.crossing_s,color=COL[i],s=10,alpha=.3);a.plot(g['T'],g['median'],'o-',color=COL[i],label=name,ms=4)
    a.legend();label(a,'Dry-block setpoint (°C)','Recorded crossing (s)','(a) Protocol dependence');b.errorbar(R['T'],R.ratio,yerr=np.maximum(0,[R.ratio-R.lo,R.hi-R.ratio]),fmt='o',capsize=3,color=COL[0]);b.axhline(1,color='.4',ls='--');label(b,'Dry-block setpoint (°C)','LCSR / plunge median','(b) Repeat-bootstrap interval');save(f,p/'01_air')
    f,axs=fig();a,b=axs[0]
    for i,(name,g) in enumerate(A[(A.protocol=='LCSR')&A.crossing_s.notna()].groupby('campaign')):a.scatter(g['T'],g.crossing_s,s=12,label=name,color=COL[i])
    a.legend();label(a,'Setpoint (°C)','LCSR crossing (s)','(a) Campaigns');b.bar(K['T'],K.relative_spread_pct,width=18,color=COL[0]);label(b,'Setpoint (°C)','Relative median spread (%)','(b) Between-campaign variation');save(f,p/'02_air_campaigns')
    W=F[(F.medium=='Water')&(F.H==60)];S=F[F.medium=='Sodium'];f,axs=fig();a,b=axs[0];a.scatter(W.rpm,W.tau_s,s=16,color=COL[0],label='Individual 4 s');v=V[(V.kind=='scenario')&(V['mode']=='raw')&(V.window_s==2)&(V.omit_s==0)&(~V.drift)].merge(W[['run_id','rpm']],on='run_id');a.scatter(v.rpm,v.tau_s,s=16,facecolors='none',edgecolors=COL[1],label='Individual 2 s');a.plot(wg.rpm,wg['median'],'o-',ms=3,color=COL[2],label='4 s median');a.set_xscale('symlog',linthresh=45);a.set_xticks([0,45,90,180,400,1000],['0','45','90','180','400','1000']);a.set_xlim(-3,1250);a.legend();label(a,'Impeller speed (rpm)','Effective constant (s)','(a) Stirring');z=F[(F.medium=='Water')&(F.rpm==0)];b.scatter(z.H,z.tau_s,color=COL[0]);g=z.groupby('H').tau_s.median();b.plot(g.index,g,'_',ms=12,color=COL[1]);label(b,'Heating duration (s)','Effective constant (s)','(b) Static water');save(f,p/'03_water')
    f,axs=fig();a,b=axs[0]
    for i,(cov,g) in enumerate(M.groupby('cov')):a.scatter(g.rpm,g.delta_aicc,s=17,label=cov.upper(),facecolors='none' if i else COL[i],edgecolors=COL[i])
    a.axhline(10,ls='--',color='.4');a.set_xscale('symlog',linthresh=45);a.set_xticks([0,45,90,180,400,1000],['0','45','90','180','400','1000']);a.set_xlim(-3,1250);a.set_yscale('symlog',linthresh=5);a.legend();label(a,'Impeller speed (rpm)','ΔAICc: one minus two','(a) Model comparison (diagnostic)')
    ids=[W[W.rpm==0].run_id.iloc[0],W[W.rpm==180].run_id.iloc[0],W[W.rpm==1000].run_id.iloc[0]]
    for i,id in enumerate(ids):
        g=P[(P.run_id==id)&(P['cov']=='iid')];b.plot(g.slow_s,g.diagnostic_lr,color=COL[i],label=f'{W[W.run_id==id].rpm.iloc[0]:g} rpm')
    b.axhline(chi2.ppf(.95,1),color='.5',ls='--',label='Nominal LR cutoff');b.set(xscale='log',ylim=(-.2,25));b.legend();label(b,'Profiled slow pole (s)','Profile LR statistic','(b) Practical identifiability');save(f,p/'04_water_models')
    f,axs=fig()
    for i,(temp,g) in enumerate(S.groupby('T')):
        a=axs[0,i];g=g.sort_values('v');x=g.v.to_numpy();y=g.tau_s.to_numpy()*1000;a.vlines(x,g.scenario_lo_s*1000,g.scenario_hi_s*1000,color=COL[1],lw=5,alpha=.27,label='Model-scenario range');a.errorbar(x,y,yerr=np.maximum(0,[y-g.ci_lo_s*1000,g.ci_hi_s*1000-y]),fmt='o',color=COL[0],capsize=3,label='95% conditional interval');a.scatter(x,g.tone_tau_s*1000,marker='x',color=COL[2],label='Tone-adjusted');a.legend(fontsize=7);label(a,'Nominal velocity (m/s)','Decay constant (ms)',f'({chr(97+i)}) {temp:g} °C')
    for a in axs[0]:a.set_ylim(90,410);a.axvspan(6.75,7.25,color='.85',alpha=.35,zorder=-1)
    save(f,p/'05_sodium')
    f,axs=fig(3,3.1);a,b,c=axs[0]
    for i,(temp,g) in enumerate(C[C.v<=5].groupby('T')):
        for j,row in enumerate(g.itertuples()):
            z=T[T.run_id==row.run_id];freq,ps=periodogram(z.residual_K,fs=1000/row.dt_ms,scaling='density');a.plot(freq,1000*np.sqrt(ps),color=COL[i],alpha=.6,label=f'{temp:g} °C' if j==0 else None,lw=.8)
    a.legend();label(a,'Frequency (Hz)','ASD (mK/√Hz)','(a) Residual spectrum');xx=np.arange(len(C));b.scatter(xx,C.lag_before,marker='s',color=COL[0],label='Before');b.scatter(xx,C.lag_after,color=COL[1],label='After tone');b.axhline(0,color='.5',lw=.7);b.set_xticks(xx,[f'{v:g}' for v in C.v],fontsize=7);b.legend();label(b,'Velocity: 250 | 350 °C','Lag-1 correlation','(b) Tone removal');c.scatter(C.dt_ms,C.alias_interval_ms,c=[COL[int(t==350)] for t in C['T']],s=18);lo=min(C.dt_ms.min(),C.alias_interval_ms.min());hi=max(C.dt_ms.max(),C.alias_interval_ms.max());c.plot([lo,hi],[lo,hi],color='.5',lw=.7);label(c,'Grid interval (ms)','Alias interval (ms)','(c) Consistency check');save(f,p/'06_channel')
    f,axs=fig();a,b=axs[0];d=D.merge(S[['run_id','v']],on='run_id');d=d[(d.v<=6)&(d['mode']=='tone')]
    for i,(cov,g) in enumerate(d.groupby('cov')):
        h=g.groupby('beta').threshold_K.agg(['min','median','max']);x=h.index.to_numpy();a.fill_between(x,h['min'].to_numpy(),h['max'].to_numpy(),color=COL[i],alpha=.13);a.plot(x,h['median'],color=COL[i],label=cov.upper());h=g.groupby('beta').threshold_delay1_K.median();a.plot(h.index,h,'--',color=COL[i],lw=.8)
    a.set(xscale='log',yscale='log');a.legend();label(a,'Fast/slow pole ratio','80%-power amplitude (K)','(a) Solid: zero delay; dashed: 1 sample')
    for i,(beta,g) in enumerate(Bias.groupby('beta')):
        b.plot(g.amplitude_K,g.bias_ms,color=COL[i],label=f'β={beta:g}');h=g.iloc[(g.amplitude_K-g.local_threshold_K).abs().argmin()];b.scatter(h.amplitude_K,h.bias_ms,color=COL[i],s=20)
    b.legend();label(b,'Hidden amplitude at first sample (K)','One-mode bias (ms)','(b) Synthetic on observed grid');save(f,p/'07_detect_bias')
    f,axs=fig();a,b=axs[0]
    for i,(name,g) in enumerate(MC.groupby('case')):a.plot(g.block,g.coverage,'o-',label=name.replace('sodium_','Na ').replace('_',' '),ms=4);a.errorbar(g.block,g.coverage,yerr=1.96*g.coverage_se,fmt='none',capsize=2,color=f'C{i}')
    a.axhline(.95,ls='--',color='.4');a.set_xticks([1,5,10]);a.legend(fontsize=6);label(a,'Circular residual block length','Empirical coverage','(a) Conditional interval coverage')
    for i,(beta,g) in enumerate(Power.groupby('beta')):b.plot(g.amplitude_K,g.score_power,color=COL[i],label=f'β={beta:g}')
    b.axhline(.8,ls='--',color='.4');b.legend();label(b,'Hidden amplitude at first sample (K)','Oracle-score rejection probability','(b) Local score power');save(f,p/'08_monte_carlo')
    f,axs=fig();a,b=axs[0]
    for i,(noise,g) in enumerate(SN.groupby('noise_K')):a.plot(g.dt_ms,g.sd_ms,'o-',color=COL[i],label=f'{noise:g} K',ms=4)
    a.legend();label(a,'Sampling interval (ms)','Estimator SD (ms)','(a) IID synthetic sensitivity')
    for i,(eta,g) in enumerate(DIA.groupby('eta_at_2mm')):b.plot(g.d_mm,g.t63_ratio,color=COL[i],label=f'η at 2 mm={eta:g}')
    b.axvline(2,ls=':',color='.4');b.axhline(1,ls=':',color='.4');b.legend();label(b,'Outer diameter (mm)','Response / 2-mm response','(b) Geometric similarity scenario');save(f,p/'09_sampling_diameter')
    f,axs=fig();a,b=axs[0]
    for i,(chi,g) in enumerate(ROM.groupby('chi')):a.plot(g.eta,g.slow,label=f'χ={chi:g}',color=f'C{i}');a.plot(g.eta,g.fast,'--',color=f'C{i}');b.plot(g.eta,g.t63,color=f'C{i}',label=f'χ={chi:g}')
    for q in [a,b]:q.set(xscale='log',yscale='log');q.legend()
    label(a,'Boundary/internal conductance, η',r'Modal constant / $\tau_0$','(a) Slow (solid), fast (dashed)');label(b,'Boundary/internal conductance, η',r'External crossing / $\tau_0$','(b) External response');save(f,p/'10_thermal_rom')
    f,axs=fig();a,b=axs[0];x=np.linspace(0,1.2,300);tau=.24
    for i,beta in enumerate([0,.2,.5]):
        z=np.exp(-x/tau) if beta==0 else (np.exp(-x/tau)-beta*np.exp(-x/(beta*tau)))/(1-beta);a.plot(x,1-z,color=COL[i],label=f'β={beta:g}');a.axvline(tau*external_ratio(beta),color=COL[i],ls=':',lw=.7)
    a.axhline(Q,ls='--',color='.5');a.legend();label(a,'Time (s)','External progress','(a) Identical visible slow pole')
    for i,m in enumerate([1,2,3]):
        be=np.linspace(.01,1,81);b.plot(be,[serial_ratio(m,v) for v in be],color=COL[i],label=f'{m} hidden')
    b.legend();label(b,'Bound on hidden/visible ratio, β','Upper crossing / visible pole','(b) Conditional structural bound');save(f,p/'11_identifiability')
    f,axs=fig()
    for i,(temp,g) in enumerate(S.groupby('T')):
        a=axs[0,i];z=E[(E.m==1)&(E.beta==.5)].merge(g[['run_id','v','tau_s']],on='run_id').sort_values('v');a.vlines(z.v,z.conditional_lower_s*1000,z.conditional_upper_s*1000,color=COL[0],lw=4,alpha=.4,label='Conditional fit + β≤0.5');a.vlines(z.v+.13,z.scenario_lower_s*1000,z.scenario_upper_s*1000,color=COL[1],lw=3,alpha=.45,label='Scenario + β≤0.5');a.scatter(z.v,z.tau_s*1000,color='.25',s=12,label='Effective decay');a.legend(fontsize=7);label(a,'Nominal velocity (m/s)','Conditional response scale (ms)',f'({chr(97+i)}) {temp:g} °C')
    for a in axs[0]:a.axvspan(6.75,7.25,color='.85',alpha=.35,zorder=-1);a.set_ylim(90,660)
    save(f,p/'12_external_envelopes')
    f,axs=fig();a,b=axs[0]
    z=SEARCH[SEARCH.beta==0];x=np.arange(len(z));a.bar(x-.18,z.bonferroni_reject,.35,color=COL[0],label='Bonferroni');a.bar(x+.18,z.calibrated_reject,.35,color=COL[1],label='MC-calibrated');a.axhline(.05,color='.4',ls='--');a.set_xticks(x,[v.replace('_',' ') for v in z['case']],rotation=12);a.legend();label(a,'Synthetic noise case','Null rejection probability','(a) Independently validated null')
    for i,(beta,g) in enumerate(SEARCH[(SEARCH['case']=='known_tone')&(SEARCH.beta>0)].groupby('beta')):b.plot(g.relative_amplitude,g.calibrated_reject,'o-',color=COL[i],label=f'β={beta:g}');b.plot(g.relative_amplitude,g.bonferroni_reject,'--',color=COL[i],lw=.8)
    b.axhline(.8,color='.4',ls='--');b.set_xticks([.5,1,1.5]);b.set_ylim(0,1.02);b.legend();label(b,'Amplitude / local threshold','Rejection probability','(b) Known-tone fitted-null search');save(f,p/'13_fitted_search')

if __name__=='__main__':
    root=Path(__file__).resolve().parent
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--data',default=str(root.parent/'data'));p.add_argument('--out',default=str(root/'results'));p.add_argument('--figures',default=str(root/'figures'));p.add_argument('--seed',type=int,default=SEED);p.add_argument('--bootstrap',type=int,default=1000);p.add_argument('--mc',type=int,default=1000);p.add_argument('--mc-boot',type=int,default=200);run(p.parse_args())
