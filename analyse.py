"""Deterministic LCSR analysis. All confidence intervals are conditional, not safety bounds."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar, brentq
from scipy.ndimage import median_filter
from scipy.stats import norm
from scipy.linalg import toeplitz, cholesky, solve_triangular
from scipy.special import gammaincc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

Q=1-np.exp(-1)
COL=['#155879','#A54128','#617D46']
plt.rcParams.update({'font.family':'serif','font.serif':['STIXGeneral','DejaVu Serif'],'mathtext.fontset':'stix','font.size':10,'axes.labelsize':10,'axes.titlesize':10,'legend.fontsize':8,'xtick.labelsize':9,'ytick.labelsize':9,'figure.facecolor':'white','axes.spines.top':False,'axes.spines.right':False,'savefig.bbox':'tight','pdf.fonttype':42,'axes.grid':True,'grid.alpha':.18})

def fit(t,y,drift=False):
    t=np.asarray(t,float);y=np.asarray(y,float);t=t-t[0]
    B=np.column_stack([np.ones(len(t)),t]) if drift else np.ones((len(t),1))
    Qm,_=np.linalg.qr(B);yy=y-Qm@(Qm.T@y)
    def objective(logtau):
        e=np.exp(-t/np.exp(logtau));ee=e-Qm@(Qm.T@e);den=ee@ee
        if den<1e-25:return yy@yy
        cross=max(0.,yy@ee);return max(0.,yy@yy-cross*cross/den)
    low=np.log(max(np.min(np.diff(t))/100,1e-7));high=np.log(t[-1]*100)
    grid=np.linspace(low,high,40);vals=np.array([objective(x) for x in grid]);j=int(np.argmin(vals))
    sol=minimize_scalar(objective,bounds=(grid[max(0,j-1)],grid[min(len(grid)-1,j+1)]),method='bounded',options={'xatol':1e-8})
    tau=np.exp(sol.x);e=np.exp(-t/tau);ee=e-Qm@(Qm.T@e)
    amp=max(0.,(yy@ee)/(ee@ee));coeff=np.linalg.lstsq(B,y-amp*e,rcond=None)[0];mu=B@coeff+amp*e
    J=np.column_stack([B,e,amp*t/tau*e]);return tau,mu,y-mu,coeff[0],amp,coeff[1] if drift else 0.,J

def bootstrap_grid(t,mu,res,b,B,rng):
    # Vectorised variable-projection search with parabolic log-grid refinement.
    t=t-t[0];g=np.linspace(np.log(max(np.min(np.diff(t))/100,1e-7)),np.log(t[-1]*100),1024)
    E=np.exp(-t[None,:]/np.exp(g[:,None]));E-=E.mean(axis=1,keepdims=True);E/=np.maximum(np.linalg.norm(E,axis=1,keepdims=True),1e-20)
    Y=np.array([mu+blocks(rng,res,b) for _ in range(B)]);Y-=Y.mean(axis=1,keepdims=True)
    scores=np.maximum(0,Y@E.T)**2;j=np.argmax(scores,axis=1);k=np.clip(j,1,len(g)-2);i=np.arange(B)
    a,c,d=scores[i,k-1],scores[i,k],scores[i,k+1];den=a-2*c+d
    delta=np.divide(.5*(a-d),den,out=np.zeros(B),where=np.abs(den)>1e-20);delta=np.clip(delta,-1,1);delta[j!=k]=0
    return np.exp(g[j]+delta*(g[1]-g[0]))

def blocks(rng,res,b):
    n=len(res); starts=rng.integers(0,n,size=int(np.ceil(n/b)))
    return (res-res.mean())[((starts[:,None]+np.arange(b))%n).ravel()[:n]]

def crossing(t,y,tail=20,median=5):
    t=np.asarray(t)-t[0]; y=np.asarray(y); duration=t[-1]
    last=y[t>=duration-min(tail,.2*duration)]; a=np.median(y[:3]); b=np.median(last)
    shift=np.median(last[len(last)//2:])-np.median(last[:len(last)//2]); span=b-a
    if abs(span)<15 or abs(shift)>.03*abs(span):return np.nan,a,b,shift
    z=(median_filter(y,size=median,mode='nearest')-a)/span
    i=np.flatnonzero(z>=Q)
    if len(i)==0 or i[0]==0:return np.nan,a,b,shift
    j=i[0];return t[j-1]+(Q-z[j-1])*(t[j]-t[j-1])/(z[j]-z[j-1]),a,b,shift

def external_ratio(beta):
    if not 0<=beta<=1:raise ValueError('beta must lie in [0,1]')
    if beta==0:return 1.
    if beta==1:return brentq(lambda x:(1+x)*np.exp(-x)-np.exp(-1),1,10)
    return brentq(lambda x:(np.exp(-x)-beta*np.exp(-x/beta))/(1-beta)-np.exp(-1),1,10)

def detection(t,tau,res):
    t=t-t[0];e=np.exp(-t/tau);J=np.column_stack([np.ones(len(t)),e,t/tau*e]);sd=np.std(res,ddof=3)
    rho=np.clip(np.corrcoef(res[:-1],res[1:])[0,1],-.95,.95)
    factor=norm.ppf(1-.05/(2*50))+norm.ppf(.8)
    L=cholesky(toeplitz(rho**np.arange(len(t))),lower=True)
    out=[]
    for b in np.geomspace(.05,.9,50):
        q=np.exp(-t/(b*tau));vals=[]
        for A,v in [(J,q),(solve_triangular(L,J,lower=True),solve_triangular(L,q,lower=True))]:
            orth=v-A@np.linalg.lstsq(A,v,rcond=None)[0];vals.append(factor*sd/np.linalg.norm(orth))
        out.append((b,*vals))
    return rho,np.asarray(out)

def save(fig,path):
    fig.tight_layout(pad=1.1);fig.savefig(path.with_suffix('.pdf'));fig.savefig(path.with_suffix('.png'),dpi=450);plt.close(fig)

def run(data,out,figs,B=300):
    data=Path(data);out=Path(out);figs=Path(figs);out.mkdir(parents=True,exist_ok=True);figs.mkdir(parents=True,exist_ok=True)
    r=pd.read_csv(data/'runs.csv'); samples_path=data/'samples.csv'
    if not samples_path.exists():samples_path=data/'samples.csv.xz'
    s=pd.read_csv(samples_path);rng=np.random.default_rng(20261211)
    air=[];fits=[];dets=[];traces=[];variants=[]
    for a in r.itertuples():
        d=s[s.run_id==a.run_id];t=d.time_s.to_numpy();y=d.temperature_C.to_numpy()
        if not len(t):continue
        if a.medium=='Air':
            mask=(t-t[0])<=240;t=t[mask];y=y[mask];v,aa,bb,shift=crossing(t,y)
            alt=[crossing(t,y,tail=h,median=m)[0] for h in [10,20,30] for m in [3,5,7]];finite=np.asarray(alt)[np.isfinite(alt)]
            air.append(dict(run_id=a.run_id,nominal_C=a.nominal_C,protocol=a.protocol,campaign=a.campaign,n=len(t),crossing_s=v,initial_C=aa,terminal_C=bb,tail_shift_K=shift,scenario_lo_s=min(finite) if len(finite) else np.nan,scenario_hi_s=max(finite) if len(finite) else np.nan,scenario_eligible_n=len(finite)))
            continue
        window=3.5 if a.medium=='Sodium' else 4.;mask=t<=window;tt=t[mask];yy=y[mask]
        tau,mu,res,base,amp,slope,J=fit(tt,yy);rho,det=detection(tt,tau,res)
        model_results=[];b_lo=[];b_hi=[]
        for b in [1,5,10]:
            dist=bootstrap_grid(tt,mu,res,b,B,rng)
            lo,hi=np.quantile(dist,[.025,.975]);b_lo.append(lo);b_hi.append(hi)
            variants.append(dict(run_id=a.run_id,kind='bootstrap',block=b,window_s=window,omit_s=0,drift=False,tau_s=tau,lo_s=lo,hi_s=hi,n=len(dist)))
        for w in [2.,window]:
            for omit in [0.,.125]:
                for drift in [False,True]:
                    m=(t<=w)&(t>=omit);v=fit(t[m],y[m],drift)[0];model_results.append(v)
                    variants.append(dict(run_id=a.run_id,kind='fit_scenario',block=np.nan,window_s=w,omit_s=omit,drift=drift,tau_s=v,lo_s=np.nan,hi_s=np.nan,n=m.sum()))
        lo=min(b_lo);hi=max(b_hi);epi_lo=min(model_results);epi_hi=max(model_results)
        fits.append(dict(run_id=a.run_id,medium=a.medium,nominal_C=a.nominal_C,velocity_m_s=a.velocity_m_s,rpm=a.rpm,heating_s=a.heating_s,n=len(tt),dt_s=np.median(np.diff(tt)),tau_s=tau,conditional_lo_s=b_lo[1],conditional_hi_s=b_hi[1],block_envelope_lo_s=lo,block_envelope_hi_s=hi,scenario_lo_s=epi_lo,scenario_hi_s=epi_hi,residual_sd_K=np.std(res,ddof=3),lag1=rho,baseline_C=base,amplitude_K=amp,hidden_beta02_upper_s=hi*external_ratio(.2),hidden_beta05_upper_s=hi*external_ratio(.5)))
        for b,iid,ar in det:dets.append(dict(run_id=a.run_id,beta=b,threshold_iid_K=iid,threshold_ar1_K=ar))
        traces.extend(dict(run_id=a.run_id,time_s=t0,temperature_C=y0,fit_C=f0,residual_K=e0) for t0,y0,f0,e0 in zip(tt,yy,mu,res))
    A=pd.DataFrame(air);F=pd.DataFrame(fits);V=pd.DataFrame(variants);D=pd.DataFrame(dets);T=pd.DataFrame(traces)
    for name,df in [('air_crossings',A),('fits',F),('fit_sensitivity',V),('detection',D),('fit_traces',T)]:df.to_csv(out/(name+'.csv'),index=False)
    W=F[(F.medium=='Water')&(F.heating_s==60)]; S=F[F.medium=='Sodium'];base=A[(A.campaign=='Base workbook') & A.crossing_s.notna()]
    ag=base.groupby(['nominal_C','protocol']).crossing_s.agg(['count','median','min','max']).reset_index();ag.to_csv(out/'air_summary.csv',index=False)
    wg=W.groupby('rpm').tau_s.agg(['count','median','min','max','std']).reset_index();wg.to_csv(out/'water_summary.csv',index=False)
    # Fig 1: air all repeats and protocol medians
    fig,ax=plt.subplots(1,2,figsize=(7.15,3.05));
    for i,(protocol,g) in enumerate(base.groupby('protocol',sort=False)):
        ax[0].scatter(g.nominal_C,g.crossing_s,s=9,alpha=.32,color=COL[i]);p=ag[ag.protocol==protocol];ax[0].plot(p.nominal_C,p['median'],'o-',color=COL[i],ms=4,label=protocol)
        sel=g[g.nominal_C==250];
        for k,id in enumerate(sel.run_id):
            x=s[s.run_id==id];t=x.time_s.to_numpy();y=x.temperature_C.to_numpy();a=A[A.run_id==id].iloc[0];ax[1].plot(t-t[0],(y-a.initial_C)/(a.terminal_C-a.initial_C),color=COL[i],alpha=.45,lw=.65,label=protocol if k==0 else None)
    ax[0].set(xlabel='Dry-block setpoint (°C)',ylabel='Recorded-window crossing (s)',title='(a) Repeat-level protocol dependence');ax[0].legend();ax[1].axhline(Q,color='.3',ls='--',lw=.8);ax[1].set(xlim=(0,100),ylim=(-.07,1.12),xlabel='Time from first sample (s)',ylabel='Normalised progress',title='(b) 250 °C: full repeat traces');ax[1].legend(loc='lower right');save(fig,figs/'air')
    # Fig 2: water and heating duration
    fig,ax=plt.subplots(1,2,figsize=(7.15,3.0));ax[0].scatter(W.rpm,W.tau_s,s=18,facecolors='none',edgecolors=COL[0],label='Individual run');ax[0].plot(wg.rpm,wg['median'],'o-',color=COL[1],ms=4,label='Median');ax[0].set(xlabel='Impeller speed (rpm)',ylabel='Decay constant (s)',title='(a) 60 s heating');ax[0].legend();w=F[(F.medium=='Water')&(F.rpm==0)];ax[1].scatter(w.heating_s,w.tau_s,color=COL[0],s=20);ax[1].set(xlabel='Heating duration (s)',ylabel='Decay constant (s)',title='(b) Static water');save(fig,figs/'water')
    # Fig 3: sodium fitted time and conditional intervals versus scenario envelope
    fig,ax=plt.subplots(1,2,figsize=(7.15,3.1),sharey=True)
    for j,(temp,g) in enumerate(S.groupby('nominal_C')):
        g=g.sort_values('velocity_m_s');x=g.velocity_m_s.to_numpy();y=g.tau_s.to_numpy()*1000;lo=g.conditional_lo_s.to_numpy()*1000;hi=g.conditional_hi_s.to_numpy()*1000
        ax[j].vlines(x,g.scenario_lo_s*1000,g.scenario_hi_s*1000,color=COL[1],lw=5,alpha=.27,label='Fit-scenario range');ax[j].errorbar(x,y,yerr=np.maximum(0,[y-lo,hi-y]),fmt='o-',ms=4,lw=1.1,capsize=3,color=COL[0],label='95% conditional interval');ax[j].set(xlabel='Nominal velocity (m/s)',title=f'({chr(97+j)}) {temp:.0f} °C');ax[j].legend(loc='best')
    ax[0].set_ylabel('Decay constant (ms)');save(fig,figs/'sodium')
    # Fig 4 residuals and fast-mode detection
    fig,ax=plt.subplots(1,2,figsize=(7.15,3.05));
    for temp,g in S.groupby('nominal_C'):
        for vel in [0,7]:
            id=g[g.velocity_m_s==vel].run_id.iloc[0];p=T[T.run_id==id];ax[0].plot(p.time_s,p.residual_K,lw=.8,label=f'{temp:.0f} °C, {vel} m/s')
    ax[0].axhline(0,color='.4',lw=.7);ax[0].set(xlabel='Workbook time (s)',ylabel='Residual (K)',title='(a) Sodium residual structure');ax[0].legend(ncol=2,fontsize=7)
    d=D.merge(S[['run_id','velocity_m_s']],on='run_id');d=d[d.velocity_m_s<=6];
    for col,label,c in [('threshold_iid_K','IID',COL[0]),('threshold_ar1_K','AR(1)',COL[1])]:
        p=d.groupby('beta')[col].agg(['min','median','max']);x=p.index.to_numpy();ax[1].fill_between(x,p['min'].to_numpy(),p['max'].to_numpy(),color=c,alpha=.14);ax[1].plot(x,p['median'],color=c,label=label)
    ax[1].set(xscale='log',yscale='log',xlabel=r'Fast/slow ratio $\beta$',ylabel='80%-power amplitude (K)',title='(b) Local detection sensitivity');ax[1].legend();save(fig,figs/'diagnostics')
    # Fig 5 structural uncertainty
    fig,ax=plt.subplots(1,2,figsize=(7.15,3.0));x=np.linspace(0,1.5,350);tau=.24
    for b,c in zip([0,.2,.5],COL):
        rr=np.exp(-x/tau) if b==0 else (np.exp(-x/tau)-b*np.exp(-x/(tau*b)))/(1-b);ax[0].plot(x,1-rr,color=c,label=f'β = {b:g}');ax[0].axvline(tau*external_ratio(b),color=c,ls=':',lw=.8)
    ax[0].axhline(Q,color='.35',ls='--',lw=.8);ax[0].set(xlabel='Time (s)',ylabel='External step progress',title='(a) Same visible decay, different response');ax[0].legend();b=np.linspace(0,1,201);ax[1].plot(b,[external_ratio(v) for v in b],color=COL[0]);ax[1].set(xlabel=r'Unresolved pole ratio $\beta$',ylabel=r'$t_{63}/\tau_s$',title='(b) Two-stage serial model');save(fig,figs/'identifiability')
    print('Air eligible',A.crossing_s.notna().sum(),'of',len(A),'water',len(F[F.medium=='Water']),'sodium',len(S));print(wg.to_string(index=False));print(S[['nominal_C','velocity_m_s','tau_s','conditional_lo_s','conditional_hi_s','scenario_lo_s','scenario_hi_s']].to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--data',default='data');p.add_argument('--out',default='results');p.add_argument('--figures',default='figures');p.add_argument('--bootstrap',type=int,default=300);a=p.parse_args();run(a.data,a.out,a.figures,a.bootstrap)
