#!/usr/bin/env python3
"""R9 reconstruction from released observations and attributed historical data."""
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='2'
import sys,argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.stats import norm
from itertools import product
ROOT=Path(__file__).resolve().parent;sys.path.insert(0,str(ROOT.parent/'analysis_r8'))
import run_all as r8
from legacy import crossing
from estimator import PairGrid,ext,bootstrap
from historical import tables

def clean(f):return {k:v for k,v in f.items() if k not in ['mu','res']}

def run(args):
    out=ROOT/'results';out.mkdir(exist_ok=True);rng=np.random.default_rng(args.seed);r,S=r8.read_data(ROOT.parent/'data');ex,hs,fem,dig=tables()
    for n,d in [('historical_excitation',ex),('historical_sodium',hs),('historical_fem_air',fem),('digitised_fem_h',dig)]:d.to_csv(out/(n+'.csv'),index=False)
    rows=[];sc=[];boot=[];refs={};pl=[]
    for a in r.itertuples():
        d=S[S.run_id==a.run_id];t=d.time_s.to_numpy();y=d.temperature_C.to_numpy()
        if len(t)==0:continue
        t=t-t[0]
        if a.protocol!='LCSR':
            v,*_=crossing(t,y);v240,*_=crossing(t[t<=240],y[t<=240]);pl.append(dict(run_id=a.run_id,T=a.nominal_C,protocol=a.protocol,campaign=a.campaign,full_cross=v,short_cross=v240));continue
        if a.medium=='Air':mask=np.ones(len(t),bool);alt=[('240s',t<=240,False,None,False,10),('drift',mask,True,None,False,10),('signed',mask,False,None,True,10),('wide_domain',mask,False,None,False,100)]
        else:
            mask=t<=(4 if a.medium=='Water' else 3.5);alt=[('2s',t<=2,False,None,False,10),('full',np.ones(len(t),bool),False,None,False,10),('drift',mask,True,None,False,10),('signed',mask,False,None,True,10),('omit',mask&(t>=.125),False,None,False,10),('wide_domain',mask,False,None,False,100)]
            if a.medium=='Sodium':alt.append(('tone',mask,False,2-50*np.mean(np.diff(t)),False,10))
        tt=t[mask];yy=y[mask];g=PairGrid(tt,n=64);f=g.fit(yy);meta=dict(run_id=a.run_id,medium=a.medium,T=a.nominal_C,campaign=a.campaign,v=a.velocity_m_s,rpm=a.rpm,H=a.heating_s,n=len(tt));rows.append(dict(**meta,**clean(f)))
        if f['identified']:
            ci,edge,sd=bootstrap(g,f,args.bootstrap,rng,5);boot.append(dict(run_id=a.run_id,lo=ci[0],hi=ci[1],edge_fraction=edge,sd=sd,draws=args.bootstrap))
        for name,m,drift,nu,signed,wide in alt:
            gg=PairGrid(t[m],drift,nu,n=48,signed=signed,hi_factor=wide);q=gg.fit(y[m]);sc.append(dict(run_id=a.run_id,scenario=name,**clean(q)))
        rho=np.clip(r8.lag(f['res']),-.95,.95);q=PairGrid(tt,rho=rho,n=48).fit(yy);sc.append(dict(run_id=a.run_id,scenario='AR1',**clean(q)))
        if a.run_id in ['AIR-001','SODIUM-160','WATER-172']:refs[a.run_id]=(tt,yy,f)
        if len(rows)%10==0:print('fitted',len(rows),flush=True)
    F=pd.DataFrame(rows);C=pd.DataFrame(sc);P=pd.DataFrame(pl);B=pd.DataFrame(boot,columns=['run_id','lo','hi','edge_fraction','sd','draws']);F=F.merge(B,on='run_id',how='left');F['reportable']=F.identified & F.edge_fraction.lt(.05);F['conditional_lo']=F.lo.where(F.reportable);F['conditional_hi']=F.hi.where(F.reportable)
    cc=C.groupby('run_id').agg(scenario_lo=('t63','min'),scenario_hi=('t63','max'),scenario_identified=('identified','sum'),scenario_count=('identified','size')).reset_index();F=F.merge(cc,on='run_id');F['all_scenarios_identified']=F.scenario_identified==F.scenario_count
    for n,d in [('reconstruction',F),('scenarios',C),('plunge',P),('bootstrap',B)]:d.to_csv(out/(n+'.csv'),index=False)
    a=F[(F.medium=='Air')&(F.campaign=='Base workbook')];p=P[(P.protocol=='Plunge')&(P.campaign=='Base workbook')];A=a.groupby('T').agg(n=('run_id','size'),one=('tau1','median'),tail=('tail','median'),exact=('t63','median'),resolved=('reportable','sum')).reset_index();A=A.merge(p.groupby('T').full_cross.median().rename('plunge_median'),on='T');A=A.merge(a[a.reportable].groupby('T').t63.median().rename('resolved_median'),on='T',how='left');A=A.merge(pd.read_csv(ROOT.parent/'data'/'published_air.csv'),left_on='T',right_on='T_C');A['historical_exact']=ext(A.tau_fast_s,A.tau_slow_s);A['historical_tail']=A.tau_slow_s*(1-np.log1p(-A.tau_fast_s/A.tau_slow_s));A.to_csv(out/'air_comparison.csv',index=False)
    N=F[F.medium=='Sodium'].merge(hs,on=['T','v']);N['one_ms']=1000*N.tau1;N['two_ms']=1000*N.t63;N.to_csv(out/'sodium_comparison.csv',index=False)
    I=ex.current_A.to_numpy();Y=ex.rise_K.to_numpy();p2=(I**2@Y)/(I**4).sum();fit=least_squares(lambda z:z[0]*I**z[1]-Y,[48,2],bounds=([0,.1],[1000,6]));eb=[]
    for _ in range(1000):
        ix=rng.choice(np.unique(I),9,replace=True);ids=np.concatenate([np.flatnonzero(I==i) for i in ix]);z=least_squares(lambda z:z[0]*I[ids]**z[1]-Y[ids],fit.x,bounds=([0,.1],[1000,6])).x;eb.append(z[1])
    excitation=dict(a_quadratic=p2,rmse_quadratic=float(np.sqrt(np.mean((Y-p2*I**2)**2))),a_free=fit.x[0],exponent=fit.x[1],rmse_free=float(np.sqrt(np.mean(fit.fun**2))),exponent_cluster_bootstrap=np.quantile(eb,[.025,.975]).tolist())
    D=dig.groupby('h_W_m2K').t63_s.mean().reset_index();h=D.h_W_m2K.to_numpy();y=D.t63_s.to_numpy()
    def add(h,z):return z[0]+z[1]*1000/h
    def rom(h,z):
        eta=h/z[1];chi=z[2];a=1+(1+chi)/eta;b=chi/eta;s=(a+np.sqrt(a*a-4*b))/2;return ext(z[0]*b/s,z[0]*s)
    def opt(fun,x,h,y):return least_squares(lambda z:fun(h,np.exp(z))-y,np.log(x),bounds=(np.log([.001,.001]+([.001] if len(x)==3 else [])),np.log([100,1e7]+([1e3] if len(x)==3 else []))),max_nfev=400)
    fm={}
    for name,fun,x in [('additive',add,[.3,1.8]),('two_node',rom,[.3,1000,2])]:
        z=np.exp(opt(fun,x,h,y).x);pred=fun(h,z);loo=[fun(h[i:i+1],np.exp(opt(fun,z,h[np.arange(len(h))!=i],y[np.arange(len(h))!=i]).x))[0] for i in range(len(h))];fm[name]=dict(parameters=z.tolist(),rmse=float(np.sqrt(np.mean((pred-y)**2))),loo_rmse=float(np.sqrt(np.mean((np.array(loo)-y)**2))));D[name]=pred
    D.to_csv(out/'fem_model_comparison.csv',index=False)
    t,yy,f=refs['SODIUM-160'];sd=np.std(f['res'],ddof=5);MC=[];g=PairGrid(t,n=64)
    for beta,amp in [(.1,.1),(.2,.5),(.5,.5)]:
        slow=.25;fast=beta*slow;truth=float(ext(fast,slow));mu=250+5*np.exp(-t/slow)+5*amp*np.exp(-t/fast);Y=mu+rng.normal(0,sd,(args.mc,len(t)));p=g.batch(Y);val=ext(p[:,0],p[:,1]);covered=[];edges=[]
        for j in range(args.mc):
            _,_,_,m=g.linear(Y[j],np.log(p[j]));ci,edge,_=bootstrap(g,dict(mu=m,res=Y[j]-m),args.mc_boot,rng,1);covered.append(ci[0]<=truth<=ci[1]);edges.append(edge)
        MC.append(dict(beta=beta,relative_amp=amp,true_t63=truth,median=float(np.median(val)),bias=float(np.mean(val-truth)),coverage=float(np.mean(covered)),mc=args.mc,boot=args.mc_boot,mean_edge_fraction=float(np.mean(edges))))
    MC=pd.DataFrame(MC);MC.to_csv(out/'mc_external.csv',index=False)
    R=pd.DataFrame([(eta,chi,eta/(eta+1+chi),*r8.rom(eta,chi)) for eta,chi in product(np.geomspace(.01,100,100),[.5,1,2,5])],columns=['eta','chi','internal_fraction','fast','slow']);R['mean']=R.slow+R.fast;R['external']=ext(R.fast,R.slow);R.to_csv(out/'thermal_contributions.csv',index=False)
    U=pd.DataFrame([(b,q,float(ext(b,1,q)),float(-np.log1p(-q))) for b,q in product(np.linspace(.01,.99,100),[.5,.6321205588,.9])],columns=['beta','fraction','two','one']);U['difference']=U.two-U.one;U.to_csv(out/'response_implications.csv',index=False)
    design=[]
    for ns,b,delay,duration in product([4,8,16,32,64],[.05,.1,.2,.5,.8],[0,.5,1],[3,5,10]):
        tt=np.arange(0,duration+1e-10,1/ns);E=np.exp(-tt);J=np.column_stack([np.ones(len(tt)),E,tt*E]);z=np.exp(-(tt+delay/ns)/b);orth=z-J@np.linalg.lstsq(J,z,rcond=None)[0];design.append((ns,b,delay,duration,(norm.ppf(.975)+norm.ppf(.8))/max(np.linalg.norm(orth),1e-30)))
    des=pd.DataFrame(design,columns=['samples_per_slow','beta','delay_samples','duration_slow','amplitude_over_noise_approx']);des.to_csv(out/'measurement_requirements.csv',index=False)
    summary=dict(runs=len(F),plunge_records=len(P),counts=F.groupby('medium').agg(n=('run_id','size'),identified=('identified','sum'),reportable=('reportable','sum'),stable=('all_scenarios_identified','sum')).to_dict('index'),excitation=excitation,fem=fm,mc=MC.to_dict('records'),air_group_resolved=int(A.resolved.sum()),air_historical_rmse=float(np.sqrt(np.mean((A.historical_exact-A.plunge_s)**2))),air_raw_recon_rmse=float(np.sqrt(np.mean((A.exact-A.plunge_median)**2))),seed=args.seed,bootstrap=args.bootstrap,source_note='FEM h digitised from thesis Figs 51 and 53; not solver arrays.')
    (out/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--seed',type=int,default=2026);p.add_argument('--bootstrap',type=int,default=200);p.add_argument('--mc',type=int,default=200);p.add_argument('--mc-boot',type=int,default=200);run(p.parse_args())
