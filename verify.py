"""Independent consistency checks against the supplied tables. Does not run the full Monte Carlo."""
from pathlib import Path
from itertools import permutations
import pandas as pd
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.stats import chi2, t
D=Path(__file__).resolve().parent/'data'
def read(n):return pd.read_csv(D/(n+'.csv'))
count=0
def check(name,a,b,tol=1.e-7):
    global count
    if not np.allclose(a,b,atol=tol,rtol=0):raise ValueError((name,a,b))
    count+=1
    print(f'PASS {count:02d}  {name}')
def crossing(f,s):
    return brentq(lambda x:(s*np.exp(-x/s)-f*np.exp(-x/f))/(s-f)-np.exp(-1),0,10*s,xtol=1.e-14)
r=read('reconstruction')
check('Number of electrical decays',len(r),131)
check('Reconstruction scenarios',len(read('scenarios')),753)
for med,ns in [('Air',[88,88,88,87]),('Water',[31,17,16,4]),('Sodium',[12,0,0,0])]:
    x=r[r.medium==med]
    check(med+' modal screens',[len(x),sum(x.identified),sum(x.reportable),sum(x.all_scenarios_identified)],ns)
z=r[r.reportable]
check('External crossings from the 104 eligible pole pairs',[crossing(q.fast,q.slow) for q in z.itertuples()],z.t63)
a=read('air_recalculated')
for k,val in [('one',17.70),('tail',13.43),('exact',13.06)]:
    check('Air RMS '+k,np.sqrt(np.mean((a[k]-a.plunge_median)**2)),val,.005)
u=read('external_candidate_uncertainty')
for med,exp in [('Air',[13.55,3.33]),('Water',[85.50,74.16])]:
    x=u[(u.medium==med)&u.reportable]
    check(med+' matched relative widths',x[['scenario_width_pct','conditional_width_pct']].median(),exp,.005)
check('Larger alternative-fit widths in air',(u.query("medium=='Air'").scenario_to_conditional_width>1).sum(),85)
d=read('effective_decay_uncertainty')
na=d[d.medium=='Sodium'].sort_values(['T','v'])
wa=d[d.medium=='Water']
check('Water median electrical widths',wa[['conditional_width_ms','scenario_width_ms']].median(),[97.4,311.0],.05)
check('Sodium median electrical widths',na[na.v<=6][['conditional_width_ms','scenario_width_ms']].median(),[13.8,24.8],.05)
for v,exp in [(5,[8,249.77,4.76,14.05,5.63]),(6,[10,247.76,6.47,22.39,9.04]),(7,[12,235.62,30.91,107.38,45.57])]:
    x=1000*na[na.v<=v].tau_s
    check('Sodium through '+str(v)+' m/s',[len(x),x.mean(),x.std(),np.ptp(x.values),100*np.ptp(x.values)/x.mean()],exp,.005)
check('Overlap of alternative ranges',1000*np.array([na.scenario_lo_s.max(),na.scenario_hi_s.min()]),[239.40,246.09],.005)
for row in read('internal_limit_thresholds').itertuples():
    eta=row.eta_min_exact_crossing
    a0=1+(1+row.chi)/eta
    s,f=np.roots([1,-a0,row.chi/eta])*250
    check(f'Coupled roots and crossing chi={row.chi}, tolerance={row.tolerance_fraction}',[s,f,crossing(f,s)],[row.slow_ms_if_tau0_250,row.fast_ms_if_tau0_250,250*(1+row.tolerance_fraction)])
check('Hidden-pole factor',crossing(.5,1),1.58504,.000005)
sens=read('fit_sensitivity')
tr=read('traces').groupby('run_id')
targets=sens.query("kind=='scenario' and mode=='raw' and omit_s==0 and window_s>2")
check('Number of independent exponential refits',len(targets),86)
errors=[]
for q in targets.itertuples():
    a=tr.get_group(q.run_id)
    x=a.t_s.to_numpy(); y=a.y_C.to_numpy()
    def rss(logtau):
        X=np.column_stack([np.ones(len(x)),np.exp(-x/np.exp(logtau))]+[x]*int(q.drift))
        return np.linalg.lstsq(X,y,rcond=None)[1][0]
    opt=minimize_scalar(rss,bounds=(-5,2),method='bounded',options={'xatol':1e-11})
    if not opt.success:raise RuntimeError(q.run_id)
    errors.append(abs(np.exp(opt.x)-q.tau_s))
check('All 86 baseline refits within 1 microsecond',max(errors),0,1e-6)
print('Largest absolute refit discrepancy (ms): %.7f'%(1000*max(errors)))
# Cross-check common slopes by averaging separate regressions on balanced grids.
flows=read('flow_tests')
for lo,hi in [(0,5),(0,6),(3,6),(0,7)]:
    label=f'{lo} to {hi} m/s '
    h=flows.query("fit=='ms' and temperature=='common' and v_min==@lo and v_max==@hi").iloc[0]
    v=na[na.v.between(lo,hi)]
    x=v.v.unique()
    Y=1000*v.tau_s.to_numpy().reshape(2,-1)
    b=np.polyfit(x,Y.mean(axis=0),1)[0]
    change=b*(hi-lo)
    check(label+'mean slope change',change,h.change_ms)
    xc=x-x.mean()
    residuals=Y-Y.mean(axis=1,keepdims=True)-b*xc
    se=np.linalg.norm(residuals)*(hi-lo)/np.sqrt((Y.size-3)*2*(xc@xc))
    check(label+'90% interval',t.interval(.90,Y.size-3,loc=change,scale=se),[h.lo90,h.hi90])
    check(label+'TOST probabilities',[max(t.cdf((change-m)/se,Y.size-3),t.sf((change+m)/se,Y.size-3)) for m in [12.5,25]],[h.ols_tost_5pct,h.ols_tost_10pct])
    perms=np.array(list(permutations(xc)))
    slopes=[perms@y/(xc@xc) for y in Y]
    p=np.mean(abs(np.add.outer(*slopes)/2)>=abs(b)-1e-9)
    check(label+'permutation test',p,h.permutation_p)
    for k in (1,5,10):
        sd=1000*sens.query("kind=='bootstrap' and mode=='raw' and block==@k").set_index('run_id').loc[v.run_id].bootstrap_sd_s.to_numpy()
        basis=np.repeat(np.eye(2),len(x),axis=0)/sd[:,None]
        Q=np.linalg.lstsq(basis,Y.ravel()/sd,rcond=None)[1][0]
        check(label+'conditional consistency block '+str(k),chi2.sf(Q,Y.size-2),h['Q%d_p'%k])
air=read('air_recalculated')
check('Smaller two-mode discrepancy at all nine temperatures',(air.error_exact_pct.abs()<air.error_one_pct.abs()).sum(),9)
check('Air medians at 250 C',air.loc[air['T']==250,['lcsr_240','reverse_240','plunge_240']].values[0],[28.11793,41.241147,52.987424],.00001)
fresh=read('primary_refits').merge(r,on='run_id',suffixes=('_new',''),validate='1:1')
check('Number of fresh primary fits',len(fresh),131)
check('Modal decisions in fresh fits',fresh.identified_new.to_numpy(),fresh.identified.to_numpy())
check('Fresh crossings within 0.1 ms of released values',fresh.loc[fresh.reportable,'t63_new'],fresh.loc[fresh.reportable,'t63'],1e-4)
h=flows.query("fit=='ms' and temperature=='common' and v_min==0 and v_max==6").iloc[0]
check('Fitted contrast for a decrease from 6 to 0 m/s',[-h.change_ms,-h.hi95,-h.lo95],[5.07,-10.03,20.17],.005)
from rom_transient import simultaneous
z=read('rom_ramp').set_index('eta_end')
for e in (100,50,10,5):
    _,root=simultaneous(e,method='Radau')
    check(f'Independent Radau integration to eta = {e}',root*250,z.loc[e,'tq_ms'],.00001)
    s,f=np.roots([1,-(1+2/e),1/e])*250
    check(f'Final fixed-conductance poles and step crossing at eta = {e}',[s,f,crossing(f,s)],z.loc[e,['slow_ms','fast_ms','step_ms']].values)
check('Additional lag for moderate and large conductance changes',z.loc[[50,5],'added_ms'],[3.21,41.46],.005)
for desc,table in [('conductance sweep',z),('capacity and duration sweep',read('rom_sensitivity'))]:
    check('Analytical delay bounds over '+desc,np.all((table.added_ms>=-1e-6)&(table.added_ms<=table.upper_added_ms+1e-6)),True)
check('Number of sensitivity cases',len(table),36)
check('Sensitivity range for halving conductance',table[table.eta_end==50].added_ms.agg(['min','max']),[1.51,8.86],.005)
effective=read('electrical_refits').merge(d,on='run_id',validate='1:1')
check('Fresh water and sodium one-mode estimates',len(effective),43)
check('Logged-window refits within one microsecond',effective.effective_s,effective.tau_s,1e-6)
for lo in [0,3]:
    fs=effective.query("medium=='Sodium' and v>=@lo and v<=6").copy()
    within=fs.v-fs.groupby('T').v.transform('mean')
    dec=(lo-6)*1000*within@fs.effective_s/(within@within)
    check(f'Reduced-flow contrast from raw records, 6 to {lo} m/s',dec,5.07 if lo==0 else 10.79,.005)
print(f'{count} checks passed.')
