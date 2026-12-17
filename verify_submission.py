"""Checks for the current standalone manuscript.
Run after refit.py and validation/acquisition.py. Archived uncertainty tables
are checked, not represented as newly regenerated Monte Carlo ensembles.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import t
D=Path(__file__).resolve().parent
read=lambda p:pd.read_csv(D/'data'/(p+'.csv'))
count=0
def check(name,actual,expected,atol=1e-6):
    global count
    if not np.allclose(actual,expected,atol=atol,rtol=0):raise AssertionError((name,actual,expected))
    count+=1;print(f'PASS {count:02d}: {name}')
r=read('reconstruction')
for medium,expected in [('Air',[88,88,88,87]),('Water',[31,17,16,4]),('Sodium',[12,0,0,0])]:
    z=r[r.medium==medium];check(medium+' record and resolution counts',[len(z),sum(z.identified),sum(z.reportable),sum(z.all_scenarios_identified)],expected)
fresh=read('primary_refits').merge(r,on='run_id',suffixes=('_new',''),validate='1:1')
check('Primary fit count',len(fresh),131)
check('Primary modal decisions',fresh.identified_new,fresh.identified)
check('Reportable crossings',fresh.loc[fresh.reportable,'t63_new'],fresh.loc[fresh.reportable,'t63'],1e-4)
a=read('air_recalculated')
for k,val in [('one',17.70),('tail',13.43),('exact',13.06)]:
    check('Forward-plunge RMS '+k,np.sqrt(np.mean((a[k]-a.plunge_median)**2)),val,.005)
check('Air forward relative differences',[np.mean(abs(a.error_one_pct)),np.mean(abs(a.error_exact_pct))],[40.1,28.6],.06)
check('Air 250 C crossing medians',a.loc[a['T']==250,['lcsr_240','reverse_240','plunge_240']].values[0],[28.1,41.2,53.0],.05)
# Reverse-plunge comparison uses independent full-record medians.
rv=read('air_crossings').query("protocol=='Reverse plunge'").groupby('T').crossing_s.median()
z=a.set_index('T').join(rv.rename('reverse_full'))
check('Reverse-plunge RMS differences',[np.sqrt(np.mean((z[k]-z.reverse_full)**2)) for k in ['one','exact']],[12.84,18.40],.005)
check('Reverse-plunge mean absolute relative differences',[100*np.mean(abs(z[k]/z.reverse_full-1)) for k in ['one','exact']],[33.9,38.8],.05)
check('Air signed two-mode differences',[a.error_exact_pct.min(),a[a['T']>=250].error_exact_pct.max()],[-34.9,-17.8],.05)
w=read('water_summary').set_index('rpm')
check('Water median electrical decays',1000*w.loc[[0,600,1000],'median'],[702.6,283.2,276.0],.05)
d=read('effective_decay_uncertainty')
na=d.query("medium=='Sodium' and v<=6");wa=d.query("medium=='Water'")
check('Sodium mean and between-condition SD',1000*np.array([na.tau_s.mean(),na.tau_s.std()]),[247.8,6.5],.05)
z=read('flow_tests');z=z[(z.v_min==0)&(z.v_max==6)&(z.temperature=='common')]
h=z[z.fit=='ms'].iloc[0]
check('6-to-0 m/s contrast and 95% interval',[-h.change_ms,-h.hi95,-h.lo95],[5.07,-10.03,20.17],.005)
check('6-to-0 m/s drift contrast',-z[z.fit=='drift'].iloc[0].change_ms,-12.42,.005)
for label,z,expected in [('Sodium',na,[13.8,24.8]),('Water',wa,[97.4,311.0])]:
    check(label+' uncertainty widths',z[['conditional_width_ms','scenario_width_ms']].median(),expected,.05)
u=read('external_candidate_uncertainty')
for med,exp in [('Air',[3.3,13.5]),('Water',[74.2,85.5])]:
    z=u[(u.medium==med)&u.reportable]
    check(med+' relative uncertainty widths',z[['conditional_width_pct','scenario_width_pct']].median(),exp,.06)
check('Larger alternative-fit ranges in air',(u.query("medium=='Air'").scenario_to_conditional_width>1).sum(),85)
mc=read('mc_external').iloc[0]
check('Archived first-sample two-mode simulation',[mc.coverage,mc['median']*1000,mc.bias*1000,mc.mean_edge_fraction],[.945,285.5,411.4,.199],.05)
s=read('submission/record_threshold_summary')
for b,d,val in [(.1,5,1.52),(.1,10,1.87),(.5,5,5.13)]:
    check(f'Local median at beta={b}, d={d}',s[(s.beta==b)&(s.delay_ms==d)].median_K.iloc[0],val,.005)
design=read('submission/sampling_design')
check('Worst-case design thresholds',design[(design.delay_ms==10)&design.sampling_Hz.isin([32,128,256])].cutoff_amplitude_over_noise,[6.73,4.54,3.44],.005)
q=read('submission/fixed_delay_summary')
check('Nominal delay finite-amplitude validation counts',q[(q.delay_ms==5)&q.beta.isin([.5,.8,.95])].records_upper_below_0p8,[12,12,12])
cv=read('mc_coverage').query('block==5')
check('Archived conditional coverage range',100*np.array([cv.coverage.min(),cv.coverage.max()]),[91.3,93.5],1e-6)
z=read('model_order_3').query("medium=='Air'")
check('Air AICc reduction exceeding 10',(z.delta_aicc_3_vs_2>10).sum(),87)
m=read('air_three_mode_comparison').merge(a,on='T')
check('Three-mode RMS difference',np.sqrt(np.mean((m.three_candidate_median-m.plunge_median)**2)),427.4,.05)
# Check newly generated values when available, rather than only published reference tables.
g=D/'generated'/'acquisition'
if (g/'reference_fits.csv').exists():
    z=pd.read_csv(g/'reference_fits.csv').set_index('record')
    q=z.loc['SODIUM-160']
    check('Reference time scale and local first-sample thresholds',[q.tau_reference_ms,q.first_sample_threshold_K,q.tone_same_sd_K,q.tone_reduced_sd_K],[252.67,.802,.807,.540],.005)
    check('Reference sampling count',z.n.sum(),1336)
# Water profile diagnostics.
water=read('water_models').query("cov=='iid'")
improved=water.delta_aicc>10
check('Water AICc improvement and upper-profile-boundary counts',[improved.sum(),(improved&water.upper_hit).sum()],[28,9])
p=read('water_profiles').query("cov=='iid'")
for rid,expect in [('WATER-172',False),('WATER-185',True),('WATER-197',True)]:
    z=p[p.run_id==rid].sort_values('slow_s')
    check('Water profile at upper domain '+rid,bool(z.iloc[-1].diagnostic_lr<=3.84146),expect)
# Experimental-only water model and manuscript sodium full-range contrast.
from validation.water_rom import analyse, trend, fit_trend, invariant, rms, heating_feasibility
water,selected,p,t0,k,chi=analyse()
n=water.rpm.to_numpy(); med=water['median'].to_numpy()
check('Water empirical parameters',[p[0]*1000,p[1]*1000,p[2]],[223.8,474.8,90.6],.06)
check('Water empirical RMS',1000*rms(trend(p,n)-med),26.4,.05)
loo=[trend(fit_trend(np.delete(n,i),np.delete(med,i)),n[i])-med[i] for i in range(len(n))]
check('Water leave-one-speed-out RMS',1000*rms(loo),39.4,.05)
check('Four water record IDs',len(selected),4)
P=selected.fast.to_numpy()*selected.slow.to_numpy();S=selected.fast.to_numpy()+selected.slow.to_numpy()
check('Experimental invariant tau0 kappa chi',[1000*t0,k,chi],[287.353,4.847214,2.545426],.001)
check('Pole-sum RMS residual',1000*rms(S-t0-k*P),8.7603,.001)
loo=[invariant(np.delete(P,i),np.delete(S,i))[0] for i in range(4)]
check('Water invariant leave-one-record-out range',1000*np.array([min(loo),max(loo)]),[275.6,295.8],.05)
beta=selected.fast.to_numpy()/selected.slow.to_numpy();u=t0/selected.slow.to_numpy()
pr=beta**2*(1-u)/(u-beta);obs=selected.amp_fast/selected.amp_slow
check('Water junction-only cut-off ratio range',[min(pr),max(pr)],[.1147404,.2594268],1e-6)
check('Water fitted amplitude ratio range',[min(obs),max(obs)],[.6787657,1.1613318],1e-6)
limits,lower,upper=heating_feasibility(selected)
check('Water finite heating duration',selected.H.to_numpy(),[60.,60.,60.,60.])
check('Water common internal-time necessary bounds (ms)',1000*np.array([lower,upper]),[185.897373,166.298062],1e-5)
check('Water nominal infeasibility gap (ms)',1000*(lower-upper),19.599311,1e-5)
f=read('flow_tests');z=f[(f.v_min==0)&(f.v_max==7)&(f.temperature=='common')]
h=z[z.fit=='ms'].iloc[0]
check('7-to-0 m/s contrast and nominal interval',[-h.change_ms,-h.hi95,-h.lo95],[50.9,-5.8,107.6],.05)
check('7-to-0 m/s drift contrast',-z[z.fit=='drift'].iloc[0].change_ms,-7.45,.005)
from validation.structural_bounds import crossing, tolerance_ratio
check('Structural 5% ratio limits',[tolerance_ratio(.05,m) for m in (1,2,3)],
      [.04877057556,.02469008797,.01652854618],1e-9)
check('Structural illustrative response upper bound (ms)',250*crossing(.1,1),276.33893357,1e-6)
check('Structural repeated-pole limits',[crossing(1.,m) for m in (1,2,3)],
      [2.14619322062,3.25825246887,4.35199268780],1e-9)
check('No hidden modes',crossing(.1,0),1.,1e-12)
# Baseline-drift estimates at 7 m/s, quoted with Fig. 6(c).
fs=read('fit_sensitivity').query("kind=='scenario' and mode=='raw' and window_s==3.5 and omit_s==0 and drift==True").set_index('run_id').tau_s
check('Sodium 7 m/s drift estimates (ms)',1000*fs.loc[['SODIUM-165','SODIUM-171']],[253.4,234.1],.05)
# Comparison with a baseline: Section VI-B.
import surveillance
q,table,*_=surveillance.analyse()
check('Air scatter of effective constant and candidate response time (%)',[100*q['sd_eff'],100*q['sd_t63']],[4.3,10.7],.05)
check('Scatter ratio and combinations with larger response-time scatter',[q['ratio'],q['groups_t63_larger'],q['groups']],[2.5,15,15],.05)
check('Scatter ratio bootstrap interval',surveillance.ratio_interval(),[1.8,3.6],.05)
check('Between-campaign SD (%) and F ratio',[100*q['sd_between'],q['F']],[4.4,6.6],.05)
check('Alarm limits (%)',table.alarm_limit_pct,[8.7,15.3,14.5],.05)
check('Increase detected with 90% power (%)',table.detected_90pct_power_pct,[16.0,28.2,26.8],.05)
check('Later air tests and alarms',[q['later'],q['alarms_within'],q['alarms_between']],[55,16,3])
check('Water alarm limit for two reference tests (%)',q['water_limit'],15.5,.05)
wv=surveillance.analyse()[4]
check('Water alarms up to 180 rpm and above',[wv[wv.rpm<=180].alarm.sum(),(wv.rpm<=180).sum(),wv[wv.rpm>180].alarm.sum(),(wv.rpm>180).sum()],[16,16,1,6])
check('Median water increase at 180 rpm (%)',100*np.expm1(wv[wv.rpm==180].change.median()),22.9,.05)
# Uncertainty budget: Table I and Section VI-A.
import uncertainty_budget
b,alt,noise,bounds=uncertainty_budget.analyse(); b=b.set_index('quantity').to_numpy()
check('Budget: repeatability (%)',b[:,0],[4.3,10.7,6.7,2.6],.06)
check('Budget: between campaigns in air (%)',b[:2,1],[4.4,14.1],.06)
check('Budget: choice of fit (%)',b[:,2],[5.8,4.2,17.3,3.0],.06)
check('Budget: combined (%)',b[:,3],[8.4,18.2,18.5,4.0],.06)
check('Budget: expanded, k=2 (%)',b[:,4],[17,36,37,8],.5)
check('Air: median change of the effective constant, AR(1) and drift (%)',[alt['tau1']['AR1'],alt['tau1']['drift']],[-15.0,-12.6],.06)
check('Noise within one record, water and sodium (%)',[noise['water'],noise['sodium']],[5.0,1.4],.06)
check('Rectangular standard uncertainty of t63/tau_s',[bounds[.1],bounds[1]],[.030,.33],.001)
print(f'{count} manuscript-alignment checks passed.')
