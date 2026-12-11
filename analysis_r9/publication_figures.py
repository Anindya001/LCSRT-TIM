"""Publication-ready vector figures from R9 numerical tables (no private photographs)."""
from pathlib import Path
import sys,json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent;sys.path.insert(0,str(ROOT.parent/'analysis_r8'))
from legacy import save,COL
from estimator import ext

def main():
    R=ROOT/'results';P=ROOT/'figures';P.mkdir(exist_ok=True)
    read=lambda n:pd.read_csv(R/(n+'.csv'))
    ex=read('historical_excitation');A=read('air_comparison');N=read('sodium_comparison');F=read('reconstruction');D=read('fem_model_comparison');H=read('thermal_contributions');U=read('response_implications');M=read('mc_external');des=read('measurement_requirements');E=json.loads((R/'summary.json').read_text())['excitation'];fem=read('historical_fem_air')
    def fig():return plt.subplots(1,2,figsize=(7.15,3.35))
    def done(f,n):save(f,P/n)
    f,ax=fig()
    for h,g in ex.groupby('heating_s'):ax[0].plot(g.current_A,g.rise_K,'o-',ms=3,label=f'{h} s')
    ax[0].set(xlabel='Current (A)',ylabel='Temperature rise (K)',title='(a) Original feasibility data');ax[0].legend(ncol=2);x=np.linspace(.2,1,100);ax[1].scatter(ex.current_A,ex.rise_K,s=10,alpha=.65);ax[1].plot(x,E['a_quadratic']*x*x,label='Quadratic');ax[1].plot(x,E['a_free']*x**E['exponent'],'--',label='Free exponent');ax[1].set(xlabel='Current (A)',ylabel='Temperature rise (K)',title='(b) Empirical heating law');ax[1].legend();done(f,'01_excitation')
    f,ax=fig();ax[0].plot(A['T'],A.plunge_s,'ko-',label='Published plunge');ax[0].plot(A['T'],A.historical_exact,'s--',label='Archived poles, exact');ax[0].plot(A['T'],A.lcsr_published_s,':',label='Published reconstruction');ax[0].set(xlabel='Temperature (°C)',ylabel='Response (s)',title='(a) Historical comparison');ax[0].legend();ax[1].plot(A['T'],A.plunge_median,'ko-',label='Plunge median');ax[1].plot(A['T'],A.one,'v:',label='One-mode decay');ax[1].plot(A['T'],A.exact,'s--',label='All two-mode candidates');ax[1].scatter(A['T'],A.resolved_median,marker='D',label='Screened fits');ax[1].set(xlabel='Temperature (°C)',ylabel='Response (s)',title='(b) New group comparison');ax[1].legend();done(f,'02_air_reconstruction')
    f,ax=fig()
    for a,(T,g) in zip(ax,N.groupby('T')):
        a.plot(g.v,g.thesis_ms,'ko-',label='Thesis');a.plot(g.v,g.workbook_summary_ms,'^:',label='Workbook summary');a.plot(g.v,g.one_ms,'s--',label='One-mode');a.scatter(g.v,g.two_ms,marker='x',label='Two-mode candidate');a.set_yscale('log');a.set(xlabel='Nominal velocity (m/s)',ylabel='Time (ms)',title=f'{T:.0f} °C');a.legend()
    done(f,'03_sodium_reconciliation')
    f,ax=fig();ax[0].plot(D.h_W_m2K,D.t63_s,'ko',label='Digitised FEM');ax[0].plot(D.h_W_m2K,D.additive,label='a+b/h');ax[0].plot(D.h_W_m2K,D.two_node,'--',label='Two-node');ax[0].set(xscale='log',xlabel='Film coefficient (W/m² K)',ylabel='Crossing (s)',title='(a) Historical FEM comparison');ax[0].legend()
    for ch,g in H.groupby('chi'):ax[1].plot(g.eta,g.internal_fraction,label=f'χ={ch:g}')
    ax[1].set(xscale='log',xlabel='hA/g',ylabel='Internal fraction of mean',title='(b) Thermal contribution');ax[1].legend();done(f,'04_heat_transfer')
    f,ax=fig();w=F[(F.medium=='Water')&(F.H==60)];
    for mode,col,marker in [('tau1',COL[0],'o'),('t63',COL[1],'x')]:ax[0].scatter(w.rpm,w[mode]*1000,label={'tau1':'One-mode decay','t63':'Two-mode candidate'}[mode],color=col,marker=marker,s=17)
    ax[0].set(yscale='log',xlabel='Impeller speed (rpm)',ylabel='Time (ms)',title='(a) Water: fit alternatives');ax[0].legend();z=F.groupby('medium')[['identified','reportable','all_scenarios_identified']].sum();z.plot.bar(ax=ax[1],rot=0);ax[1].set(ylabel='Number of records',title='(b) Identification screens');ax[1].legend(['Nominal profile','+ bootstrap screen','All model scenarios']);done(f,'05_model_adequacy')
    f,ax=fig();ax[0].bar(np.arange(len(M)),100*M.coverage);ax[0].axhline(95,ls='--',c='k');ax[0].set(xticks=np.arange(len(M)),xticklabels=[f'{b:g}, {a:g}' for b,a in zip(M.beta,M.relative_amp)],ylim=(0,105),ylabel='Empirical coverage (%)',xlabel='Pole ratio, amplitude ratio',title='(a) Synthetic conditional coverage')
    for q,g in U.groupby('fraction'):ax[1].plot(g.beta,g.difference,label=f'{100*q:.1f}% crossing')
    ax[1].set(xlabel='Fast/slow ratio',ylabel='Additional delay / slow pole',title='(b) External response implication');ax[1].legend();done(f,'06_uncertainty_implications')
    f,ax=fig()
    for ns,g in des[(des.delay_samples==0)&(des.duration_slow==5)].groupby('samples_per_slow'):ax[0].plot(g.beta,g.amplitude_over_noise_approx,'o-',ms=3,label=str(ns))
    ax[0].set(yscale='log',xlabel='Fast/slow ratio',ylabel='Amplitude / noise SD',title='(a) Sampling sensitivity');ax[0].legend(title='Samples / slow pole')
    for delay,g in des[(des.samples_per_slow==8)&(des.duration_slow==5)].groupby('delay_samples'):ax[1].plot(g.beta,g.amplitude_over_noise_approx,'o-',ms=3,label=str(delay))
    ax[1].set(yscale='log',xlabel='Fast/slow ratio',ylabel='Cut-off amplitude / noise SD',title='(b) Delay sensitivity');ax[1].legend(title='Delay (samples)');done(f,'07_measurement_requirements')
    f,ax=fig();ax[0].plot(fem['T'],fem.fem_s,'o-',label='Historical COMSOL');ax[0].plot(fem['T'],fem.experimental_s,'s--',label='Historical reconstruction');ax[0].set(xlabel='Air setpoint (°C)',ylabel='Time (s)',title='(a) Original FEM vs experiment');ax[0].legend();beta=np.linspace(.001,.99,300);ax[1].plot(beta,ext(beta,1),label='Exact');ax[1].plot(beta,1-np.log1p(-beta),'--',label='Tail approximation');ax[1].set(xlabel='Fast/slow ratio',ylabel='Response / slow pole',title='(b) Reconstruction formula');ax[1].legend();done(f,'08_fem_and_reconstruction')

    O=read('model_order_3');Q=read('air_three_mode_comparison');K=A.merge(Q,on='T');f,ax=fig()
    ax[0].plot(K['T'],K.plunge_median,'ko-',label='Plunge median');ax[0].plot(K['T'],K.exact,'s--',label='Two-mode candidate');ax[0].plot(K['T'],K.three_candidate_median,'x:',label='Three-mode candidate');ax[0].set(yscale='log',xlabel='Air setpoint (°C)',ylabel='Time (s)',title='(a) Model-order sensitivity');ax[0].legend()
    z=O.groupby('medium').agg(favours_3=('delta_aicc_3_vs_2',lambda x:(x>10).sum()),boundary=('boundary_or_degenerate','sum'));z.plot.bar(ax=ax[1],rot=0);ax[1].set(ylabel='Number of records',title='(b) Diagnostic three-mode fits');ax[1].legend(['ΔAICc > 10','Boundary / degenerate']);done(f,'09_model_order')
    f,ax=fig();a=F[(F.medium=='Air')&(F.campaign=='Base workbook')].sort_values(['T','run_id']);xx=np.arange(len(a));ax[0].vlines(xx,a.scenario_lo,a.scenario_hi,color=COL[1],alpha=.6,label='Refit range');ax[0].vlines(xx,a.conditional_lo,a.conditional_hi,color=COL[0],linewidth=2,label='Conditional bootstrap');ax[0].scatter(xx,a.t63,s=8,c='k',label='Primary candidate');ax[0].set(xlabel='Base-workbook LCSR record (ordered)',ylabel='Time (s)',title='(a) Air reconstruction uncertainty');ax[0].legend()
    for medium,g in F[F.reportable].groupby('medium'):
        ax[1].scatter((g.hi-g.lo)/g.t63,(g.scenario_hi-g.scenario_lo)/g.t63,label=medium,s=14,alpha=.8)
    ax[1].set(xscale='log',yscale='log',xlabel='Bootstrap width / candidate',ylabel='Refit range width / candidate',title='(b) Precision vs model sensitivity');ax[1].legend();done(f,'10_response_uncertainty')

if __name__=='__main__':main()
