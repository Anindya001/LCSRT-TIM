"""Numerical figure panels for the current seven-figure standalone manuscript."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter,NullLocator
from matplotlib.lines import Line2D
from scipy.optimize import brentq
D=Path(__file__).resolve().parent
OUT=D/'figures';OUT.mkdir(exist_ok=True)
read=lambda name:pd.read_csv(D/'data'/(name+'.csv'))
C='#173344'; B='#006798'; R='#AF460D'; G='#00765E'; P='#77518C'; N='#506370'; L='#B3C9D2'
cols=[B,R,G,P]; marks=['o','s','^','D']; styles=['-','--','-.',':']
mpl.rcParams.update({'font.family':'serif','font.serif':['Liberation Serif','Times New Roman','STIXGeneral'],'mathtext.fontset':'stix','font.size':9,'axes.labelsize':9,'axes.titlesize':9.6,'axes.titleweight':'bold','axes.titlepad':6,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.62,'axes.edgecolor':N,'xtick.color':C,'ytick.color':C,'text.color':C,'axes.labelcolor':C,'ytick.labelsize':8,'xtick.labelsize':8,'xtick.major.size':2.5,'ytick.major.size':2.5,'axes.axisbelow':True,'grid.color':'#DAE3E6','grid.linewidth':.48,'lines.markersize':4.2,'lines.linewidth':1.3,'legend.fontsize':8.2,'legend.frameon':False,'legend.handlelength':1.8,'legend.handletextpad':.5,'legend.labelspacing':.32,'legend.columnspacing':.9,'legend.borderaxespad':.2,'pdf.fonttype':42})
def panels(titles,h=2.24,ratios=None):
    global fig
    fig,aa=plt.subplots(1,len(titles),figsize=(7.08,h),width_ratios=ratios,layout='constrained')
    fig.get_layout_engine().set(w_pad=.028,h_pad=.03,wspace=.042)
    for i,(a,t) in enumerate(zip(aa,titles)):
        a.set_title('('+chr(97+i)+')  '+t,loc='left');a.grid(axis='y')
    return aa
def save(i):
    fig.savefig(OUT/('fig'+str(i).zfill(2)+'.pdf'),metadata={'CreationDate':None,'ModDate':None});plt.close(fig)
def note(a,x,y,s,col=C,ha='left',**kw):
    a.text(x,y,s,ha=ha,va='center',fontsize=8.4,color=col,**kw)
def ref(a,y=0):a.axhline(y,lw=.8,ls=(0,(3,2)),color=N,zorder=1)
def logticks(a,axis,ticks):
    getattr(a,'set_'+axis+'scale')('log')
    k=getattr(a,axis+'axis');k.set_major_formatter(ScalarFormatter());k.set_minor_locator(NullLocator())
    getattr(a,'set_'+axis+'ticks')(ticks)
def series(a,x,y,j,l,**kw):
    a.plot(x,y,color=cols[j],marker=marks[j],ls=styles[j],label=l,mec='white',mew=.4,**kw)
def points(a,x,y,j,l,**kw):
    a.plot(x,y,ls='none',color=cols[j],marker=marks[j],label=l,**kw)
def ticktemp(a,x):a.set_xticks(x);a.set_xlabel('Air setpoint (°C)')
f=read('fits');na=f.query("medium=='Sodium'");w=f.query("medium=='Water' and H==60")
air=read('air_recalculated');x=air['T'].values
rec=read('reconstruction')
sc=read('scenarios').merge(rec[['run_id','medium','t63']],on='run_id',suffixes=('','_0')).query("medium=='Air'").copy()
sc['change']=100*(sc.t63/sc.t63_0-1)
u=read('external_candidate_uncertainty').query('reportable')
rom=read('rom');m=json.loads((D/'data/model_summary.json').read_text())

# Fig. 1(e): timing schematic only; the original photos and circuit are not in this release.
fig,ax=plt.subplots(figsize=(7.08,.85),layout='constrained')
ax.set(xlim=(0,12),ylim=(0,1));ax.axis('off')
ax.plot([.1,3],[.4,.4],color=R,lw=2);ax.plot([3,6],[.4,.4],color=N,ls='--')
ax.plot([6,11.9],[.4,.4],color=B,lw=1.4)
ax.scatter(np.arange(6,12),np.full(6,.4),color=B,s=10)
for x0,label in [(1.5,'Heating H'),(4.5,'Relay settling: 5 ms nominal; 10 ms worst'),(9,'Periodic sampling')]:
    ax.text(x0,.8,label,ha='center',fontsize=8)
ax.text(3,.1,'Current cut-off',ha='center',fontsize=8)
ax.text(6,.1,'First valid sample (t=0)',ha='center',fontsize=8)
ax.annotate('',xy=(10,.22),xytext=(9,.22),arrowprops=dict(arrowstyle='<->',color=B))
ax.text(9.5,.05,r'$\Delta t$',ha='center',fontsize=8)
save('01e')
# Fig. 2(c): thermal model (the manuscript draws the construction and circuit in TikZ).
fig,a=plt.subplots(figsize=(3.5,2.4),layout='constrained');a.set_title('(c) Normalised time constants')
z=rom.query('chi==1 and eta>=.1')
for j,(key,label) in enumerate([('slow',r'$\tau_s$'),('fast',r'$\tau_f$'),('t63',r'$t_{63}$')]):
    a.plot(z.eta,z[key],c=cols[j],ls=styles[j],label=label)
a.set(xscale='log',yscale='log',xlabel=r'Conductance ratio $\eta$',ylabel=r'Time relative to $\tau_0$');a.legend()
save('02c')
# Fig. 3: the current record-based threshold analysis.
a,b=panels(['Thresholds on recorded sodium grids','Sampling rate and fixed delay'],2.55)
S=read('submission/record_threshold_summary')
BETA=[.02,.05,.1,.25,.5,.8,.95]
a.axvspan(.02,1-np.exp(-.05),color='.93',label=r'$\leq5\%$ increment bound')
for j,d in enumerate([5,10]):
    z=S[S.beta.isin(BETA)&(S.delay_ms==d)].sort_values('beta')
    a.plot(z.beta,z.median_K,color=cols[j],marker=marks[j],ls=styles[j],label=f'{d} ms (median'+(', range)' if d==5 else ')'))
    if d==5:a.errorbar(z.beta,z.median_K,yerr=[z.median_K-z.min_K,z.max_K-z.median_K],fmt='none',ecolor=cols[j],capsize=2,lw=.8)
a.set(xscale='log',yscale='log',xlim=(.02,1),ylim=(.5,5000),xlabel=r'Time-constant ratio $\beta$',ylabel='Cut-off amplitude (K)')
a.set_xticks([.02,.05,.1,.25,.5,.95],['0.02','0.05','0.1','0.25','0.5','0.95']);a.legend(fontsize=7)
design=read('submission/sampling_design')
for j,(d,z) in enumerate(design.groupby('delay_ms')):series(b,z.sampling_Hz,z.cutoff_amplitude_over_noise,j,f'{d} ms')
logticks(b,'x',[16,32,64,128,256]);b.set(xlabel='Sampling rate (Hz)',ylabel='Cut-off amplitude / noise SD',ylim=(0,9));b.legend()
save(3)
# Fig. 4: air.
a,b,c=panels(['Air at 250 °C','Reconstructed response','Difference from plunge'],2.4)
raw=read('air_250')
for j,label in enumerate(['LCSR','Plunge','Reverse plunge']):
    z=raw[raw.protocol==label]
    a.plot(z.t_s,z.normalised,c=cols[j],ls=styles[j],label=label)
q=1-np.exp(-1)
ref(a,q);note(a,146,.69,'63.2%',N)
a.set(xlabel='Time (s)',ylabel='Normalised change',xlim=(-4,248),ylim=(-.045,1.08));a.legend(loc='lower right',fontsize=7.8)
for j,k,l in [(2,'plunge_median','Forward plunge'),(1,'one','One mode'),(0,'exact','Two modes')]:
    series(b,x,air[k],j,l)
    if j!=2:
        diff=100*(air[k]/air.plunge_median-1)
        points(c,x+(j-.5)*14,diff,j,l,ms=3.5)
        c.vlines(x+(j-.5)*14,0,diff,color=cols[j],lw=1.1)
for ax in (b,):ax.set(ylabel='Median time (s)',ylim=(0,90),yticks=[0,20,40,60,80])
ref(c);c.set(ylabel='Signed difference (%)',ylim=(-54,48))
for ax in (b,c):ticktemp(ax,x[::2]);ax.set_xlim(126,574);ax.legend(loc='upper right',fontsize=7.7,handlelength=1.4)
save(4)

# Fig. 5: FEM response, water and approach to internal limit.
a,b,c=panels(['FEM response and models','Stirred-water measurements','Approach to internal limit'],2.5)
z=read('fem_model_comparison');h=z.h_W_m2K/1000
a.plot(h,z.two_node,c=B,label='Two nodes',lw=1.7)
a.plot(h,z.additive,c=R,label='Additive',ls='--')
a.plot(h,z.t63_s,'o',mfc='white',mec=C,ms=3.7,label='FEM results')
logticks(a,'x',[1,2,5,10,20,60]);a.set(xlabel=r'$h$ (kW m$^{-2}$ K$^{-1}$)',ylabel=r'Crossing $t_{63}$ (s)',ylim=(0,2.29));a.legend()
rpm=sorted(w.rpm.unique())
for j,v in enumerate(rpm):
    z=w[w.rpm==v].tau_s.values*1000
    b.scatter(j+np.linspace(-.15,.15,len(z))*(len(z)>1),z,color=B,s=10)
    b.hlines(np.median(z),j-.33,j+.33,color=R,lw=1.8)
b.set(xticks=range(10),xticklabels=[str(int(v)) for v in rpm],xlabel='Impeller speed (rpm)',ylabel='Effective decay (ms)',ylim=(230,835),xlim=(-.6,9.6))
b.tick_params(axis='x',labelsize=7.6,labelrotation=48,pad=1)
b.legend(handles=[Line2D([],[],color=B,marker='o',ls='',label='Record'),Line2D([],[],color=R,lw=1.8,label='Median')],loc='upper right')
for j,(k,z) in enumerate(rom.groupby('chi')):
    z=z[z.eta>=1]
    c.plot(z.eta,(z.t63-1)*100,c=cols[j],ls=styles[j],label=rf'$\chi={k:g}$')
ref(c,5);ref(c,10)
c.plot(40.2342,5,'o',mfc='white',mec=R,ms=5)
logticks(c,'x',[1,3,10,30,100]);logticks(c,'y',[1,5,10,50,100,500])
c.set(xlabel=r'Conductance ratio $\eta=hA/g$',ylabel=r'Excess over $\tau_0$ (%)',ylim=(.9,750),xlim=(1,113))
c.legend(loc='upper right',fontsize=7.5,handlelength=1.3,labelspacing=.14)
save(5)

# Fig. 6: sodium.
a,b,c=panels(['Sodium at 350 °C','Sodium through 6 m/s','At 7 m/s'],2.4,[1,1.25,.76])
tr=read('traces')
for j,i in enumerate(['SODIUM-166','SODIUM-167','SODIUM-169']):
    row=na[na.run_id==i].iloc[0];z=tr[tr.run_id==i]
    baseline=z.fit_C.iloc[0]-row.amplitude_K
    a.scatter(z.t_s,z.y_C-baseline,s=3.6,color=cols[j],marker=marks[j],alpha=.72)
    a.plot(z.t_s,z.fit_C-baseline,color=cols[j],ls=styles[j],label=f'{row.v:.0f} m/s')
a.set(xlabel='Time from first sample (s)',ylabel='Excess over baseline (K)',xlim=(-.03,1.5),ylim=(-.8,10));a.legend()
for ax in [b,c]:
    ax.set(xscale='log',xlim=(.1,100),xlabel=r'Conductance ratio $\eta=hA/g$')
    ax.set_xticks([.1,1,10,100],['0.1','1','10','100'])
z=read('rom_ramp')
d.fill_between(z.eta_end.to_numpy(),z.added_ms.to_numpy(),z.upper_added_ms.to_numpy(),color='#e4eff4')
d.plot(z.eta_end,z.added_ms,c=B,label='Gradual fall')
d.plot(z.eta_end,z.upper_added_ms,c=R,ls='--',label='Immediate fall')
d.set(xscale='log',xlim=(108,4.45),ylim=(-4,104),xlabel=r'Final conductance ratio $\eta_1$',ylabel='Added delay (ms)')
d.set_xticks([100,50,20,10,5],['100','50','20','10','5'])
for end,xx,yy in [(50,50,20),(5,19,42)]:
    v=float(z.loc[z.eta_end==end,'added_ms'].iloc[0])
    d.scatter(end,v,color=B,s=15,zorder=4)
    d.annotate(f'{v:.2f}',(end,v),xytext=(xx,yy),ha='center',va='center',color=B,fontsize=8.6,arrowprops=dict(arrowstyle='-',color=B,lw=.7))
d.legend(loc='upper left',fontsize=7.8,handlelength=1.5)
save(5)
a,b,c=panels(['Approach to the internal limit','Sodium through 6 m/s','At 7 m/s'],2.33,[1.12,1.21,.64])
for j,(k,z) in enumerate(rom.groupby('chi')):
    z=z[z.eta>=1]
    a.plot(z.eta,(z.t63-1)*100,c=cols[j],ls=styles[j],label=rf'$\chi={k:g}$')
ref(a,5);ref(a,10)
a.plot(40.2342,5,'o',mfc='white',mec=R,ms=5)
logticks(a,'x',[1,3,10,30,100]);logticks(a,'y',[1,5,10,50,100,500])
a.set(xlabel=r'Conductance ratio $\eta=hA/g$',ylabel=r'Excess over $\tau_0$ (%)',ylim=(.9,750),xlim=(1,113))
a.legend(loc='upper right',fontsize=7.5,handlelength=1.3,labelspacing=.14)
for ax in [b,c]:
    ax.axhspan(239.4,246.09,color='#E3F1EB',zorder=0)
    for j,(k,z) in enumerate(na.groupby('T')):
        z=z[z.v<7] if ax==b else z[z.v==7]
        ix=np.arange(len(z))+(j-.5)*.29 if ax==b else [j]
        ax.vlines(ix,z.scenario_lo_s*1000,z.scenario_hi_s*1000,color=cols[j],alpha=.28,lw=5)
        ax.vlines(ix,z.ci_lo_s*1000,z.ci_hi_s*1000,color=cols[j],lw=1)
        for yy in (z.ci_lo_s,z.ci_hi_s):ax.plot(ix,yy*1000,'_',color=cols[j],ms=5)
        points(ax,ix,z.tau_s*1000,j,f'{k:.0f} °C',mec='white',mew=.3,ms=4.7)
    ax.set_ylabel('Effective decay (ms)')
b.set(xticks=range(5),xticklabels=[0,3,4,5,6],xlabel='Nominal velocity (m/s)',ylim=(216,284),xlim=(-.55,4.57))
b.legend(ncol=2,loc='upper center',handlelength=.9)
c.set(xticks=[0,1],xticklabels=['250','350'],xlabel='Temperature (°C)',ylim=(90,405),xlim=(-.58,1.58))
save(6)
e,a,b=panels(['Electrical decay','External crossing','Air fit sensitivity'],2.35,[1,1,.97])
for j,(k,z) in enumerate(read('effective_decay_uncertainty').groupby('medium')):
    e.scatter(z.conditional_width_ms,z.scenario_width_ms,marker=marks[j],s=15,ec=[G,R][j],lw=.8,fc='white',label=f'{k} ({len(z)})')
e.plot([4,1000],[4,1000],'--',color=N,lw=.8)
e.set(xscale='log',yscale='log',xlim=(4,1000),ylim=(4,1000),xlabel='Bootstrap width (ms)',ylabel='Fit range (ms)')
e.legend(loc='upper left',fontsize=7.5,handlelength=1)

for j,(k,z) in enumerate(u.groupby('medium')):
    a.scatter(z.conditional_width_pct,z.scenario_width_pct,marker=marks[j],s=15,ec=cols[j],lw=.72,fc='white',label=f'{k} ({len(z)})')
a.plot([.4,6500],[.4,6500],ls='--',color=N,lw=.86)
a.set(xscale='log',yscale='log',xlim=(.4,6900),ylim=(.4,6900),xlabel='Bootstrap width (%)',ylabel='Fit range (%)')
a.legend(loc='upper left',fontsize=7.7)
keys=['AR1','drift','signed','wide_domain','240s'];b.grid(False)
b.axvline(0,lw=.8,color=N,ls='--')
for i,k in enumerate(keys):
    z=sc[sc.scenario==k].change
    lo,q1,md,q3,hi=np.percentile(z,[10,25,50,75,90])
    b.hlines(i,lo,hi,lw=1,color=C);b.hlines(i,q1,q3,lw=5,color=L)
    b.plot(md,i,'o',color=B,ms=4.7)
    if i<2:note(b,11.5,i-.31,f'{md:.1f}%'.replace('-','−'),B,'right')
b.set(yticks=range(5),yticklabels=['AR(1)','Drift','Signed','Wider','240 s'],xlabel=r'Change from primary $t_{63}$ (%)',ylim=(4.54,-.58),xlim=(-34,13),xticks=[-30,-15,0,10])
save(7)
