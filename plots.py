"""Numerical figure panels for the current seven-figure standalone manuscript."""
from pathlib import Path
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
rom=read('rom')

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
# Fig. 2(c): dimensionless radial thermal model.
fig,a=plt.subplots(figsize=(3.5,2.4),layout='constrained');a.set_title('(c) Normalised time constants')
z=rom.query('chi==1 and eta>=.1')
for j,(key,label) in enumerate([('slow',r'$\tau_s$'),('fast',r'$\tau_f$'),('t63',r'$t_{63}$')]):
    a.plot(z.eta,z[key],c=cols[j],ls=styles[j],label=label)
a.set(xscale='log',yscale='log',xlabel=r'Conductance ratio $\eta$',ylabel=r'Time relative to $\tau_0$');a.legend()
save('02c')
# Fig. 3: actual sampling grids and water likelihood profiles.
a,b,c=panels(['Local detection thresholds','Water profile likelihoods','Structural response bounds'],2.4)
S=read('submission/record_threshold_summary')
S=S[S.beta.between(.02,.25)]
BETA=[.02,.05,.1,.25]
a.axvspan(.02,1-np.exp(-.05),color='.93',label=r'$\leq5\%$ increment bound')
for j,d in enumerate([5,10]):
    z=S[S.delay_ms==d].sort_values('beta')
    pts=z[z.beta.isin(BETA)]
    a.plot(z.beta,z.median_K,color=cols[j],ls=styles[j],label=f'{d} ms (median'+(', range)' if d==5 else ')'))
    a.scatter(pts.beta,pts.median_K,color=cols[j],s=9)
    if d==5:a.errorbar(pts.beta,pts.median_K,yerr=[pts.median_K-pts.min_K,pts.max_K-pts.median_K],fmt='none',ecolor=cols[j],capsize=2,lw=.8)
a.set(xscale='log',yscale='log',xlim=(.02,.25),ylim=(.5,32),xlabel=r'Time-constant ratio $\beta$',ylabel='Cut-off amplitude (K)')
a.set_xticks(BETA,['0.02','0.05','0.1','0.25'])
a.set_yticks([.5,1,2,4,8,16,32],['0.5','1','2','4','8','16','32'])
a.xaxis.set_minor_locator(NullLocator());a.yaxis.set_minor_locator(NullLocator());a.legend(fontsize=6.8)
p=read('water_profiles')
for j,(record,label) in enumerate([('WATER-172','45 rpm'),('WATER-185','300 rpm'),('WATER-197','0 rpm')]):
    z=p[(p.run_id==record)&(p['cov']=='iid')].sort_values('slow_s')
    b.plot(z.slow_s,z.diagnostic_lr,color=cols[j],ls=styles[j],label=label)
ref(b,3.84146);note(b,26,4.3,'3.84',N,'right')
b.set(xscale='log',xlim=(.24,40),ylim=(0,20),xlabel='Assumed slow time constant (s)',ylabel='Profile LR statistic')
b.set_xticks([.3,1,3,10,30],['0.3','1','3','10','30']);b.xaxis.set_minor_locator(NullLocator());b.legend(fontsize=7)
from validation.structural_bounds import crossing
beta=np.geomspace(.01,1,101)
for j,m in enumerate((1,2,3)):
    c.plot(beta,[100*(crossing(q,m)-1) for q in beta],color=cols[j],ls=styles[j],label=f'm={m}')
c.axhline(5,color=N,ls=':',lw=.8)
c.set(xscale='log',yscale='log',xlim=(.01,1),ylim=(1,400),
      xlabel=r'Maximum hidden/known ratio $\bar\beta
# Fig. 4: air. Both independent plunge directions are shown.
a,b,c=panels(['Air at 250 °C','External-response comparison','Signed relative differences'],2.4)
raw=read('air_250')
for j,label in enumerate(['LCSR','Plunge','Reverse plunge']):
    z=raw[raw.protocol==label]
    a.plot(z.t_s,z.normalised,c=cols[j],ls=styles[j],label=label)
q=1-np.exp(-1)
ref(a,q);note(a,146,.69,'63.2%',N)
a.set(xlabel='Time (s)',ylabel='Normalised change',xlim=(-4,248),ylim=(-.045,1.08));a.legend(loc='lower right',fontsize=7.8)
reverse=read('air_crossings').query("protocol=='Reverse plunge' and campaign=='Base workbook'").groupby('T').crossing_s.median().reindex(x).to_numpy()
for vals,col,ls,label in [(air.plunge_median,G,'--','Forward plunge'),(reverse,N,':','Reverse plunge'),(air.one,R,'--','One mode'),(air.exact,B,'-','Two modes')]:
    b.plot(x,vals,marker='s',ms=3,color=col,ls=ls,label=label)
for key,col,label in [('one',R,'One'),('exact',B,'Two')]:
    for reference,ls,direction in [(air.plunge_median,'-','F'),(reverse,'--','R')]:
        c.plot(x,100*(air[key]/reference-1),marker='s',ms=3,color=col,ls=ls,label=f'{label} / {direction}')
b.set(ylabel='Median time (s)',ylim=(0,90),yticks=[0,20,40,60,80])
ref(c);c.set(ylabel='Signed difference (%)',ylim=(-60,100))
for ax in (b,c):
    ticktemp(ax,x[::2]);ax.set_xlim(126,574);ax.legend(loc='upper right',fontsize=7.2,handlelength=1.4,ncol=2)
save(4)

# Fig. 5: water cooling trend and experimental two-node consistency test.
from validation.water_rom import analyse, trend
a,b=panels(['Effective cooling time constants','Consistency of fitted thermal poles'],2.45)
water,selected,p,t0,k,chi=analyse()
n=water.rpm.to_numpy()
y=water['median'].to_numpy()
a.errorbar(n,1000*y,yerr=1000*np.array([y-water['min'],water['max']-y]),
           fmt='s',color=C,capsize=2,lw=.8,label='Median, observed range')
nn=np.linspace(0,1000,300)
a.plot(nn,1000*trend(p,nn),color=B,label='Empirical fit')
a.set(xlabel='Stirring speed (rpm)',ylabel='Effective cooling constant (ms)')
a.legend()
P=selected.fast*selected.slow; S=selected.fast+selected.slow
b.plot(P,S,'s',color=C,label='Resolved pole pairs')
for _,z in selected.iterrows():
    b.annotate(f'{z.rpm:g} rpm',(z.fast*z.slow,z.fast+z.slow),
               xytext=(3,4),textcoords='offset points',fontsize=7)
pp=np.linspace(.05,.21,100)
b.plot(pp,t0+k*pp,color=B,label='ROM invariant fit')
b.set(xlabel=r'Pole product (s$^2$)',ylabel='Pole sum (s)',xlim=(.05,.21))
b.legend()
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
    ax.axhspan(239.4,246.09,color='#E3F1EB',zorder=0)
    for j,(k,z) in enumerate(na.groupby('T')):
        z=z[z.v<7] if ax==b else z[z.v==7]
        ix=np.arange(len(z))+(j-.5)*.29 if ax==b else [j]
        ax.vlines(ix,z.scenario_lo_s*1000,z.scenario_hi_s*1000,color=cols[j],alpha=.28,lw=5)
        ax.vlines(ix,z.ci_lo_s*1000,z.ci_hi_s*1000,color=cols[j],lw=1)
        for yy in (z.ci_lo_s,z.ci_hi_s):ax.plot(ix,yy*1000,'_',color=cols[j],ms=5)
        points(ax,ix,z.tau_s*1000,j,f'{k:.0f} °C',mec='white',mew=.3,ms=4.7)
    ax.set_ylabel('Effective cooling time (ms)')
b.set(xticks=range(5),xticklabels=[0,3,4,5,6],xlabel='Nominal velocity (m/s)',ylim=(216,284),xlim=(-.55,4.57))
b.legend(ncol=2,loc='upper center',handlelength=.9)
c.set(xticks=[0,1],xticklabels=['250','350'],xlabel='Temperature (°C)',ylim=(90,405),xlim=(-.58,1.58))
save(6)
e,a,b=panels(['Cooling time constant','Reconstructed response time','Air fit sensitivity'],2.35,[1,1,.97])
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
,ylabel='Upper response increment (%)')
c.set_xticks([.01,.05,.1,.5,1],['0.01','0.05','0.1','0.5','1'])
c.set_yticks([1,5,10,50,100,400],['1','5','10','50','100','400'])
c.xaxis.set_minor_locator(NullLocator());c.yaxis.set_minor_locator(NullLocator());c.legend(fontsize=7)
save(3)
# Fig. 4: air. Both independent plunge directions are shown.
a,b,c=panels(['Air at 250 °C','External-response comparison','Signed relative differences'],2.4)
raw=read('air_250')
for j,label in enumerate(['LCSR','Plunge','Reverse plunge']):
    z=raw[raw.protocol==label]
    a.plot(z.t_s,z.normalised,c=cols[j],ls=styles[j],label=label)
q=1-np.exp(-1)
ref(a,q);note(a,146,.69,'63.2%',N)
a.set(xlabel='Time (s)',ylabel='Normalised change',xlim=(-4,248),ylim=(-.045,1.08));a.legend(loc='lower right',fontsize=7.8)
reverse=read('air_crossings').query("protocol=='Reverse plunge' and campaign=='Base workbook'").groupby('T').crossing_s.median().reindex(x).to_numpy()
for vals,col,ls,label in [(air.plunge_median,G,'--','Forward plunge'),(reverse,N,':','Reverse plunge'),(air.one,R,'--','One mode'),(air.exact,B,'-','Two modes')]:
    b.plot(x,vals,marker='s',ms=3,color=col,ls=ls,label=label)
for key,col,label in [('one',R,'One'),('exact',B,'Two')]:
    for reference,ls,direction in [(air.plunge_median,'-','F'),(reverse,'--','R')]:
        c.plot(x,100*(air[key]/reference-1),marker='s',ms=3,color=col,ls=ls,label=f'{label} / {direction}')
b.set(ylabel='Median time (s)',ylim=(0,90),yticks=[0,20,40,60,80])
ref(c);c.set(ylabel='Signed difference (%)',ylim=(-60,100))
for ax in (b,c):
    ticktemp(ax,x[::2]);ax.set_xlim(126,574);ax.legend(loc='upper right',fontsize=7.2,handlelength=1.4,ncol=2)
save(4)

# Fig. 5: water cooling trend and experimental two-node consistency test.
from validation.water_rom import analyse, trend
a,b=panels(['Effective cooling time constants','Consistency of fitted thermal poles'],2.45)
water,selected,p,t0,k,chi=analyse()
n=water.rpm.to_numpy()
y=water['median'].to_numpy()
a.errorbar(n,1000*y,yerr=1000*np.array([y-water['min'],water['max']-y]),
           fmt='s',color=C,capsize=2,lw=.8,label='Median, observed range')
nn=np.linspace(0,1000,300)
a.plot(nn,1000*trend(p,nn),color=B,label='Empirical fit')
a.set(xlabel='Stirring speed (rpm)',ylabel='Effective cooling constant (ms)')
a.legend()
P=selected.fast*selected.slow; S=selected.fast+selected.slow
b.plot(P,S,'s',color=C,label='Resolved pole pairs')
for _,z in selected.iterrows():
    b.annotate(f'{z.rpm:g} rpm',(z.fast*z.slow,z.fast+z.slow),
               xytext=(3,4),textcoords='offset points',fontsize=7)
pp=np.linspace(.05,.21,100)
b.plot(pp,t0+k*pp,color=B,label='ROM invariant fit')
b.set(xlabel=r'Pole product (s$^2$)',ylabel='Pole sum (s)',xlim=(.05,.21))
b.legend()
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
    ax.axhspan(239.4,246.09,color='#E3F1EB',zorder=0)
    for j,(k,z) in enumerate(na.groupby('T')):
        z=z[z.v<7] if ax==b else z[z.v==7]
        ix=np.arange(len(z))+(j-.5)*.29 if ax==b else [j]
        ax.vlines(ix,z.scenario_lo_s*1000,z.scenario_hi_s*1000,color=cols[j],alpha=.28,lw=5)
        ax.vlines(ix,z.ci_lo_s*1000,z.ci_hi_s*1000,color=cols[j],lw=1)
        for yy in (z.ci_lo_s,z.ci_hi_s):ax.plot(ix,yy*1000,'_',color=cols[j],ms=5)
        points(ax,ix,z.tau_s*1000,j,f'{k:.0f} °C',mec='white',mew=.3,ms=4.7)
    ax.set_ylabel('Effective cooling time (ms)')
b.set(xticks=range(5),xticklabels=[0,3,4,5,6],xlabel='Nominal velocity (m/s)',ylim=(216,284),xlim=(-.55,4.57))
b.legend(ncol=2,loc='upper center',handlelength=.9)
c.set(xticks=[0,1],xticklabels=['250','350'],xlabel='Temperature (°C)',ylim=(90,405),xlim=(-.58,1.58))
save(6)
e,a,b=panels(['Cooling time constant','Reconstructed response time','Air fit sensitivity'],2.35,[1,1,.97])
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
