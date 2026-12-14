"""R21 plots from released observations, fit tables and the two-node thermal model."""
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
a,b,c=panels(['Air at 250 °C','Water after 60 s of heating','Sodium at 350 °C'],2.32,[1.05,1.21,1])
raw=read('air_250')
for j,label in enumerate(['LCSR','Plunge','Reverse plunge']):
    z=raw[raw.protocol==label]
    a.plot(z.t_s,z.normalised,c=cols[j],ls=styles[j],label=label)
q=1-np.exp(-1)
ref(a,q);note(a,146,.69,'63.2%',N)
a.set(xlabel='Time (s)',ylabel='Normalised change',xlim=(-4,248),ylim=(-.045,1.08));a.legend(loc='lower right',fontsize=7.8)
rpm=sorted(w.rpm.unique())
for j,v in enumerate(rpm):
    z=w[w.rpm==v].tau_s.values*1000
    b.scatter(j+np.linspace(-.15,.15,len(z))*(len(z)>1),z,color=B,s=10)
    b.hlines(np.median(z),j-.33,j+.33,color=R,lw=1.8)
b.set(xticks=range(10),xticklabels=[str(int(v)) for v in rpm],xlabel='Impeller speed (rpm)',ylabel='Effective decay (ms)',ylim=(230,835),xlim=(-.6,9.6))
b.tick_params(axis='x',labelsize=7.6,labelrotation=48,pad=1)
b.legend(handles=[Line2D([],[],color=B,marker='o',ls='',label='Record'),Line2D([],[],color=R,lw=1.8,label='Median')],loc='upper right')
tr=read('traces')
for j,i in enumerate(['SODIUM-166','SODIUM-167','SODIUM-169']):
    row=na[na.run_id==i].iloc[0];z=tr[tr.run_id==i]
    baseline=z.fit_C.iloc[0]-row.amplitude_K
    c.scatter(z.t_s,z.y_C-baseline,s=3.6,color=cols[j],marker=marks[j],alpha=.72)
    c.plot(z.t_s,z.fit_C-baseline,color=cols[j],ls=styles[j],label=f'{row.v:.0f} m/s')
c.set(xlabel='Time from first sample (s)',ylabel='Excess over baseline (K)',xlim=(-.03,1.5),ylim=(-.8,10));c.legend()
save(3)
a,b,c=panels(['Recorded crossings','Reconstructed response','Difference from plunge'],2.34,[1.05,1.08,1.03])
for j,k,l in [(2,'plunge_240','Forward plunge'),(3,'reverse_240','Reverse plunge'),(1,'lcsr_240','LCSR')]:
    series(a,x,air[k],j,l)
for j,k,l in [(2,'plunge_median','Forward plunge'),(1,'one','One mode'),(0,'exact','Two modes')]:
    series(b,x,air[k],j,l)
    if j!=2:
        diff=100*(air[k]/air.plunge_median-1)
        points(c,x+(j-.5)*14,diff,j,l,ms=3.5)
        c.vlines(x+(j-.5)*14,0,diff,color=cols[j],lw=1.1)
for ax in (a,b):ax.set(ylabel='Median time (s)',ylim=(0,90),yticks=[0,20,40,60,80])
ref(c);c.set(ylabel='Signed difference (%)',ylim=(-54,48))
for ax in (a,b,c):ticktemp(ax,x[::2]);ax.set_xlim(126,574);ax.legend(loc='upper right',fontsize=7.7,handlelength=1.4)
save(4)
b,c,d=panels(['Two thermal modes','Fast-mode contribution','Delay as conductance falls'],2.36,[1.02,1.03,1.12])
z=rom.query('chi==1 and eta>=.1')
for j,(key,label) in enumerate([('slow',r'Slow $\tau_s$'),('fast',r'Fast $\tau_f$'),('t63',r'External $t_{63}$')]):
    b.plot(z.eta,z[key],c=cols[j],ls=styles[j],label=label)
b.set(yscale='log',ylabel=r'Time relative to $\tau_0$',ylim=(.007,55));b.legend(loc='lower left',fontsize=7.7)
c.plot(z.eta,100*(z.t63/z.slow-1),color=B);c.set(ylabel=r'Excess over $\tau_s$ (%)',ylim=(0,24))
ref(c,5)
c.scatter([40.23418],[2.39189],c=R,s=19,zorder=4)
c.annotate('2.39%',(40.23418,2.39189),xytext=(12,11),arrowprops=dict(arrowstyle='->',color=R,lw=.7),color=R,fontsize=8.6)
note(c,1.25,3.4,'5%',N)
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
a,b=panels(['One visible pole, different external steps','Detection cost of a delayed first sample'],2.25)
t=np.linspace(0,910,600);v=t/240;ref(a,q)
for j,(z,label) in enumerate([(1-np.exp(-v),'No hidden pole'),(1-2*np.exp(-v)+np.exp(-2*v),r'$\beta=0.5$'),(1-(1+v)*np.exp(-v),r'$\beta\to1$')]):
    tau=240*[1,1.5850385019483846,2.14619322062062][j]
    a.plot(t,z,color=cols[j],ls=styles[j],label=label)
    a.vlines(tau,0,q,colors=cols[j],lw=.8,ls=':')
    a.plot(tau,q,marker=marks[j],color=cols[j],ms=4)
    note(a,tau,.088,f'{tau:.0f}',cols[j],'center',bbox=dict(fc='white',pad=.4,ec='none'))
note(a,10,.688,'63.2%',N)
a.set(xlabel='Time after fluid step (ms)',ylabel='Normalised response',xlim=(0,910),ylim=(0,1.04));a.legend(loc='lower right',fontsize=7.8)
for j,(k,z) in enumerate(read('measurement_requirements').query('beta==0.1 and duration_slow==5').groupby('delay_samples')):
    series(b,z.samples_per_slow*4,z.amplitude_over_noise_approx,j,[r'$d=0$',r'$d=\Delta t/2$',r'$d=\Delta t$'][j])
logticks(b,'x',[16,32,64,128,256]);logticks(b,'y',[2,5,10,20,50])
b.set(xlabel='Sampling rate (Hz)',ylabel='Cut-off amplitude / noise SD',ylim=(2,85),xlim=(14,306));b.legend(loc='upper right')
for xx,yy in [(32,15.74),(128,4.16),(256,2.70)]:note(b,xx*1.05,yy*1.48,f'{yy:.2f}',G,'center')
save(8)
a,b=panels(['Junction heating at 25 °C','Residuals of the two heating laws'],2.36)
z=read('historical_excitation');t=np.linspace(.2,1,150);r=m['excitation']
for j,(aa,p,label) in enumerate([(r['a_quadratic'],2,'Quadratic'),(r['a_free'],r['exponent'],'Free exponent')]):
    a.plot(t,aa*t**p,c=cols[j],ls=styles[j],label=label)
    points(b,z.current_A+(j-.5)*.022,z.rise_K-aa*z.current_A**p,j,label,ms=3.6,mfc='none',mew=.7)
a.scatter(z.current_A,z.rise_K,color=C,s=8,label='Published values',zorder=4)
a.set(ylabel='Temperature rise (K)',ylim=(0,55));b.set(ylabel='Observed minus fitted rise (K)',ylim=(-7.5,6.6));ref(b)
for ax in (a,b):
    ax.set(xlabel='Loop current (A)',xticks=np.arange(.2,1.05,.1));ax.legend(loc='upper left',ncol=1 if ax==a else 2)
save('S04')
a,b=panels(['Film coefficient and response time','Error from dropping the fast term'],2.38)
z=read('fem_model_comparison');h=z.h_W_m2K/1000
a.plot(h,z.two_node,c=B,label='Two nodes',lw=1.7)
a.plot(h,z.additive,c=R,label='Additive',ls='--')
a.plot(h,z.t63_s,'o',mfc='white',mec=C,ms=3.7,label='Digitised')
logticks(a,'x',[1,2,5,10,20,60]);a.set(xlabel=r'$h$ (kW m$^{-2}$ K$^{-1}$)',ylabel=r'Crossing $t_{63}$ (s)',ylim=(0,2.29));a.legend()
z=read('response_implications').query('.63<fraction<.64')
b.plot(z.beta,z.two,c=B,label='Exact crossing')
b.plot(z.beta,1-np.log1p(-z.beta),c=R,ls='--',label='Tail approximation')
b.plot(1,2.146193,'o',c=B);note(b,.94,1.67,'Limit 2.146',B,'right')
b.set(ylabel=r'$t_{63}/\tau_s$',xlabel=r'Pole ratio $\beta=\tau_f/\tau_s$',xlim=(0,1.035),ylim=(.85,5.9));b.legend(loc='upper left')
save('S06')
a,b=panels(['Sampling and noise in the synthetic test','Diameter at fixed film coefficient'],2.35)
for j,(k,z) in enumerate(read('sampling_sensitivity').groupby('noise_K')):
    series(a,z.dt_ms,z.sd_ms,j,f'{k:g} K')
a.set(ylabel='SD of fitted decay constant (ms)',xlabel='Sampling interval (ms)',ylim=(0,10));a.legend(title='Noise SD',loc='upper left')
for j,(k,z) in enumerate(read('diameter_sensitivity').groupby('eta_at_2mm')):
    b.plot(z.d_mm,z.t63_ratio,color=cols[j],ls=styles[j],label=rf'$\eta={k:g}$ at 2 mm')
ref(b,1);b.axvline(2,lw=.7,ls=':',color=N)
b.plot(2,1,'o',c=C);b.set(ylabel=r'$t_{63}$ relative to 2 mm',xlabel='Outer diameter (mm)',xlim=(.5,4),ylim=(0,3.75));b.legend()
save('S07')
a,b=panels(['Threshold on the reference sodium grid','Bias when a fast component is omitted'],2.4)
det=read('detection').query("run_id=='SODIUM-160' and cov=='iid'")
for j,(k,z) in enumerate(det.groupby('mode')):
    for yy,ls in [('threshold_K','-'),('threshold_delay1_K','--')]:
        a.plot(z.beta,z[yy],color=cols[j],ls=ls,label=(['Raw','Tone removed'][j]+[', first sample',', cut-off'][ls=='--']))
        a.plot(.1,z.loc[z.beta==.1,yy],marker=marks[j],color=cols[j],ms=3.6)
a.set(xscale='log',yscale='log',xlabel=r'Fast/slow pole ratio $\beta$',ylabel='Required amplitude (K)',ylim=(.35,250))
a.set_xticks([.05,.1,.2,.5,.9],['0.05','0.1','0.2','0.5','0.9']);a.legend(loc='upper left')
for j,(k,z) in enumerate(read('hidden_bias').groupby('beta')):
    b.plot(z.amplitude_K,z.bias_ms,color=cols[j],ls=styles[j],label=rf'$\beta={k:g}$')
    h=z[z.amplitude_K==z.local_threshold_K];b.plot(h.amplitude_K,h.bias_ms,marker=marks[j],c=cols[j])
b.set(xlabel='Fast amplitude at first sample (K)',ylabel='One-mode bias (ms)',xlim=(0,10));b.legend(loc='lower left')
save('S08')
a,b=panels(['Recorded electrical crossings','Reconstructed external candidates'],2.39)
for ax,z,k,t in [(a,read('air_crossings').query("protocol=='LCSR'"),'crossing_s','Recorded crossing (s)'),(b,rec.query("medium=='Air'"),'t63','Two-mode crossing (s)')]:
    for j,group in enumerate(['Base workbook','30Aug','10Sep']):
        data=z[z.campaign==group]
        for i,(tt,q) in enumerate(data.groupby('T')):
            xx=tt+[-8,8,8][j]
            ax.scatter(xx+np.linspace(-4,4,len(q)),q[k],s=12,fc='none',ec=cols[j],marker=marks[j],lw=.7,label=['Base','30 Aug','10 Sep'][j] if i==0 else None)
            ax.hlines(q[k].median(),xx-8,xx+8,lw=1.6,color=cols[j])
    ticktemp(ax,x);ax.set_ylabel(t);ax.legend(loc='upper right',handlelength=.9)
save('S09')
a,b=panels(['Improvement in fit with a third mode','Effect on the external crossing'],2.37)
z=read('model_order_3')
for j,k in enumerate(['Air','Water','Sodium']):
    g=z[z.medium==k]
    for i,h in enumerate([g.delta_aicc_3_vs_2>10,g.boundary_or_degenerate]):
        xx=j+(i-.5)*.33
        a.bar(xx,100*h.mean(),width=.3,color=cols[i],label=([r'$\Delta$AICc > 10','Boundary or degeneracy'][i] if j==0 else None))
        note(a,xx,100*h.mean()+6,f'{h.sum()}/{len(g)}',ha='center')
a.set(xticks=[0,1,2],xticklabels=['Air','Water','Sodium'],ylim=(0,139),yticks=[0,25,50,75,100],ylabel='Share of records (%)');a.legend(loc='upper center',ncol=2)
for j,(y,l) in enumerate([(air.exact,'Two modes'),(read('air_three_mode_comparison').three_candidate_median,'Three modes'),(air.plunge_median,'Plunge')]):
    series(b,x,y,j,l)
b.set(yscale='log',ylabel='Median time (s)',ylim=(13,2350));ticktemp(b,x);b.legend();note(b,315,1300,'1327 s',R)
save('S10')
a,b=panels(['Water records with improved fit','Slow-pole profiles under IID errors'],2.36)
for j,(k,z) in enumerate(read('water_models').groupby('cov')):
    high=z.delta_aicc>10
    for i,n in enumerate([high.sum(),(high&z.upper_hit).sum()]):
        xx=j+(i-.5)*.34
        a.bar(xx,n,width=.3,color=cols[i],label=([r'$\Delta$AICc > 10','Of these, upper edge reached'][i] if j==0 else None))
        note(a,xx,n+1.55,str(n),ha='center')
a.set(xticks=[0,1],xticklabels=['AR(1)','IID'],ylabel='Records out of 31',ylim=(0,40),yticks=[0,5,10,15,20,25,30]);a.legend(loc='upper center')
p=read('water_profiles')
for j,k in enumerate([172,185,197]):
    z=p[(p.run_id==f'WATER-{k}')&(p['cov']=='iid')]
    b.plot(z.slow_s,z.diagnostic_lr,ls=styles[j],color=cols[j],label=f'{k}  ({[45,300,0][j]} rpm)')
ref(b,3.84146)
b.set(xscale='log',xlim=(.24,44),ylim=(-.5,21),xlabel='Assumed slow time constant (s)',ylabel='Profile likelihood-ratio statistic')
b.legend(loc='upper right');note(b,25,5.15,'3.84',N,'right')
save('S11')
a,b,c=panels(['Alias hypothesis','Residual correlation','Baseline sensitivity'],2.35,[1,1,1.05])
ch=read('channel')
for j,(k,z) in enumerate(ch.groupby('T')):
    points(a,z.predicted_Hz,z.peak_Hz,j,f'{k:.0f} °C',ms=4.5,mfc='none')
    points(b,z.lag_before,z.lag_after,j,f'{k:.0f} °C',ms=4.5)
a.plot([13,14.5],[13,14.5],'--',lw=.8,color=N)
a.set(xlabel='Predicted alias (Hz)',ylabel='Peak frequency (Hz)',xlim=(13.1,14.37),ylim=(13.1,14.37));a.legend(loc='upper left')
b.plot([-1,1],[-1,1],'--',lw=.8,color=N);ref(b)
b.set(xlabel='Lag one before tone fit',ylabel='Lag one after tone fit',xlim=(-1,1),ylim=(-1,1.08))
note(b,.51,.97,'7 m/s',C,'right')
z=read('fit_sensitivity').query("kind=='scenario' and run_id=='SODIUM-171'")
for j,(k,g) in enumerate(z.groupby('drift')):
    xx=np.arange(4)+(j-.5)*.3
    for i,(name,vals) in enumerate(g.groupby('mode')):
        c.plot(xx+(i-.5)*.093,vals.tau_s*1000,ls='none',marker=marks[j],c=cols[j],mfc='white' if i else cols[j],ms=3.4,label=(['Constant','Linear'][j] if i==0 else None))
c.set(xticks=range(4),xticklabels=['2.0','2.0*','3.5','3.5*'],xlabel='Window end (s)',ylabel='Effective decay (ms)',ylim=(85,466));c.legend(loc='upper right')
save('S12')
a,b=panels(['Coverage of nominal 95% intervals','Detection with known nuisance parameters'],2.37)
ref(a,95)
for j,(k,z) in enumerate(read('mc_coverage').groupby('case',sort=False)):
    a.errorbar(np.arange(3)+(j-1.5)*.085,z.coverage*100,yerr=z.coverage_se*100,fmt=marks[j],capsize=2,c=cols[j],label=['Na, tone ignored','Na, tone fitted','Na, white','Water, white'][j])
a.set(xticks=range(3),xticklabels=[1,5,10],ylim=(88,104),yticks=[90,92,94,96,98,100],xlabel='Block length (samples)',ylabel='Empirical coverage (%)',xlim=(-.35,2.35));a.legend(loc='upper center',ncol=2,fontsize=7.8)
for j,(k,z) in enumerate(read('hidden_power').groupby('beta')):
    b.plot(z.amplitude_K,100*z.score_power,color=cols[j],ls=styles[j],label=rf'$\beta={k:g}$')
ref(b,80);b.set(xlabel='Fast amplitude at first sample (K)',ylabel='Rejection rate (%)',xlim=(0,6),ylim=(0,105));b.legend(loc='lower right')
save('S13')
a,b=panels(['Held-out null simulations','Power with known tone frequency'],2.38)
z=read('mc_fitted_search');ref(a,5)
for j,key in enumerate(['calibrated_reject','bonferroni_reject']):
    vals=z[z.beta==0][key]*100;ix=np.arange(3)+(j-.5)*.32
    a.bar(ix,vals,color=cols[j],width=.30,label=['Simulated threshold','Bonferroni'][j])
    for xx,yy in zip(ix,vals):note(a,xx,yy+.34,f'{yy:.1f}',ha='center')
a.set(xticks=range(3),xticklabels=['White','Known tone','Ignored tone'],ylim=(0,8.6),ylabel='False positives (%)')
a.legend(loc='upper center',ncol=2)
for j,(k,g) in enumerate(z.query("case=='known_tone' and beta>0").groupby('beta')):
    for i,key in enumerate(['calibrated_reject','bonferroni_reject']):
        b.plot(g.relative_amplitude,g[key]*100,c=cols[j],ls=['-','--'][i],marker=marks[j],mfc='white' if i else cols[j],label=rf'$\beta={k:g}$' if i==0 else None)
ref(b,80);b.set(xlabel='Amplitude / local threshold',ylabel='Rejection rate (%)',xticks=[.5,1,1.5],ylim=(0,122),yticks=[0,20,40,60,80,100]);b.legend(ncol=3,loc='upper center',fontsize=7.8)
save('S14')
aa=panels(['Sodium at 250 °C','Sodium at 350 °C'],2.36)
z=read('external_envelopes').query('m==1 and beta==.5').merge(na[['run_id','T','v','tau_s']])
for ax,(k,g) in zip(aa,z.groupby('T')):
    v=np.arange(len(g));ax.axvspan(4.55,5.45,color='#F6F1EE',lw=0)
    for j,key in enumerate(['conditional','scenario']):
        ix=v+(j-.5)*.22
        ax.vlines(ix,g[key+'_lower_s']*1000,g[key+'_upper_s']*1000,color=cols[j],lw=1.6,label=['Bootstrap input','Scenario input'][j])
        for end in ['lower','upper']:ax.plot(ix,g[key+'_'+end+'_s']*1000,'_',c=cols[j],ms=5)
    ax.plot(v,g.tau_s*1000,'o',color=C,label='Effective decay',ms=3.6)
    ax.set(xticks=v,xticklabels=g.v.astype(int),xlabel='Nominal velocity (m/s)',ylabel='Conditional envelope (ms)',ylim=(75,655),xlim=(-.5,5.5))
aa[0].legend(loc='upper left');save('S15')
# Signed fitted changes, not pairwise observed spreads or fluid-step lags.
flow=read('flow_tests')
def row(lo,hi,temp='common',fit='ms'):
    z=flow.query('v_min==@lo and v_max==@hi and temperature==@temp and fit==@fit')
    assert len(z)==1
    return z.iloc[0]
a,b=panels(['Change from 0 to 6 m/s','Sensitivity to velocity range'],2.52,[1.03,1])
for ax in [a,b]:
    ax.axvspan(-25,25,color='#e6f2f1',zorder=-3)
    for k in [-12.5,12.5]:ax.axvline(k,color=G,ls='--',lw=.85)
    ax.axvline(0,lw=.8,color=N)
    ax.set_xlabel('Fitted change in electrical decay (ms)')
def ci(ax,y,r,j,label=None):
    ax.errorbar(r.change_ms,y,xerr=r.hi90-r.change_ms,fmt=marks[j],color=cols[j],capsize=2.6,label=label)
for i,(temp,mode) in enumerate([('250','ms'),('350','ms'),('common','ms'),('common','tone'),('common','drift')]):
    ci(a,4-i,row(0,6,temp,mode),[0,0,0,2,1][i])
a.set(xlim=(-38,38),xticks=[-25,-12.5,0,12.5,25],xticklabels=['−25','−12.5','0','12.5','25'],ylim=(-.6,4.6),yticks=range(5),yticklabels=['With drift','With tone','Common','350 °C','250 °C'])
for i,(lo,hi) in enumerate([(0,5),(0,6),(3,6),(0,7)]):
    for j,mode in enumerate(['ms','drift']):
        ci(b,3-i+.12-j*.24,row(lo,hi,fit=mode),j,['Constant baseline','Linear baseline'][j] if not i else None)
b.set(xlim=(-104,50),ylim=(-.5,4.35),yticks=range(4),yticklabels=['0–7','3–6','0–6','0–5'],ylabel='Velocity range (m/s)',xticks=[-100,-75,-50,-25,0,25,50]);b.legend(loc='upper left')
save('S16')

a,b,c=panels(['Local temperature rise','Junction at 63.2%','Effect of ramp duration'],2.53,[1,1,1.06])
history=read('rom_histories')
line=history[history.eta_end==100]
a.plot(line.t_ms,100*line.fluid,color=N,ls=':',lw=1.15,label='Fluid')
ramp=read('rom_ramp')
q=1-np.exp(-1)
for j,end in enumerate([100,50,5]):
    q1=history[history.eta_end==end]
    col=[G,B,R][j];ls=['-','--','-.'][j]
    for ax in [a,b]:
        ax.plot(q1.t_ms,q1.junction*100,ls=ls,color=col,label=rf'$\eta_1={end}$')
    tt=ramp.loc[ramp.eta_end==end,'tq_ms'].iloc[0]
    b.plot(tt,q*100,marker=['o','s','^'][j],c=col,ms=4,mew=.4,mec='white',zorder=5)
    b.vlines(tt,54,q*100,ls=':',lw=.9,color=col)
a.set(xlim=(0,1000),ylim=(0,105),xlabel='Time (ms)',ylabel='Temperature rise (%)',xticks=[0,250,500,750,1000])
a.legend(loc='lower right',fontsize=7.8,ncol=1,handlelength=1.5)
b.set(xlim=(370,450),ylim=(54,73),xlabel='Time (ms)',ylabel='Junction rise (%)',xticks=[370,390,410,430,450])
ref(b,100*q)
for tx,ty,val,col in [(379,68,'390.24',G),(408,61.5,'393.45',B),(438,57.7,'431.70',R)]:
    b.annotate(val,(float(val),100*q),xytext=(tx,ty),ha='center',color=col,fontsize=8.0,arrowprops=dict(arrowstyle='-',lw=.62,color=col))
ss=read('rom_sensitivity').query('eta_end==50')
for j,(duration,vals) in enumerate(ss.groupby('ramp_tau0')):
    series(c,np.arange(4),vals.added_ms.to_numpy(),j,f'{duration:g} '+r'$\tau_0$')
c.set(xticks=range(4),xticklabels=['0.25','1','2','4'],ylim=(0,10),xlabel=r'Capacity ratio $\chi$',ylabel='Added delay (ms)')
c.legend(loc='upper left',fontsize=7.7)
save('S17')
