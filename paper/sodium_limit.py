"""Sodium internal-limit hypothesis: descriptive velocity analysis and exact ROM bounds."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[1]
O=R/"paper/output";O.mkdir(exist_ok=True)
F=pd.read_csv(R/"analysis_r8/results/fits.csv");F=F[F.medium=="Sodium"].copy()
rows=[]
for temp in [250,350,"Pooled"]:
    for vmax in [5,6,7]:
        g=F[(F.v<=vmax)&((F["T"]==temp) if temp!="Pooled" else True)]
        y=1000*g.tau_s
        cl,ch=1000*g.ci_lo_s.max(),1000*g.ci_hi_s.min()
        sl,sh=1000*g.scenario_lo_s.max(),1000*g.scenario_hi_s.min()
        rows.append(dict(temperature=temp,vmax=vmax,n=len(g),mean_ms=y.mean(),sd_between_conditions_ms=y.std(),span_ms=y.max()-y.min(),span_pct_of_mean=100*(y.max()-y.min())/y.mean(),conditional_intersection_lo_ms=cl,conditional_intersection_hi_ms=ch,conditional_intersection_nonempty=cl<=ch,scenario_intersection_lo_ms=sl,scenario_intersection_hi_ms=sh,scenario_intersection_nonempty=sl<=sh))
pd.DataFrame(rows).to_csv(O/"sodium_velocity_sensitivity.csv",index=False)
def modes(eta,chi):
    a=1+(1+chi)/eta;p=chi/eta;s=(a+np.sqrt(a*a-4*p))/2
    return p/s,s
def crossing(eta,chi):
    f,s=modes(eta,chi)
    return brentq(lambda t:(s*np.exp(-t/s)-f*np.exp(-t/f))/(s-f)-np.exp(-1),0,40*s)
limits=[]
for chi in [.25,1,2,4]:
    for eps in [.05,.1]:
        eta=brentq(lambda e:crossing(e,chi)-1-eps,.001,1e5)
        f,s=modes(eta,chi)
        limits.append(dict(chi=chi,tolerance_fraction=eps,eta_min_exact_crossing=eta,eta_min_mean=(1+chi)/eps,fast_ms_if_tau0_250=250*f,slow_ms_if_tau0_250=250*s,external_ms_if_tau0_250=250*crossing(eta,chi)))
pd.DataFrame(limits).to_csv(O/"internal_limit_thresholds.csv",index=False)
# Explicit asymptote and derivative checks.
for chi in [.25,1,2,4]:
    f,s=modes(1e6,chi)
    assert abs(s-1)<2e-6 and abs(f*1e6/chi-1)<2e-6
    for eta in [1,10,100]:
        f,s=modes(eta,chi)
        assert np.isclose(f+s,1+(1+chi)/eta)
plt.rcParams.update({"font.family":"serif","mathtext.fontset":"stix","font.size":9,"axes.labelsize":9,"axes.titlesize":10,"legend.fontsize":8,"legend.frameon":False,"pdf.fonttype":42,"axes.grid":True,"grid.alpha":.15,"axes.spines.top":False,"axes.spines.right":False})
fig,(x,y)=plt.subplots(1,2,figsize=(7.15,2.8),layout="constrained")
eta=np.geomspace(.1,1000,240)
for c,chi in zip(["#0072B2","#D55E00","#00866B","#80549C"],[.25,1,2,4]):
    x.plot(eta,100*(np.array([crossing(e,chi) for e in eta])-1),color=c,label=fr"$\chi={chi:g}$")
x.axhline(5,c=".4",ls=":");x.axhline(10,c=".4",ls="--")
x.set(xscale="log",yscale="log",xlabel=r"Conductance ratio $\eta=hA/g$",ylabel=r"External crossing excess over $\tau_0$ (%)",title="(a) Conditional internal-limit criterion");x.legend()
for i,(T,g) in enumerate(F.groupby("T")):
    g=g.sort_values("v");dx=.06*(-1 if i==0 else 1);c=["#0072B2","#D55E00"][i];v=g.v.to_numpy()+dx
    y.vlines(v,1000*g.scenario_lo_s,1000*g.scenario_hi_s,color=c,alpha=.22,lw=5)
    y.errorbar(v,1000*g.tau_s,yerr=1000*np.array([g.tau_s-g.ci_lo_s,g.ci_hi_s-g.tau_s]),fmt="o" if i==0 else "s",color=c,ms=3,capsize=2,label=f"{T:g} °C")
y.axvspan(6.75,7.25,color=".8",alpha=.3);y.axhspan(239.399805,246.086080,color="#00866B",alpha=.12,label="Common scenario overlap")
y.set(xlabel="Nominal sodium velocity (m/s)",ylabel="Effective decay (ms)",title="(b) Observations and sensitivity");y.legend(loc="upper left")
for ax in (x,y):
    label=ax.get_title()
    ax.set_title("",loc="center")
    ax.set_title(label,loc="left",fontweight="bold",fontsize=9)
fig.savefig(O/"sodium_internal_limit.pdf");fig.savefig(O/"sodium_internal_limit.png",dpi=450)
print(pd.DataFrame(rows).to_string(index=False));print(pd.DataFrame(limits).to_string(index=False))
