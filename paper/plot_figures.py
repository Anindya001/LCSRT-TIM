"""Generate the numerical PDF assets referenced by R18, without a GUI."""
from pathlib import Path
import sys, shutil, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
A=ROOT/"analysis_r8"; B=ROOT/"analysis_r9"; OUT=ROOT/"paper/output/figures"
OUT.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(A))
import run_all as r8
import legacy
sys.path.insert(0,str(B))
import publication_figures as r9p
from estimator import ext
def read(p,n):
    f=p/"results"/(n+".csv")
    return pd.read_csv(f if f.exists() else f.with_suffix(".csv.xz"))
def a(n): return read(A,n)
def b(n): return read(B,n)
blue,orange,green,purple="#0072B2","#D55E00","#00866B","#80549C"
COL=[blue,orange,green,purple]
plt.rcParams.update({"font.family":"serif","font.serif":["STIXGeneral","DejaVu Serif"],"mathtext.fontset":"stix","font.size":9,"axes.labelsize":9.5,"axes.titlesize":9.5,"legend.fontsize":8,"xtick.labelsize":8,"ytick.labelsize":8,"axes.spines.top":False,"axes.spines.right":False,"pdf.fonttype":42,"axes.grid":True,"grid.alpha":.15,"legend.frameon":False,"lines.linewidth":1.45,"savefig.bbox":None,"figure.facecolor":"white","axes.axisbelow":True})
def save(fig,path):
    for ax in fig.axes:
        label=ax.get_title()
        ax.set_title("",loc="center")
        ax.set_title(label,loc="left",fontweight="bold",fontsize=9)
        if ax.get_legend() is not None: ax.get_legend().set_frame_on(False)
    fig.set_size_inches(7.15,2.65)
    fig.tight_layout(pad=.7,w_pad=1.1)
    path=Path(path)
    fig.savefig(path.with_suffix(".pdf"),bbox_inches=None)
    fig.savefig(path.with_suffix(".png"),dpi=450,bbox_inches=None)
    plt.close(fig)
def pair(): return plt.subplots(1,2,figsize=(7.15,2.65))
def title(ax,t,x,y): ax.set(title=t,xlabel=x,ylabel=y)
def line(ax,x,y,label,i=0,ls="-",marker="o"):
    ax.plot(x,y,label=label,color=COL[i%4],ls=ls,marker=marker,ms=3)
def done(fig,name): save(fig,OUT/name)
# Preserve the published analysis conventions; use the same vector style.
r8.save=save
r8.COL=COL
r8.plot_all(OUT,a("air_crossings"),a("air_summary"),a("air_ratios"),a("air_campaigns"),a("fits"),a("fit_sensitivity"),a("water_profiles"),a("water_models"),a("detection"),a("channel"),a("traces"),a("external_envelopes"),a("mc_coverage"),a("hidden_bias"),a("hidden_power"),a("sampling_sensitivity"),a("rom"),a("diameter_sensitivity"),a("water_summary"),a("mc_fitted_search"))
r9p.save=save
r9p.COL=COL
r9p.main()
for n in ["01_excitation","05_model_adequacy","06_uncertainty_implications","07_measurement_requirements","09_model_order"]:
    for suffix in [".pdf",".png"]:
        shutil.copyfile(B/"figures"/(n+suffix),OUT/("r9-"+n+suffix))
# Main Fig. 3: representative recorded transients; no artificial curves.
R,S=r8.read_data(ROOT/"data")
air=a("air_crossings"); F=a("fits"); T=a("traces")
fig,axs=plt.subplots(1,3,figsize=(7.15,2.65))
x,y,z=axs
for i,(name,g) in enumerate(air[(air["T"]==250)&(air.campaign=="Base workbook")&air.crossing_s.notna()].groupby("protocol")):
    row=g.loc[(g.crossing_s-g.crossing_s.median()).abs().idxmin()]
    d=S[S.run_id==row.run_id]; tt=d.time_s.to_numpy();tt=tt-tt[0]; k=tt<=240
    x.plot(tt[k],(d.temperature_C.to_numpy()[k]-row.initial_C)/(row.terminal_C-row.initial_C),color=COL[i],label=name)
x.axhline(1-np.exp(-1),c=".5",ls=":",lw=.8);x.legend(fontsize=7)
title(x,"(a) Air, 250 °C","Time (s)","Normalised change")
w=F[(F.medium=="Water")&(F.H==60)]
y.scatter(w.rpm,w.tau_s*1000,s=13,c=blue,label="Record")
g=w.groupby("rpm").tau_s.median();y.plot(g.index,1000*g,color=orange,marker="o",ms=3,label="Median")
y.set_xscale("symlog",linthresh=45); y.set_xticks([0,45,90,180,400,1000],["0","45","90","180","400","1000"]);y.tick_params(axis="x",labelsize=7)
title(y,"(b) Stirred water","Impeller speed (rpm)","Decay constant (ms)");y.legend(fontsize=7)
for i,row in enumerate(F[(F.medium=="Sodium")&(F["T"]==350)&F.v.isin([0,3,5])].itertuples()):
    g=T[T.run_id==row.run_id].copy();tt=g.t_s.to_numpy();tt=tt-tt[0];k=tt<=1.5
    baseline=np.mean(g.fit_C.to_numpy()-row.amplitude_K*np.exp(-tt/row.tau_s))
    z.plot(1000*tt[k],g.y_C.to_numpy()[k]-baseline,".",color=COL[i],ms=2,label=f"{row.v:g} m/s")
    z.plot(1000*tt[k],g.fit_C.to_numpy()[k]-baseline,c=COL[i],lw=1.2)
title(z,"(c) Sodium, 350 °C","Time (ms)","Excess over baseline (K)");z.legend(fontsize=7)
done(fig,"r13-03_measured_transients")
# Main Fig. 4: only published numbers in the historical panel.
D=b("air_comparison");fig,(x,y)=pair()
line(x,D["T"],D.plunge_s,"Published plunge",0);line(x,D["T"],D.lcsr_published_s,"Published LCSR",1,"--","s")
title(x,"(a) Earlier study","Setpoint temperature (°C)","Response time (s)");x.legend()
for i,(col,lab,ls,m) in enumerate([("plunge_median","Plunge median","-","o"),("one","One-mode decay",":","v"),("exact","Two-mode crossing","--","s")]):line(y,D["T"],D[col],lab,i,ls,m)
title(y,"(b) Full-record group medians","Setpoint temperature (°C)","Time (s)");y.legend()
for ax in (x,y): ax.set_xticks(D["T"])
done(fig,"r13-02_air_indicon")
# Main Fig. 5: historical digitisation + analytical dimensionless model.
D=b("fem_model_comparison");fig,(x,y)=pair()
x.plot(D.h_W_m2K,D.additive,"--",c=orange,label="Additive fit")
x.plot(D.h_W_m2K,D.two_node,c=blue,label="Two-node fit")
x.plot(D.h_W_m2K,D.t63_s,"ko",ms=3.5,label="Digitised COMSOL")
x.set_xscale("log");title(x,"(a) Historical COMSOL comparison",r"Film coefficient $h$ (W m$^{-2}$ K$^{-1}$)","Response time (s)");x.legend()
eta=np.geomspace(.01,100,200);f,s=np.array([r8.rom(v,1) for v in eta]).T
y.plot(eta,s,c=blue,label=r"Slow $\tau_s$");y.plot(eta,f,"--",c=orange,label=r"Fast $\tau_f$");y.plot(eta,ext(f,s),":",c=green,label=r"External $t_{63}$")
y.set(xscale="log",yscale="log");title(y,r"(b) Coupled modes ($\chi=1$)",r"Conductance ratio $\eta=hA/g$",r"Time / $\tau_0$");y.legend();done(fig,"heat_transfer")
# Main Fig. 7: conditional intervals and scenario ranges, never pooled.
F=b("reconstruction");fig,(x,y)=pair()
z=F[(F.medium=="Air")&(F.campaign=="Base workbook")].sort_values(["T","run_id"]);i=np.arange(len(z))
x.vlines(i,z.scenario_lo,z.scenario_hi,color=orange,alpha=.55,lw=2,label="Model-scenario range")
x.vlines(i,z.conditional_lo,z.conditional_hi,color=blue,lw=2,label="95% conditional interval")
x.scatter(i,z.t63,s=10,c="k",label=r"Two-mode $t_{63}$")
temps=z["T"].to_numpy();u=np.unique(temps);x.set_xticks([i[temps==t].mean() for t in u],[str(int(t)) for t in u])
title(x,"(a) Air reconstruction uncertainty","Setpoint (°C), records ordered","Response time (s)");x.legend()
for j,(m,g) in enumerate(F[F.reportable].groupby("medium")):
    y.scatter(100*(g.hi-g.lo)/g.t63,100*(g.scenario_hi-g.scenario_lo)/g.t63,s=14,c=COL[j],alpha=.75,label=m)
y.set(xscale="log",yscale="log");y.plot([.3,5000],[.3,5000],":",c=".45",label="Equal width")
title(y,"(b) Model sensitivity vs precision","Bootstrap width (%)","Scenario width (%)");y.legend();done(fig,"r9-10_response_uncertainty")
# Main Fig. 8: fixed-ratio local threshold, distinct from the 53-ratio search.
fig,(x,y)=pair();t=np.linspace(0,4,400);q=1-np.exp(-1)
for i,beta in enumerate([0,.5,1]):
    v=1-np.exp(-t) if beta==0 else (1-(1+t)*np.exp(-t) if beta==1 else 1-(np.exp(-t)-beta*np.exp(-t/beta))/(1-beta))
    x.plot(t,v,c=COL[i],ls=["-","--","-."][i],label=fr"$\beta={beta:g}$");x.vlines(float(ext(beta,1)),0,q,color=COL[i],linestyles=":",lw=.8)
x.axhline(q,c=".5",ls=":",lw=.8);x.legend(loc="lower right");title(x,"(a) Identical visible decay pole",r"Time / visible pole $t/\tau_s$","Normalised external response")
d=b("measurement_requirements");d=d[(d.beta==.1)&(d.duration_slow==5)]
for i,(delay,g) in enumerate(d.groupby("delay_samples")):line(y,g.samples_per_slow,g.amplitude_over_noise_approx,f"{delay:g} sample(s)",i)
y.set(xscale="log",yscale="log");y.set_xticks([4,8,16,32,64],["4","8","16","32","64"])
from matplotlib.ticker import NullFormatter
y.xaxis.set_minor_formatter(NullFormatter());y.yaxis.set_minor_formatter(NullFormatter());y.set_yticks([2,5,10,20,50],["2","5","10","20","50"])
title(y,r"(b) Fast-mode detection ($\beta=0.1$)","Samples per slow constant","Cut-off amplitude / noise SD");y.legend(title="Cut-off delay");done(fig,"bounds_acquisition")
# Supplement S6: published FEM values and exact crossing, not unpublished poles.
D=b("historical_fem_air");fig,(x,y)=pair()
line(x,D["T"],D.fem_s,"Published FEM",0);line(x,D["T"],D.experimental_s,"Published LCSR",1,"--","s")
title(x,"(a) Earlier study","Setpoint (°C)","Response time (s)");x.legend()
beta=np.linspace(0,.99,300);y.plot(beta,ext(beta,1),c=blue,label="Exact");y.plot(beta,1-np.log1p(-beta),"--",c=orange,label="Tail approximation")
title(y,"(b) Reconstruction formula",r"Pole ratio $\beta=\tau_f/\tau_s$",r"$t_{63}/\tau_s$");y.legend();done(fig,"r13-08_fem_indicon")
print("Generated",len(list(OUT.glob("*.pdf"))),"numerical PDFs")

# Export only the 17 numerical figures used in the R18 manuscript pair.
# Historical plotting stems are internal and are not part of the public artifact.
import csv
mapping = [["3","r13-03_measured_transients","fig03","Representative transients and water dependence"],["4","r13-02_air_indicon","fig04","Historical and present air group comparison"],["5","heat_transfer","fig05","Historical COMSOL sweep and coupled thermal modes"],["6","../sodium_internal_limit","fig06","High-conductance criterion and sodium observations"],["7","r9-10_response_uncertainty","fig07","Conditional precision and model sensitivity"],["8","bounds_acquisition","fig08","Hidden-pole bound and acquisition design"],["S4","r9-01_excitation","figS04","Heating feasibility and empirical law"],["S6","r13-08_fem_indicon","figS06","Historical FEM air comparison and exact crossing"],["S7","09_sampling_diameter","figS07","Sampling and diameter sensitivity"],["S8","07_detect_bias","figS08","Detection threshold and omitted-mode bias"],["S9","02_air_campaigns","figS09","Air campaign variation"],["S10","r9-09_model_order","figS10","Three-mode diagnostic"],["S11","04_water_models","figS11","Water likelihood and model comparison"],["S12","06_channel","figS12","Sodium channel and residual diagnostics"],["S13","08_monte_carlo","figS13","Conditional Monte Carlo coverage and power"],["S14","13_fitted_search","figS14","Fitted-null candidate search"],["S15","12_external_envelopes","figS15","Conditional structural envelopes"]]
for number, stem, asset, description in mapping:
    for suffix in (".pdf", ".png"):
        source=OUT/(stem+suffix)
        target=OUT/(asset+suffix)
        if not source.is_file(): raise FileNotFoundError(source)
        source.replace(target)
keep={asset+suffix for _,_,asset,_ in mapping for suffix in (".pdf",".png")}
for f in OUT.iterdir():
    if f.is_file() and f.suffix in (".pdf",".png") and f.name not in keep:
        f.unlink()
assert len(list(OUT.glob("*.pdf")))==17
assert len(list(OUT.glob("*.png")))==17
with (OUT.parent/"publication_figures.csv").open("w", newline="") as f:
    w=csv.writer(f);w.writerow(["figure","asset","description"])
    w.writerows((number,"figures/"+asset+".pdf",description) for number,_,asset,description in mapping)
print("R18 publication export: 17 vector PDFs and 17 PNG previews")
