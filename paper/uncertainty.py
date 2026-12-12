"""Separate conditional precision, repeat dispersion and epistemic sensitivity.

No probabilistic weights assigned to scenarios, no RSS of epistemic ranges, no
external sodium crossing promoted to a measurement.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import json
R=Path(__file__).resolve().parents[1]
A=R/"analysis_r8/results"; B=R/"analysis_r9/results"; O=R/"paper/output"
O.mkdir(exist_ok=True)
F=pd.read_csv(A/"fits.csv")
G=pd.read_csv(B/"reconstruction.csv")
# Effective decay: R8 absolute-time window convention.
v=F[["run_id","medium","T","rpm","v","H","tau_s","ci_lo_s","ci_hi_s","scenario_lo_s","scenario_hi_s","tone_tau_s"]].copy()
v["conditional_width_ms"]=1000*(v.ci_hi_s-v.ci_lo_s)
v["scenario_width_ms"]=1000*(v.scenario_hi_s-v.scenario_lo_s)
v["scenario_to_conditional_width"]=v.scenario_width_ms/v.conditional_width_ms.replace(0,np.nan)
v["external_crossing_validated"]=False
v.to_csv(O/"effective_decay_uncertainty.csv",index=False)
# External reconstruction: diagnostic candidates for all; intervals only for screen pass.
u=G[["run_id","medium","T","rpm","v","H","campaign","t63","identified","reportable","all_scenarios_identified","conditional_lo","conditional_hi","scenario_lo","scenario_hi","delta_sd","edge_fraction"]].copy()
u["conditional_width_pct"]=100*(u.conditional_hi-u.conditional_lo)/u.t63
u["scenario_width_pct"]=100*(u.scenario_hi-u.scenario_lo)/u.t63
u["scenario_to_conditional_width"]=u.scenario_width_pct/u.conditional_width_pct.replace(0,np.nan)
u["external_crossing_validated"]=False
u.to_csv(O/"external_candidate_uncertainty.csv",index=False)
# Only repeat records at the same nominal water speed and heating duration.
w=F[F.medium=="Water"]
r=w.groupby(["rpm","H"],dropna=False).tau_s.agg(["count","mean","std","median","min","max"]).reset_index()
r.to_csv(O/"water_repeat_dispersion.csv",index=False)
# No invented sodium SD. Report explicitly missing instead of zero.
s=F[F.medium=="Sodium"][["run_id","T","v"]].copy()
s["condition_repeat_count"]=1;s["repeatability_sd_s"]=np.nan
s.to_csv(O/"sodium_repeatability_not_established.csv",index=False)
print(u.groupby("medium")[["conditional_width_pct","scenario_width_pct"]].median().to_string())
