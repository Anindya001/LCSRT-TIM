"""Conditional diameter scaling of the two-node radial reference model.
No new measurements and no inference of the sodium film coefficient.
Geometric similarity and unchanged material properties are assumed.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.optimize import brentq
ROOT=Path(__file__).resolve().parent.parent
tau_ref,g_ref,chi=json.loads((ROOT/'data/model_summary.json').read_text())['fem']['two_node']['parameters']
def model(d,h):
    r=d/2.0
    eta=r*h/g_ref
    tau0=tau_ref*r*r
    B=1+(1+chi)/eta
    slow=(B+np.sqrt(B*B-4*chi/eta))/2
    fast=chi/(eta*slow)
    ts,tf=tau0*slow,tau0*fast
    t63=brentq(lambda t:(ts*np.exp(-t/ts)-tf*np.exp(-t/tf))/(ts-tf)-np.exp(-1),ts,4*ts)
    return dict(diameter_mm=d,h_W_m2K=h,eta=eta,tau0_s=tau0,tau_s_s=ts,tau_f_s=tf,t63_s=t63,beta=tf/ts)
def main():
    ref=pd.read_csv(ROOT/'data/submission/diameter_rom.csv')
    table=pd.DataFrame([model(row.diameter_mm,row.h_W_m2K) for row in ref.itertuples()])
    assert np.allclose(table,ref,rtol=1e-9,atol=1e-10)
    for row in table.itertuples():
        r=row.diameter_mm/2
        m=model(2,r*row.h_W_m2K)
        for key in ('tau0_s','tau_s_s','tau_f_s','t63_s'):
            assert np.isclose(getattr(row,key),r*r*m[key],rtol=1e-10)
    out=ROOT/'generated'/'diameter';out.mkdir(parents=True,exist_ok=True)
    table.to_csv(out/'diameter_rom.csv',index=False)
    u=.2478/(tau_ref*.75**2)
    eta=((1+chi)*u-chi)/(u*(u-1))
    h=eta*g_ref/.75
    witness=model(1.5,h)
    assert abs(witness['tau_s_s']-.2478)<1e-10
    limit={}
    for d in [2,1.5]:
        h5=brentq(lambda h:model(d,h)['t63_s']/model(d,h)['tau0_s']-1.05,1000,1e6)
        limit[str(d)]={'h_for_5pct_W_m2K':h5,'eta':model(d,h5)['eta']}
    (out/'conditional_examples.json').write_text(json.dumps({'assume_measured_mean_equals_slow_time_constant':witness,'five_percent_internal_limit':limit},indent=2))
    print('PASS: diameter ROM similarity, reference table and conditional examples')
if __name__=='__main__':main()
