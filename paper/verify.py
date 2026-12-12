"""Reconcile headline R18 claims with regenerated tables; fail on material mismatch."""
from pathlib import Path
import hashlib, lzma, json
import numpy as np
import pandas as pd
R=Path(__file__).resolve().parents[1]
A=R/"analysis_r8"/"results"; B=R/"analysis_r9"/"results"
out=R/"paper"/"output";out.mkdir(exist_ok=True)
checks=[]
def check(name,actual,expected,tol=0):
    actual=float(actual);expected=float(expected)
    checks.append(dict(check=name,actual=actual,expected=expected,tolerance=tol,passed=bool(np.isfinite(actual) and abs(actual-expected)<=tol)))
def table(p,n):
    f=p/(n+".csv")
    return pd.read_csv(f if f.exists() else f.with_suffix(".csv.xz"))
raw=R/"data"/"samples.csv.xz"
check("curated sample digest",hashlib.sha256(lzma.decompress(raw.read_bytes())).hexdigest()=="de2faf0ef9511542b23cd5d3891c4ddcb4cb9d6925762842c8d63f8e2eac4b9e",1)
D=pd.read_csv(raw); check("samples",len(D),151327);check("nonempty records",D.run_id.nunique(),201)
F=table(B,"reconstruction");check("LCSR fits",len(F),131);check("external records",len(table(B,"plunge")),70);check("alternative fits",len(table(B,"scenarios")),753)
for name,n,primary,boot,stable in [("Air",88,88,88,87),("Water",31,17,16,4),("Sodium",12,0,0,0)]:
    z=F[F.medium==name]
    for key,v in [("records",n),("identified",primary),("reportable",boot),("all_scenarios_identified",stable)]:
        check(name+" "+key,len(z) if key=="records" else z[key].sum(),v)
Q=table(B,"air_comparison")
check("air one-mode group RMS s",np.sqrt(np.mean((Q.one-Q.plunge_median)**2)),17.70,.015)
check("air two-mode group RMS s",np.sqrt(np.mean((Q.exact-Q.plunge_median)**2)),13.06,.015)
check("air two-mode mean absolute relative %",100*np.mean(abs(Q.exact-Q.plunge_median)/Q.plunge_median),28.6,.1)
Q3=table(B,"model_order_3")
check("air third-mode diagnostic AICc",((Q3.medium=="Air") & (Q3.delta_aicc_3_vs_2>10)).sum(),87)
z=table(A,"fits");w=z[(z.medium=="Water")&(z.H==60)];s=z[(z.medium=="Sodium")&(z.v<=6)]
check("static water median ms",1000*w[w.rpm==0].tau_s.median(),702.6,.1)
check("600 rpm water median ms",1000*w[w.rpm==600].tau_s.median(),283.2,.1)
check("sodium ten-condition mean ms",1000*s.tau_s.mean(),247.8,.1)
check("sodium ten-condition SD ms",1000*s.tau_s.std(),6.5,.1)
a=F[F.medium=="Air"];check("air scenario width %",100*np.median((a.scenario_hi-a.scenario_lo)/a.t63),13.5,.15)
check("air bootstrap width %",100*np.median((a.hi-a.lo)/a.t63),3.3,.15)
sm=json.loads((B/"summary.json").read_text())
for key,target in [("additive",27.88),("two_node",46.80)]:
    check(key+" FEM LOO RMS ms",1000*sm["fem"][key]["loo_rmse"],target,.1)
d=table(B,"measurement_requirements")
for n,v in [(8,15.74),(32,4.16),(64,2.70)]:
    row=d[(d.samples_per_slow==n)&(d.beta==.1)&(d.delay_samples==1)&(d.duration_slow==5)]
    check(f"fixed-ratio threshold {n} samples",row.amplitude_over_noise_approx.iloc[0],v,.015)
pd.DataFrame(checks).to_csv(out/"headline_checks.csv",index=False)
print(pd.DataFrame(checks).to_string(index=False))
if not all(x["passed"] for x in checks):
    raise SystemExit("R18 reconciliation failed; inspect headline_checks.csv")
