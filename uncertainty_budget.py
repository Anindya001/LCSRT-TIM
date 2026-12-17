"""Relative standard uncertainties of the effective cooling time constant and, in air, of the
candidate two-mode response time, combined as in the GUM (JCGM 100).

Type A: pooled SD of repeated tests, and the between-campaign SD from setpoints tested twice.
Type B: for each record, the estimates from the alternative fits bound a rectangular distribution
(standard uncertainty = range/sqrt(12)); the median over records is used.
Sodium has one record per condition, so the SD between the ten conditions up to 6 m/s replaces
repeatability and includes any real effect of velocity and temperature. All values are computed on
natural logarithms. Uses only archived fits. Writes data/uncertainty_budget.csv.
"""
import numpy as np
import pandas as pd
import surveillance
from surveillance import D, FIRST, pooled
from validation import mathematics as vm

def type_a(column):
    """Repeatability and between-campaign SD in air (logarithmic), with the F ratio."""
    r = pd.read_csv(D/'reconstruction.csv'); a = r[r.medium == 'Air'].copy(); a['y'] = np.log(a[column])
    sr, df = pooled(a.y, a.campaign + '|' + a['T'].astype(str)); g = a.groupby(['T', 'campaign']).y.agg(['mean', 'count']).unstack()
    d = np.array([(q[('mean', c)] - q[('mean', FIRST)], 1/q[('count', c)] + 1/q[('count', FIRST)])
                  for _, q in g.iterrows() for c in ('30Aug', '10Sep') if q[('count', c)] > 0])
    ms, inv = np.mean(d[:, 0]**2), d[:, 1].mean()
    return sr, np.sqrt(max(0, (ms - sr**2*inv)/2)), df, len(d), ms/(sr**2*inv)

def rectangular(lo, hi): return float(np.median(np.log(hi/lo)/np.sqrt(12)))

def air_alternatives(column):
    r = pd.read_csv(D/'reconstruction.csv'); r = r[r.medium == 'Air'].set_index('run_id')[column]
    s = pd.read_csv(D/'scenarios.csv'); s = s[s.run_id.isin(r.index)]; g = s.groupby('run_id')[column]
    change = {k: 100*np.expm1(np.median(np.log(z.set_index('run_id')[column]/r))) for k, z in s.groupby('scenario')}
    return rectangular(np.minimum(g.min(), r), np.maximum(g.max(), r)), change

def analyse():
    e = pd.read_csv(D/'effective_decay_uncertainty.csv'); w = e[(e.medium == 'Water') & (e.H == 60)]; n = e[(e.medium == 'Sodium') & (e.v <= 6)]
    sw, _ = pooled(np.log(w.tau_s), w.rpm); alt = {}
    rows = []
    for name, col in [('Air, effective constant', 'tau1'), ('Air, candidate response time', 't63')]:
        sr, sb, *_ = type_a(col); um, alt[col] = air_alternatives(col); rows.append((name, sr, sb, um))
    rows += [('Water, effective constant', sw, np.nan, rectangular(w.scenario_lo_s, w.scenario_hi_s)),
             ('Sodium, effective constant', np.log(n.tau_s).std(), np.nan, rectangular(n.scenario_lo_s, n.scenario_hi_s))]
    t = pd.DataFrame(rows, columns=['quantity', 'repeatability', 'between_campaigns', 'fit_model'])
    t['combined'] = np.sqrt((t.iloc[:, 1:4]**2).sum(axis=1)); t['expanded_k2'] = 2*t.combined; t.iloc[:, 1:] *= 100
    noise = {m: 100*float(np.median(np.log(z.ci_hi_s/z.ci_lo_s)/3.92)) for m, z in [('water', w), ('sodium', n)]}
    bounds = {b: (vm.Lam(b, 1) - 1)/np.sqrt(12) for b in (.1, 1)}
    return t, alt, noise, bounds

if __name__ == '__main__':
    t, alt, noise, bounds = analyse(); t.to_csv(D/'uncertainty_budget.csv', index=False, float_format='%.6g')
    print(t.round(2).to_string(index=False)); print({k: {q: round(v, 1) for q, v in z.items()} for k, z in alt.items()}); print('noise within a record (%)', noise); print('rectangular u(t63/tau_s)', bounds)
    print('air t63: s_r, s_L, df, setpoints, F', type_a('t63'))
