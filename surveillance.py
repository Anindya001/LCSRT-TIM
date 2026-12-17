"""Repeatability of LCSR estimates and the smallest change that a repeated test can detect.

Uses only the archived fits: 88 air records on one 2-mm probe in three campaigns and the
25 water records with 60-s heating. All calculations are on natural logarithms, so SDs and
limits are relative. Writes data/surveillance_*.csv. Run: python surveillance.py
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import f as fdist, nct, t as student

D = Path(__file__).resolve().parent/'data'
FIRST = 'Base workbook'                       # label of the initial campaign in the archive

def pooled(values, groups):
    g = values.groupby(groups)
    df = len(values) - g.ngroups
    return np.sqrt(sum(((x - x.mean())**2).sum() for _, x in g)/df), df

def limits(sd, df, alpha=.05, power=.90):
    """One-sided alarm limit and the increase detected with the given power (both relative)."""
    c = student.ppf(1 - alpha, df)
    d = brentq(lambda u: 1 - nct.cdf(c, df, u) - power, 0, 30)
    return np.expm1(c*sd), np.expm1(d*sd)

def analyse():
    r = pd.read_csv(D/'reconstruction.csv'); a = r[r.medium == 'Air'].copy()
    a['eff'], a['t'] = np.log(a.tau1), np.log(a.t63); key = a.campaign + '|' + a['T'].astype(str)
    sw, dfw = pooled(a.eff, key); st, _ = pooled(a.t, key)
    f = pd.read_csv(D/'fits.csv'); w = f[(f.medium == 'Water') & (f.H == 60)].copy(); w['eff'] = np.log(w.tau_s)
    sa, dfa = pooled(w.eff, w.rpm)
    # campaign-to-campaign differences at the six setpoints tested twice
    g = a.groupby(['T', 'campaign']).eff.agg(['mean', 'count']).unstack()
    rows = []
    for T, q in g.iterrows():
        later = [c for c in ('30Aug', '10Sep') if q[('count', c)] > 0]
        for c in later: rows.append((T, c, q[('mean', c)] - q[('mean', FIRST)], 1/q[('count', c)] + 1/q[('count', FIRST)]))
    d = pd.DataFrame(rows, columns=['T', 'campaign', 'log_change', 'inv_n']); ms = np.mean(d.log_change**2); inv = d.inv_n.mean()
    F = ms/(sw**2*inv); p = fdist.sf(F, len(d), dfw); sb = np.sqrt(max(0, (ms - sw**2*inv)/2))
    def across(n0):                          # new single test against a mean of n0 from another campaign
        v1, v2 = ms, sw**2*(1 + 1/n0 - inv); V = v1 + v2
        return np.sqrt(V), V**2/(v1**2/len(d) + v2**2/dfw)     # Satterthwaite degrees of freedom
    out = []
    for lab, s, df in [('Air, within a campaign', sw*np.sqrt(4/3), dfw), ('Air, between campaigns', *across(3)), ('Water, within a series', sa*np.sqrt(4/3), dfa)]:
        al, mdc = limits(s, df); out.append((lab, s, df, 100*al, 100*mdc))
    table = pd.DataFrame(out, columns=['comparison', 'sd_log_single_vs_mean3', 'df', 'alarm_limit_pct', 'detected_90pct_power_pct'])
    # every later air test against the initial-campaign mean at the same setpoint
    base = a[a.campaign == FIRST].groupby('T').eff.agg(['mean', 'count']); L = a[a.campaign != FIRST].copy()
    n0 = L['T'].map(base['count']); L['change'] = L.eff - L['T'].map(base['mean'])
    L['within_limit'] = [np.log1p(limits(sw*np.sqrt(1 + 1/n), dfw)[0]) for n in n0]; L['between_limit'] = [np.log1p(limits(*across(n))[0]) for n in n0]
    # water: increase over the 600-rpm reference when stirring is reduced
    ref = w[w.rpm == 600].eff; wl = limits(sa*np.sqrt(1 + 1/len(ref)), dfa)[0]; W = w[w.rpm < 600].copy(); W['change'] = W.eff - ref.mean(); W['alarm'] = W.change > np.log1p(wl)
    sds = a.assign(k=key).groupby('k')[['eff', 't']].std()
    s = dict(sd_eff=sw, sd_t63=st, df=dfw, ratio=st/sw, groups_t63_larger=int((sds.t > sds.eff).sum()), groups=len(sds), sd_between=sb, F=F, p=p,
             sd_water=sa, df_water=dfa, later=len(L), alarms_within=int((L.change > L.within_limit).sum()), alarms_between=int((L.change > L.between_limit).sum()), water_limit=100*wl)
    return s, table, sds.reset_index(), L[['run_id', 'T', 'campaign', 'change', 'within_limit', 'between_limit']], W[['run_id', 'rpm', 'change', 'alarm']], d

def ratio_interval(n=4000, seed=1):
    """Bootstrap interval for the ratio of the two pooled SDs, resampling campaign-setpoint groups."""
    r = pd.read_csv(D/'reconstruction.csv'); a = r[r.medium == 'Air']; k = a.campaign + '|' + a['T'].astype(str); S = []
    for _, x in a.groupby(k): e, t = np.log(x.tau1), np.log(x.t63); S.append((((t - t.mean())**2).sum(), ((e - e.mean())**2).sum()))
    S = np.array(S); i = np.random.default_rng(seed).integers(0, len(S), (n, len(S)))
    return np.percentile(np.sqrt(S[i, 0].sum(1)/S[i, 1].sum(1)), [2.5, 97.5])

if __name__ == '__main__':
    s, table, sds, later, water, diff = analyse(); s['ratio_lo'], s['ratio_hi'] = ratio_interval()
    pd.Series(s, name='value').to_csv(D/'surveillance_summary.csv', index_label='quantity'); table.to_csv(D/'surveillance_limits.csv', index=False)
    print(pd.Series(s).to_string()); print(table.round(4).to_string(index=False)); print(water.groupby('rpm').alarm.agg(['sum', 'count']).T.to_string())
