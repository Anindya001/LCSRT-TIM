"""Numerical verification of the mathematics in the LCSR response-time manuscript.
Each check prints PASS or stops with an AssertionError. Needs numpy and scipy only.
Run: python validation/mathematics.py
"""
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.linalg import eigh, expm
from scipy.stats import t as student

Q = 1 - np.exp(-1)
rng = np.random.default_rng(20261217)

def F(t, ts, tf):
    """Two-mode external step response (distribution function of ts*E1 + tf*E2)."""
    return 1 - (ts*np.exp(-t/ts) - tf*np.exp(-t/tf))/(ts - tf)

def t63(ts, tf):
    return brentq(lambda t: F(t, ts, tf) - Q, 0, 10*(ts + tf), xtol=1e-13)

def Lam(beta, m):
    """Worst-case multiplier: Q_q(E + beta*Gamma_m), one visible pole of unit time constant."""
    if m == 0 or beta == 0:
        return 1.0
    tau = np.r_[1., np.full(m, beta)]
    A = -np.diag(1/tau) + np.diag(1/tau[1:], -1)
    return brentq(lambda t: (expm(t*A) @ np.ones(m+1))[-1] - np.exp(-1), 0, 10*tau.sum(), xtol=1e-12)

def ok(name, cond, info=''):
    assert cond, name
    print('PASS ', name, info)

def network(ts, tf, t0, Cj=1.):
    r = (ts - t0)*(t0 - tf)/t0
    g, hA = Cj/t0, Cj/r
    return Cj, hA*ts*tf/t0, g, hA, 1 - tf/t0

def main():
    # 1. Step response = distribution function of a sum of exponentials; its mean is the pole sum
    ts, tf = .25, .07
    z = ts*rng.exponential(size=2_000_000) + tf*rng.exponential(size=2_000_000)
    x = np.linspace(.02, 1, 30)
    ok('step response is the distribution function', max(abs(np.mean(z <= a) - F(a, ts, tf)) for a in x) < 2e-3)
    tt = np.linspace(0, 12, 400001)
    ok('integral of the deficit is the pole sum', abs(np.trapezoid(1 - F(tt, ts, tf), tt) - (ts + tf)) < 1e-6)

    # 2. Coalescence limit, tail bound, 5 % condition
    lim = brentq(lambda a: (1 + a)*np.exp(-a) - np.exp(-1), 1, 10)
    ok('coalescence limit', abs(lim - 2.14619) < 5e-6, f'{lim:.5f}')
    b = np.linspace(.001, .999, 999)
    ex = np.array([t63(1, v) for v in b]); tail = 1 - np.log(1 - b)
    ok('tail expression is an upper bound', np.all(tail >= ex - 1e-12))
    ok('response time rises monotonically from tau_s to 2.14619 tau_s', np.all(np.diff(ex) > 0) and ex[0] > 1 and ex[-1] < lim)
    ok('5 % condition', t63(1, 1 - np.exp(-.05)) <= 1.05)

    # 3. Proposition 1 and Corollary 1
    worst = 0
    for _ in range(2000):
        ts = rng.uniform(.05, 60); tf = ts*rng.uniform(.01, .99); t0 = rng.uniform(tf*1.001, ts*.999)
        Cj, Cs, g, hA, a = network(ts, tf, t0)
        assert min(Cj, Cs, g, hA) > 0 and 0 < a < 1
        p = np.sort(np.roots([Cj*Cs, g*(Cj + Cs) + hA*Cj, g*hA]))
        zero = -(g + a*hA)/(a*Cs)
        worst = max(worst, abs(p[0]*tf + 1), abs(p[1]*ts + 1), abs(zero*tf + 1))
    ok('Proposition 1: prescribed poles and exact cancellation, 2000 networks', worst < 1e-6, f'max error {worst:.1e}')
    ok('Corollary 1: compatible range is (1, 2.14619) tau_s', abs(Lam(1, 1) - lim) < 1e-8)

    # 4. Modal amplitude after heating of duration H, against direct integration
    C = np.diag([1., .5]); g, hA = 8., 10.; K = np.array([[g, -g], [-g, g + hA]]); al, H, P = .6, .4, 3.
    bP = np.array([al, 1 - al]); lam, V = eigh(K, C); tau = 1/lam
    A0 = P*V[0]*(V.T @ bP)*tau*(1 - np.exp(-H/tau))
    A = -np.linalg.solve(C, K); xs = np.linalg.solve(K, bP*P); xH = xs - expm(A*H) @ xs
    ok('modal amplitude formula', max(abs((expm(A*t) @ xH)[0] - A0 @ np.exp(-t/tau)) for t in (0, .05, .2, .7)) < 1e-12)

    # 5. Serial chain: constant endpoint cofactor, unit static gain
    for n in (2, 3, 5):
        G = rng.uniform(.5, 5, n); c = rng.uniform(.5, 5, n); K = np.zeros((n, n))
        for i in range(n - 1):
            K[i, i] += G[i]; K[i+1, i+1] += G[i]; K[i, i+1] -= G[i]; K[i+1, i] -= G[i]
        K[-1, -1] += G[-1]; bT = np.zeros(n); bT[-1] = G[-1]
        taus = 1/eigh(K, np.diag(c), eigvals_only=True)
        for s in (.3, 1 + 2j):
            assert abs(np.linalg.solve(s*np.diag(c) + K, bT)[0] - np.prod(1/(1 + s*taus))) < 1e-10
    ok('serial chain: poles alone fix the external response', True, 'n = 2, 3, 5')

    # 6. Detection distance falls with the square of the decay-rate separation
    tk = np.arange(0, 1.25, .005); d = []
    for e in (.04, .02, .01):
        l1, l2 = 4*(1 - e), 4*(1 + e); mu = np.exp(-l1*tk) + np.exp(-l2*tk)
        def dist(l):
            X = np.column_stack([np.ones_like(tk), np.exp(-l*tk)])
            return np.linalg.norm(mu - X @ np.linalg.lstsq(X, mu, rcond=None)[0])
        d.append(minimize_scalar(dist, bounds=(3.5, 4.5), method='bounded', options=dict(xatol=1e-12)).fun)
    ok('squared distance is fourth order', all(abs(np.log2(d[i]/d[i+1]) - 2) < .05 for i in (0, 1)),
       'orders ' + ', '.join(f'{np.log2(d[i]/d[i+1]):.3f}' for i in (0, 1)))

    # 7. Proposition 3
    ok('tolerance ratios', np.allclose([brentq(lambda v: Lam(v, m) - 1.05, 1e-6, 1) for m in (1, 2, 3)],
                                       [.04877, .02469, .01653], atol=6e-6))
    E = rng.exponential(size=(4, 400000)); bad = 0
    for _ in range(300):
        m = rng.integers(1, 4); bb = rng.uniform(.05, 1); h = rng.uniform(0, bb, m)
        bad += not (1 - 8e-3 <= np.quantile(E[0] + h @ E[1:m+1], Q) <= Lam(bb, m)*(1 + 8e-3))
    ok('Proposition 3 bounds hold for random hidden modes', bad == 0, '300 networks')
    ok('known-network example', abs(t63(.25, .025) - .27634) < 5e-6 and abs(Lam(.1, 1)*.25 - .27634) < 5e-6, f'Lambda_1(0.1) = {Lam(.1,1):.5f}')

    # 8. Water invariant and amplitude bound over random non-negative heating
    for _ in range(3000):
        Cj, Cs, g, hA = rng.uniform(.2, 5, 4); C = np.diag([Cj, Cs]); K = np.array([[g, -g], [-g, g + hA]])
        lam, V = eigh(K, C); tau = 1/lam; ts, tf = tau[0], tau[1]; t0 = Cj/g; chi = Cs/Cj; H = rng.uniform(.2, 50)
        assert abs(ts + tf - t0 - (1 + chi)/(chi*t0)*ts*tf) < 1e-9
        rho, be = t0/ts, tf/ts; assert be < rho < 1
        fac = (1 - np.exp(-H/tf))/(1 - np.exp(-H/ts)); Rm = be**2*(1 - rho)/(rho - be)*fac; last = -np.inf
        for al in np.linspace(0, 1, 7):
            w = V[0]*(V.T @ np.array([al, 1 - al]))*tau*(1 - np.exp(-H/tau)); R = w[1]/w[0]
            assert R >= last - 1e-12 and R <= Rm*(1 + 1e-8) + 1e-12; last = R
        assert abs(last/Rm - 1) < 1e-7
    ok('water invariant and amplitude bound', True, '3000 networks; bound attained at alpha = 1')

    # 9. Added resistance or heat capacity never shortens a time constant or the response time
    def chain(G, c):
        n = len(c); K = np.zeros((n, n))
        for i in range(n - 1):
            K[i, i] += G[i]; K[i+1, i+1] += G[i]; K[i, i+1] -= G[i]; K[i+1, i] -= G[i]
        K[-1, -1] += G[-1]; tau = np.sort(1/eigh(K, np.diag(c), eigvals_only=True))
        A = np.linalg.solve(np.diag(c), K)
        return tau, brentq(lambda x: (expm(-A*x) @ np.ones(n))[0] - np.exp(-1), 0, 20*tau.sum())
    for _ in range(1500):
        n = rng.integers(2, 5); G = rng.uniform(.3, 5, n); c = rng.uniform(.3, 5, n); G2, c2 = G.copy(), c.copy()
        if rng.random() < .5: G2[rng.integers(n)] *= rng.uniform(.2, .99)
        else: c2[rng.integers(n)] *= rng.uniform(1.01, 4)
        (ta, xa), (tb, xb) = chain(G, c), chain(G2, c2)
        assert np.all(tb >= ta*(1 - 1e-9)) and xb >= xa*(1 - 1e-9)
    ok('degradation in a serial chain lengthens every time constant and t63', True, '1500 random changes')

    # 10. Corollary 2: false acceptance does not exceed gamma
    r = acceptance(40000)
    ok('upper confidence limit covers tau_s', r['cover'] >= .945, f"{100*r['cover']:.2f} % (nominal 95 %)")
    ok('Corollary 2: false acceptance at the limit', r['fa'] <= .055, f"{100*r['fa']:.2f} % (gamma = 5 %)")

def acceptance(n, ts=.25, be=.1, A=5., sd=.194, fs=200., T=1.25, gam=.05, seed=7):
    """One visible pole (the fast one is cancelled), white noise, free baseline.
    sd is the median residual SD of the sodium one-mode fits (K)."""
    g = np.random.default_rng(seed); t = np.arange(0, T, 1/fs); N = len(t)
    y = A*np.exp(-t/ts) + g.normal(0, sd, (n, N)); L = np.full(n, np.log(ts)); amp = np.full(n, A); b0 = np.zeros(n)
    for _ in range(12):                                   # Gauss-Newton on (b0, amp, log tau)
        e = np.exp(-t*np.exp(-L)[:, None]); D = amp[:, None]*e*t*np.exp(-L)[:, None]
        J = np.stack([np.ones_like(e), e, D], -1); r = y - b0[:, None] - amp[:, None]*e
        JJ = np.einsum('nki,nkj->nij', J, J); s = np.linalg.solve(JJ, np.einsum('nki,nk->ni', J, r)[..., None])[..., 0]
        b0 += s[:, 0]; amp += s[:, 1]; L += s[:, 2]
    e = np.exp(-t*np.exp(-L)[:, None]); r = y - b0[:, None] - amp[:, None]*e
    se = np.sqrt((r**2).sum(1)/(N - 3)*np.linalg.inv(JJ)[:, 2, 2])
    est = np.exp(L); up = np.exp(L + student.ppf(1 - gam, N - 3)*se); true = t63(ts, be*ts)
    return dict(est=est, up=up, true=true, cover=np.mean(up >= ts), fa=np.mean(Lam(be, 1)*up <= true*(1 - 1e-12)),
                sd_est=est.std(), naive=np.mean(est <= true))

if __name__ == '__main__':
    main()
    r = acceptance(40000)
    print(f"estimate SD {1000*r["sd_est"]:.2f} ms; naive rule accepts at the limit in {100*r['naive']:.2f} % of tests")
    print('all checks passed')
