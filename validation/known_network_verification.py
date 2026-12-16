"""Known-network numerical verification; no experimental observations."""
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq, least_squares

C = np.diag([1.0, 0.5])  # J/K
K = np.array([[8.0, -8.0], [-8.0, 18.0]])  # W/K
M = -np.linalg.solve(C, K)
tau_f, tau_s = np.sort(-1 / np.linalg.eigvals(M))
q = 1 - np.exp(-1)
t63 = brentq(lambda t: (1-expm(M*t) @ np.ones(2))[0] - q, 0, 2)
print("True poles (ms):", 1000*np.array([tau_f, tau_s]))
print("True external response (ms):", 1000*t63)
H, d, dt = 2.0, 0.005, 0.005
t = np.arange(0, 1.25, dt)
for alpha in [1.0, 0.8]:
    power = np.array([alpha, 1-alpha])
    x0 = (np.eye(2)-expm(M*H)) @ np.linalg.solve(K,power)
    z = np.array([(expm(M*(d+ti)) @ x0)[0] for ti in t])
    z = z/z[0]
    def residual(logtau):
        tau = np.exp(logtau)
        X = np.column_stack([np.ones_like(t),np.exp(-t[:,None]/tau)])
        coeff = np.linalg.lstsq(X,z,rcond=None)[0]
        return X @ coeff-z
    for order,guess in [(1,[0.25]),(2,[0.02,0.3])]:
        fit=least_squares(residual,np.log(guess),bounds=(np.log(0.001),np.log(5)),
                          xtol=1e-14,gtol=1e-14,ftol=1e-14)
        rms=np.sqrt(np.mean(fit.fun**2))
        print("alpha, order, fitted poles (ms), normalised RMS:",
              alpha,order,1000*np.exp(fit.x),rms)
        if alpha == 1 and order == 2:
            assert np.allclose(np.sort(np.exp(fit.x)), [tau_f,tau_s],rtol=1e-6)
            assert rms < 1e-12
        if alpha == 0.8 and order == 1:
            assert np.allclose(np.exp(fit.x),tau_s,rtol=1e-6)
            assert rms < 1e-12
# Upper endpoint for a known 250-ms pole and hidden pole <= 25 ms.
upper=brentq(lambda t: 1-(tau_s*np.exp(-t/tau_s)-tau_f*np.exp(-t/tau_f))/(tau_s-tau_f)-q,0,2)
assert tau_s <= t63 <= upper+1e-12
print("Conditional bound (ms):",1000*tau_s,1000*upper)
