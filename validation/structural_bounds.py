"""Conditional structural response bounds for a justified serial network.
One identified physical pole of unit time constant, at most m hidden poles
with time constant bounded by beta. The extremal response is the cascade
of the known pole and m hidden poles all equal to beta. No probe is fitted.
"""
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

def crossing(beta,m):
    if m==0 or beta==0:
        return 1.0
    if beta<0 or m<0 or int(m)!=m:
        raise ValueError("Nonnegative ratio and integer mode count required")
    tau=np.r_[1.,np.full(m,beta)]
    A=-np.diag(1/tau)+np.diag(1/tau[1:],-1)
    initial=np.ones(m+1)
    return brentq(lambda t:(expm(t*A)@initial)[-1]-np.exp(-1),
                  0,10*tau.sum(),xtol=1e-12)

def tolerance_ratio(tolerance,m):
    return brentq(lambda beta:crossing(beta,m)-1-tolerance,
                  0,max(1.,10*tolerance),xtol=1e-12)

if __name__=='__main__':
    for m in (1,2,3):
        print(m,tolerance_ratio(.05,m),crossing(.1,m))
