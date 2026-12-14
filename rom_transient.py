"""Two-node thermocouple ROM with a rising local fluid temperature and falling h.
u = time / tau0. The test inputs are illustrative and do not model a reactor.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
D=Path(__file__).resolve().parent/'data'
Q=1-np.exp(-1)
tau0_ms=250.
initial=100.
def modes(eta,chi):
    B=1+(1+chi)/eta
    s=(B+np.sqrt(B*B-4*chi/eta))/2
    return s,chi/(eta*s)
def constant_response(u,eta,chi,duration=1.):
    # Analytic response to a unit ramp followed by a hold, by step integration.
    s,f=modes(eta,chi)
    def primitive(t):
        t=np.maximum(t,0.)
        return t+(s*s*np.expm1(-t/s)-f*f*np.expm1(-t/f))/(s-f)
    return (primitive(u)-primitive(u-duration))/duration
def cross(fun):return brentq(lambda u:fun(u)-Q,0,30,xtol=2e-13)
def simultaneous(final,chi=1.,duration=1.,method='LSODA'):
    # Solve the two energy balances. Split at the end of the ramp.
    def rhs(u,y):
        x=min(u/duration,1.)
        eta=initial+(final-initial)*x
        j,s=y
        return [s-j,(j-s+eta*(x-s))/chi]
    def segment(l,r,ic):
        z=solve_ivp(rhs,[l,r],ic,rtol=2e-11,atol=2e-13,dense_output=True,method=method)
        assert z.success
        return z.sol
    a=segment(0,duration,[0.,0.])
    b=segment(duration,duration+8,a(duration))
    def states(u):return a(u) if u<=duration else b(u)
    u_q=brentq(lambda u:states(u)[0]-Q,0,duration+8)
    return states,u_q
def main():
    rows=[];traces=[];sensitivity=[]
    u=np.linspace(0,4,801)
    base=cross(lambda v:constant_response(v,initial,1))
    for end in np.unique(np.r_[np.geomspace(5,100,60),[5.,10.,20.,40.,50.,80.,100.]]):
        y,t=simultaneous(end)
        lo=constant_response(u,end,1)
        hi=constant_response(u,initial,1)
        upper=cross(lambda v:constant_response(v,end,1))
        s,f=modes(end,1.)
        step=cross(lambda v:1-(s*np.exp(-v/s)-f*np.exp(-v/f))/(s-f))
        j=np.array([y(v)[0] for v in u])
        assert (lo<=j+1e-8).all() and (j<=hi+1e-8).all()
        rows.append(dict(eta_end=end,tq_ms=t*tau0_ms,added_ms=(t-base)*tau0_ms,upper_added_ms=(upper-base)*tau0_ms,slow_ms=s*tau0_ms,fast_ms=f*tau0_ms,step_ms=step*tau0_ms,fast_correction_ms=(step-s)*tau0_ms))
        if end in [5.,10.,50.,100.]:
            traces.append(pd.DataFrame(dict(t_ms=u*tau0_ms,fluid=np.minimum(u,1.),junction=j,eta=initial+(end-initial)*np.minimum(u,1.),eta_end=end,lower=lo,upper=hi)))
    for chi in [.25,1.,2.,4.]:
        for d in [.25,1.,4.]:
            baseline=cross(lambda v:constant_response(v,initial,chi,d))
            for e in [50.,10.,5.]:
                _,t=simultaneous(e,chi,d)
                bound=cross(lambda v:constant_response(v,e,chi,d))
                assert baseline<=t<=bound
                sensitivity.append(dict(chi=chi,ramp_tau0=d,eta_end=e,baseline_ms=baseline*tau0_ms,added_ms=(t-baseline)*tau0_ms,upper_added_ms=(bound-baseline)*tau0_ms))
    data=pd.DataFrame(rows)
    data.to_csv(D/'rom_ramp.csv',index=False)
    pd.concat(traces).to_csv(D/'rom_histories.csv',index=False)
    m=pd.DataFrame(sensitivity)
    m.to_csv(D/'rom_sensitivity.csv',index=False)
    print(data[data.eta_end.isin([5,10,50,100])].round(5).to_string(index=False))
    print(m.groupby('eta_end').added_ms.agg(['min','max']))
if __name__=='__main__':main()
