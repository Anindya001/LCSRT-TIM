"""Two-exponential variable projection with full-domain grid and continuous refinement.
Grid support is diagnostic; it is not a calibrated confidence region.
"""
import numpy as np
from scipy.optimize import minimize,minimize_scalar
from scipy.stats import chi2

def ext(f,s,q=1-np.exp(-1)):
    f,s=np.broadcast_arrays(np.asarray(f,float),np.asarray(s,float));b=f/s;l=np.zeros_like(b);u=np.full_like(b,40.)
    for _ in range(48):
        x=(l+u)/2;d=1-b;z=np.where(abs(d)<1e-7,(1+x)*np.exp(-x),(np.exp(-x)-b*np.exp(-x/np.maximum(b,1e-30)))/np.where(abs(d)<1e-7,1,d));l=np.where(z>1-q,x,l);u=np.where(z>1-q,u,x)
    return s*(l+u)/2

def whit(a,rho):
    a=np.asarray(a);return np.concatenate([a[:1]*np.sqrt(1-rho*rho),a[1:]-rho*a[:-1]],axis=0)

class PairGrid:
    def __init__(self,t,drift=False,nu=None,rho=0,n=64,signed=False,hi_factor=10):
        self.t=np.asarray(t)-t[0];self.rho=rho;self.signed=signed;B=[np.ones(len(t))]
        if drift:B.append(self.t/self.t[-1])
        if nu is not None:B.extend([np.cos(2*np.pi*nu*np.arange(len(t))),np.sin(2*np.pi*nu*np.arange(len(t)))])
        self.B=np.column_stack(B);self.Q=np.linalg.qr(whit(self.B,rho))[0];self.lo=np.log(np.min(np.diff(self.t))/4);self.hi=np.log(self.t[-1]*hi_factor);self.g=np.linspace(self.lo,self.hi,n);self.step=self.g[1]-self.g[0];self.i,self.j=np.triu_indices(n,1);self.ratio=np.exp(self.g[self.i]-self.g[self.j]);self.E=self.project(np.exp(-self.t[None,:]/np.exp(self.g[:,None])));self.norm=np.linalg.norm(self.E,axis=1);self.U=self.E/self.norm[:,None];self.c=np.sum(self.U[self.i]*self.U[self.j],axis=1);self.den=np.maximum(1-self.c**2,1e-15)
    def project(self,a):
        w=whit(np.asarray(a).T,self.rho).T;return w-(w@self.Q)@self.Q.T
    def search(self,Y):
        Z=self.project(np.atleast_2d(Y));v=Z@self.U.T;p=v[:,self.i];q=v[:,self.j];a=(p-self.c*q)/self.den;b=(q-self.c*p)/self.den;af=a/self.norm[self.i];ass=b/self.norm[self.j];feasible=(ass>=0)&((af>=0)|(self.signed&(af>=-ass*self.ratio)));score=np.where(feasible,a*p+b*q,-np.inf);score=np.maximum(score,np.maximum(np.maximum(p,0)**2,np.maximum(q,0)**2))
        if self.signed:
            u=self.norm[self.j];v0=-self.ratio*self.norm[self.i];score=np.maximum(score,np.maximum(u*q+v0*p,0)**2/np.maximum(u*u+v0*v0+2*u*v0*self.c,1e-30))
        j=score.argmax(axis=1);return np.column_stack([self.g[self.i[j]],self.g[self.j[j]]]),np.maximum(0,np.sum(Z*Z,axis=1)[:,None]-score)
    def linear(self,y,x):
        f,s=np.exp(x);E=np.exp(-self.t[:,None]/[f,s]);U=self.project(E.T).T;z=self.project(y);a=np.linalg.lstsq(U,z,rcond=None)[0];cand=[np.zeros(2),np.array([max(0,U[:,0]@z/max(U[:,0]@U[:,0],1e-30)),0]),np.array([0,max(0,U[:,1]@z/max(U[:,1]@U[:,1],1e-30))])]
        if a[1]>=0 and (a[0]>=0 or (self.signed and a[0]>=-a[1]*f/s)):cand.append(a)
        if self.signed:
            u=U[:,1]-f/s*U[:,0];b=max(0,u@z/max(u@u,1e-30));cand.append(np.array([-b*f/s,b]))
        a=min(cand,key=lambda a:np.sum((z-U@a)**2));b=np.linalg.lstsq(whit(self.B,self.rho),whit(y-E@a,self.rho),rcond=None)[0];mu=self.B@b+E@a;return np.sum(whit(y-mu,self.rho)**2),a,b,mu
    def fit(self,y):
        x,gridrss=self.search(y);x=x[0];obj=lambda a:self.linear(y,a)[0];base=max(obj(x),1e-15);sol=minimize(lambda a:obj(a)/base,x,method='SLSQP',bounds=[(self.lo,self.hi)]*2,constraints=[{'type':'ineq','fun':lambda a:a[1]-a[0]-1e-5}],options={'maxiter':65,'ftol':1e-10})
        if sol.success and sol.x[1]-sol.x[0]>=1e-5 and obj(sol.x)<obj(x):x=sol.x
        f,s=np.exp(x);rss,a,b,mu=self.linear(y,x);n=len(y);z=self.project(y);ss=np.sum(z*z)-np.maximum(self.U@z,0)**2;ii=ss.argmin()
        def oneobj(q):
            e=self.project(np.exp(-self.t/np.exp(q)));return z@z-max(0,z@e)**2/max(e@e,1e-30)
        q=minimize_scalar(oneobj,bounds=(self.g[max(0,ii-1)],self.g[min(len(self.g)-1,ii+1)]),method='bounded');rss1=max(q.fun,1e-30);tau1=np.exp(q.x);lim=rss*np.exp(chi2.ppf(.95,2)/n);ok=gridrss[0]<=lim*(1+1e-10);response=float(ext(f,s));values=np.r_[ext(np.exp(self.g[self.i[ok]]),np.exp(self.g[self.j[ok]])),response];edge=bool((ok&((self.i==0)|(self.j==len(self.g)-1))).any() or f<=np.exp(self.lo)*1.01 or s>=np.exp(self.hi)*.99);null=bool(rss1<=lim);small=bool(min(abs(a))<1e-5*max(abs(a).sum(),1e-12));merged=bool(f/s>.95);identified=not(edge or null or small or merged)
        # Continuous local support probes supplement the coarse global grid. The
        # boundary checks below re-optimise the other pole along each edge.
        E=np.exp(-self.t[:,None]/[f,s]);J=whit(np.column_stack([self.B,E,E*a*self.t[:,None]/[f,s]]),self.rho);scale=np.linalg.norm(J,axis=0);cov=np.full((2,2),np.nan);delta=np.nan
        if np.all(scale>0) and np.linalg.cond(J/scale)<1e8:
            C=np.linalg.inv((J/scale).T@(J/scale))/scale[:,None]/scale[None,:]*rss/(n-J.shape[1]);cov=C[-2:,-2:];d=.0001;grad=np.array([(ext(*np.exp(x+np.eye(2)[i]*d))-ext(*np.exp(x-np.eye(2)[i]*d)))/(2*d) for i in range(2)]);delta=np.sqrt(max(0,grad@cov@grad))
        # Directly profile the fast-lower, slow-upper and near-coincident boundaries.
        def edge_profile(make,lo,hi):
            grid=np.linspace(lo,hi,24);vv=np.array([obj(make(z)) for z in grid]);i=int(vv.argmin());z=grid[i]
            if i>0 and i<len(grid)-1:
                opt=minimize_scalar(lambda z:obj(make(z)),bounds=(grid[i-1],grid[i+1]),method='bounded');z=opt.x
            return obj(make(z)),make(z)
        gap=1e-5
        ep=[edge_profile(lambda z:np.array([self.lo,z]),self.lo+gap,self.hi),edge_profile(lambda z:np.array([z,self.hi]),self.lo,self.hi-gap),edge_profile(lambda z:np.array([z,z+gap]),self.lo,self.hi-gap)]
        edge=edge or any(v<=lim for v,_ in ep[:2]);merged=merged or ep[2][0]<=lim
        local=[response];local_points=1
        if np.isfinite(cov).all():
            ev,V=np.linalg.eigh(cov);L=V@np.diag(np.sqrt(np.maximum(ev,0)))
            # Dense local rays, including nominal joint LR contour; not an exhaustive contour.
            for theta in np.linspace(0,2*np.pi,16,endpoint=False):
                direction=L@np.array([np.cos(theta),np.sin(theta)])
                for rad in [.5,1,1.5,2,2.45,3,4]:
                    z=x+rad*direction
                    if z[0]<self.lo or z[1]>self.hi or z[1]-z[0]<gap:continue
                    if obj(z)<=lim:local.append(float(ext(*np.exp(z))));local_points+=1
        for v,z in ep:
            if v<=lim:local.append(float(ext(*np.exp(z))))
        values=np.r_[values,local];identified=not(edge or null or small or merged)
        if not identified:delta=np.nan;cov[:]=np.nan
        def aicc(r,k):return n*np.log(max(r,1e-30)/n)+2*k+2*k*(k+1)/(n-k-1)
        return dict(fast=f,slow=s,amp_fast=a[0],amp_slow=a[1],rss=rss,tau1=tau1,rss1=rss1,delta_aicc=aicc(rss1,self.B.shape[1]+3)-aicc(rss,self.B.shape[1]+5),t63=response,tail=float(s*(1-np.log1p(-f/s))),profile_lo=float(values.min()),profile_hi=float(values.max()),profile_grid_points=int(ok.sum()),profile_local_points=local_points,edge=edge,null_supported=null,merged=merged,amp_small=small,identified=identified,delta_sd=delta,cov_log_ff=cov[0,0],cov_log_fs=cov[0,1],cov_log_ss=cov[1,1],mu=mu,res=y-mu)
    def batch(self,Y):
        """All draws: global grid and vectorised coordinate refinement. Positive model only."""
        Y=np.atleast_2d(Y);Z=self.project(Y);x,_=self.search(Y);step=self.step
        def evaluate(x):
            f,s=np.exp(x).T;E=self.project(np.exp(-self.t[None,:]/f[:,None]));F=self.project(np.exp(-self.t[None,:]/s[:,None]));ee=np.sum(E*E,1);ff=np.sum(F*F,1);ef=np.sum(E*F,1);ez=np.sum(E*Z,1);fz=np.sum(F*Z,1);det=np.maximum(ee*ff-ef*ef,1e-30);a=(ez*ff-fz*ef)/det;b=(fz*ee-ez*ef)/det;score=np.maximum(np.maximum(ez,0)**2/np.maximum(ee,1e-30),np.maximum(fz,0)**2/np.maximum(ff,1e-30));score=np.maximum(score,np.where((a>=0)&(b>=0),a*ez+b*fz,-np.inf));return np.where(x[:,1]-x[:,0]>=1e-5,score,-np.inf)
        best=evaluate(x)
        for _ in range(7):
            anchor=x.copy()
            for i in [-1,0,1]:
                for j in [-1,0,1]:
                    c=np.clip(anchor+step*np.array([i,j]),self.lo,self.hi);v=evaluate(c);ok=v>best;x[ok]=c[ok];best[ok]=v[ok]
            step*=.5
        return np.exp(x)

def bootstrap(g,f,B,rng,block):
    r=f['res']-np.mean(f['res']);n=len(r);idx=(rng.integers(n,size=(B,int(np.ceil(n/block)),1))+np.arange(block))%n;Y=f['mu']+r[idx.reshape(B,-1)[:,:n]];p=g.batch(Y);v=ext(p[:,0],p[:,1]);edge=np.mean((p[:,0]<=np.exp(g.lo)*1.01)|(p[:,1]>=np.exp(g.hi)*.99)|(p[:,0]/p[:,1]>.95));return np.quantile(v,[.025,.975]),edge,float(np.std(v,ddof=1))
