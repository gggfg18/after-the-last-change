"""NT15-20. A material interface with no preassigned schedule.
Compare deterministic finite chain means at s with the deterministic solution.
Uniformization is performed by expm_multiply after band assembly.
"""
from math import exp,expm1,log,sqrt
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply
from scipy.special import logsumexp

def force(x,p):
    return x*(1-x*x)*(1-2*np.log(x))**p

def duration(x,p):
    if x==0: return 0.
    if p<=1:return np.inf
    z=1/(1-2*log(x))
    return quad(lambda y:.5*y**(p-2)/(-expm1(1-1/y)),0,z,epsabs=2e-14)[0]
def value(t,x,p):
    # use log(ell) as coordinate for profiles of arbitrary p
    if t==0:return x
    y0=log(1-2*log(x))
    def arc(y):return quad(lambda z:.5*exp((1-p)*z)/(-expm1(1-exp(z))),y0,y,epsabs=2.e-13)[0]
    if arc(6.6)<=t:return 0. # x<10^-150, for plotting only
    return exp(.5*(1-exp(brentq(lambda y:arc(y)-t,y0,6.6))))
def finite(n,p,x0,ds):
    A=3.
    k=np.arange(n+1);x=k/n
    mid=(np.arange(n)+.5)/n
    f=force(mid,p)
    assert np.all((0<f)&(f<2*A))
    up=A-f/2;down=A+f/2
    jumps=np.r_[up,0]+np.r_[0,down]
    Q=diags((up,-jumps,down),(-1,0,1),shape=(n+1,n+1),format='csr')
    E=np.r_[0,np.cumsum(np.log(down/up))]
    logpi=-E-logsumexp(-E)
    assert np.max(np.abs(Q@np.exp(logpi)))<1.e-13
    assert np.max(np.abs(logpi[:-1]+np.log(up)-logpi[1:]-np.log(down)))<1.e-11
    initial=np.zeros(n+1);initial[round(x0*n)]=1
    laws=expm_multiply(n*Q,initial,start=0.,stop=ds[-1],num=len(ds))
    assert np.max(abs(laws.sum(axis=1)-1))<2.e-10 and np.min(laws)>-1.e-15
    m=laws@x; ideal=np.array([value(s,x0,p) for s in ds])
    # Limit of the material free energy from a midpoint rule
    return float(abs(m-ideal).max()),float(m[-1]),float(jumps.max()/2),E[-1]/n
def run():
    x0=.75
    for p in (1,2):
        ds=np.linspace(0,.8,9)
        err=[]
        print('exponent %d, x0 %.2f, singular time %s'%(p,x0,'infinite' if p<=1 else '%.8f'%duration(x0,p)))
        for n in (64,256,1024):
            e,m,B,U=finite(n,p,x0,ds)
            print('N %d   max abs %.7f   last mean %.7f   B %.7f   max U %.7f'%(n,e,m,B,U))
            err.append(e)
        assert np.all(np.diff(err)<0)
    # analytic term z=ell^-1 for the KP04 p=2 example
    for x0 in (.1,.5,.75,.85):
        T=duration(x0,2)
        for r in (.1,.25,.5,.85):
            assert abs(duration(value(r*T,x0,2),2)-(1-r)*T)<1e-11
    # Local equilibrium tilt near the stopped state
    for x in (.01,.003,.001,.0003,.0001):
        p=2;A=3.
        def h(z):
            f=force(z,p)
            return log((A+.5*f)/(A-.5*f))
        U=quad(h,0,x,epsabs=1e-15)[0];lam=h(x)
        psi=lam*x-U
        assert psi>0
        print('x=%.4f entropy/x²=%.6f pressure/lambda²=%.8f'%(x,U/(x*x),psi/lam**2))
if __name__=='__main__':run()
