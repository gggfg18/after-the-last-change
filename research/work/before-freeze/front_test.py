"""BF03–12: mass and entropy balance, static geometry, and spherical cover."""
from math import sin,cos,pi,acos,sqrt,exp,log
from scipy.integrate import quad
from scipy.special import expit
from numpy.testing import assert_allclose as close
import numpy as np
a=8/pi; v=1; rho=9.; G=1/(4*pi*a*a*rho); cosm=1/a**2
close([3/a**2-cosm, cosm-1/a**2],[8*pi*G*rho,0],atol=1e-15)
K,D,B,m,W,c=3.,4.,2.,1.,1.,2.
assert K*v*v/rho<1
def calc(q,z):
    chem=(D*(1-q)**2+B*(1-z)**2)/2
    sig=c*log((rho*v-m-chem)/W)
    w=W*exp(sig/c)
    close(chem+m+w,rho*v,atol=1e-12)
    return sig,w
for z in np.linspace(0.,1.,43):
    s0,w0=calc(0,z);s1,w1=calc(1,z)
    assert s1>s0 and w1>w0>0
    close(s1-s0,c*log(1+D/(2*w0)))
def f(r):
    r=min(pi*a,max(0,r));return (r/a-sin(2*r/a)/2)/pi
def z(t):return expit(t-2)
def ell(t):return log(t/(1-t))
for delay in (.1,2,4,8):
    T=(8+delay)/2
    y=np.linspace(0,8,205)
    F=np.minimum(y,8+delay-y)
    close([min(F),max(np.append(F,T))],[0,T])
    close([ell(z(t))-ell(z(0)) for t in F],F,atol=2e-12)
    for t in np.linspace(0,14,20):
        integral=quad(lambda r:2*sin(r/a)**2/(pi*a)*(min(r,delay+8-r)<=t),0,8,points=[min(t,8),min(8,8+delay-t)])[0]
        close(integral, f(min(t,T))+f(max(0,min(t,T)-delay)),atol=1e-12)
# Temporal cone vs radial quadrature on the sphere. Here lambda V = 1, b=1.
def A(t):return np.logaddexp(0,t-2)
for t in (-2,0,2,5,9,13,20):
    inside=quad(lambda r:z(t-r)*f(r),0,8,epsabs=1e-12)[0]+A(t-8)
    other=quad(lambda r:2*sin(r/a)**2/(pi*a)*A(t-r),0,8,epsabs=1e-12)[0]
    close(inside,other,rtol=1e-11)
    assert A(t-8)<=inside<=A(t)
    atom=quad(lambda r:z(t+r)*(1-f(r)),0,8)[0]
    close(atom,quad(lambda r:2*sin(r/a)**2/(pi*a)*(A(t+r)-A(t)),0,8)[0],rtol=2e-11)
    print("date=%3d  no nuc=%.7f  site unreacted=%.7f  max delay given first=%.7f"%(t,exp(-A(t)),exp(-inside),exp(-atom)))
rng=np.random.default_rng(757)
def dist(x,y):return a*acos(float(np.clip(x@y,-1,1)))
for _ in range(55):
    pts=rng.normal(size=(25,4));pts/=np.linalg.norm(pts,axis=1)[:,None]
    ts=np.sort(rng.uniform(0,10,len(pts)));ts[0]=0
    active=[]
    for i,(t,x) in enumerate(zip(ts,pts)):
        if all(t<ts[k]+dist(pts[k],x) for k in active):active.append(i)
    for x in np.vstack([-pts[0],rng.normal(size=(9,4))]):
        x=x/np.linalg.norm(x)
        u=[t+dist(y,x) for t,y in zip(ts,pts)]
        close(min(u),min(u[k] for k in active),atol=1e-12)
        assert min(u)<=8+1e-12
    if len(active)>1:assert min(ts[k]+dist(pts[k],-pts[0]) for k in active)<8
print('BF03–12: static source, energy, entropy, timing, volume, two cone integrals and discarded nuclei verified.')
