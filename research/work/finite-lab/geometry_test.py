"""Quadrature independent of the closed forms in T and the filter bounds of C."""
from math import pi, sin, tanh, atan, exp, log, cos, cosh
from scipy.integrate import quad
import numpy as np

def vol(s):
    if s<1.e-3:
        return pi*s**4*(1/3-2*s*s/45)
    return pi*(s*s-sin(s)**2) if s<pi else 2*pi*pi*(s-pi/2)
def raw(s):
    return quad(lambda r:quad(lambda u:4*pi*sin(u)**2,0,min(r,pi),epsabs=1.e-13)[0],0,s,points=[pi] if s>pi else [],epsabs=2.e-12)[0]
for s in np.r_[np.geomspace(1.e-5,1,14),pi,np.linspace(1.1,50,31)]:
    assert abs(raw(s)-vol(s))<1.e-9*vol(s),(s,raw(s),vol(s))
assert abs(quad(lambda t:1/cosh(t),0,44)[0]-pi/2)<1.e-12
print("T3: 46 volumes vs nested cap quadrature, seam, long branch and accelerated observer passed")
for a in (1.e-4,.01,.5,1):
    for x in [.0001,.02,.1,1.,3,10.,40.]:
        im=quad(lambda t:x*np.sinc(x*t/pi)*exp(-t),0,42,epsabs=1.e-11,epsrel=1.e-11,limit=650)[0]
        re=quad(lambda t:-2*sin(x*t/2)**2*exp(-t)/t,a,42,epsabs=1.e-11,epsrel=1.e-11,limit=650)[0]
        assert abs(im-atan(x))<2.e-10
        assert abs(complex(re,im))<(4+2*log(1/a))*min(1,x)
        assert im*tanh(x/2)>=(pi/4)*tanh(.5)*min(1,x)**2-1.e-10
print("C1-C2: 28 direct Fourier quadratures passed")
rng=np.random.default_rng(277)
for m in [2,3,8,21]:
    for _ in range(12):
        q=np.linalg.qr(rng.normal(size=(m,m))+1j*rng.normal(size=(m,m)))[0]
        xi=rng.normal(size=(m,m))+1j*rng.normal(size=(m,m))
        xi/=np.linalg.norm(xi)
        h=rng.exponential(1,size=m);t=10**rng.uniform(-6,2)
        def err(t):
            vals=q.conj().T@(np.exp(-1j*t*h[:,None])*xi)
            return np.linalg.norm(vals-np.diag(np.diag(vals)))
        E=np.sum(h[:,None]*abs(xi)**2)
        assert abs(err(t)-err(0))<=(2*t*E)**.5+1.e-12
print("C3: 48 ensemble short-time inequalities passed")
