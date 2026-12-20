"""Reflected radial solutions, energy and an explicit absolutely continuous representation."""
import math as m
import numpy as np
from scipy.integrate import quad
def F(r):
    y=r-1
    return m.exp(4-1/(y*(1-y))) if 0<y<1 else 0.
def D(r):
    y=r-1
    return F(r)*(1-2*y)/(y*(1-y))**2 if 0<y<1 else 0.
def energy(L,t):
    def fn(r):
        A=r-t;B=2*L-r-t
        w=F(A)-F(B);v=-D(A)+D(B);z=D(A)+D(B)
        return (v*v+(z-w/r)**2)*2*m.pi
    return quad(fn,0,L,points=[1+t,2+t,2*L-1-t,2*L-2-t],epsabs=1e-9,limit=180)[0]
E=quad(lambda r:4*m.pi*D(r)**2,1,2)[0]
err=0.
for L in [2.1,3.,5.,9.]:
    T=2*(L-1)-1
    for t in np.linspace(0,T,25):
        assert F(L-t)-F(2*L-L-t)==0.
        assert all(F(r-t)-F(2*L-r-t)==0 for r in np.linspace(.01,.99,45))
        err=max(err,abs(E-energy(L,t))/E)
    overlap=lambda t:quad(lambda r:r*(F(r-t)-F(2*L-r-t))*m.exp(-1/(1-r*r)),0,1)[0]
    assert overlap(-.3)>0 and overlap(T+.3)<0
assert err<1e-8
# Cyclic measure p(x)=const*x^2/(1+x^2)^3. F(x)=-i*x/(1+i*x)^5 is lower-half-plane analytic.
# The positive time tail vanishes with the transform convention exp(-itx).
f=lambda x:-1j*x/(1+1j*x)**5
def trans(t):
    return 2*(quad(lambda x:f(x).real,0,np.inf,weight='cos',wvar=t,epsabs=1e-10,limit=260)[0]+quad(lambda x:f(x).imag,0,np.inf,weight='sin',wvar=t,epsabs=1e-10,limit=260)[0])
for t in (-6.,-3.,-2.,-.2,.2,1.,3.,6.):
    y=-t
    value=2*m.pi*m.exp(-y)*(y**4/24-y**3/6) if y>0 else 0.
    assert abs(value-trans(t))<2e-8,(value,trans(t))
print('100 exact window samples; normalized energy error',err,'; 8 one-sided Fourier checks')
