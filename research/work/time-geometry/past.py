"""Independent tests of elapsed times along specified geodesics."""
import math
import numpy as np
from scipy.integrate import quad
def integral(f,a,b):
    v,e=quad(f,a,b,epsabs=5e-13,epsrel=5e-13)
    assert e<1.e-9*max(1,v)
    return v
assert abs(integral(lambda t:2/(1+t)**2,0,.5)-2/3)<1.e-13
assert abs(integral(lambda t:2/(1+t)**2,0,1)-1)<1.e-13
for b in (.08,.5,.8,.98):
    A=math.atanh(b)/b
    for l,r in [(-1,0),(0,1)]:
        assert abs(integral(lambda t:1/(A*(1-b*b*t*t)),l,r)-1)<2.e-13
for a in (.01,.1,.3,.7,1.5,2.):
    A=math.cosh(a);B=math.sinh(a)
    for j in range(4):
        assert abs(integral(lambda t:1/(A+B*math.cos(t)),j*2*math.pi,(j+1)*2*math.pi)-2*math.pi)<1.e-11
    for rho in np.linspace(0,.15,5):
        for t in np.linspace(.01,2*math.pi,31):
            z=math.cosh(rho)*math.cos(t)
            f=A+B*z
            grad=B**2*(-math.sin(t)**2+(math.sinh(rho)*math.cos(t))**2)
            assert f>0 and abs(-f*f+2*f*B*z-grad+1)<1.e-12
rng=np.random.default_rng(31415)
err=0.
for T in [1,10,20,49,80,98]:
    for s,r in [(.99,1.01),(1.01,.99),*rng.uniform(.99,1.01,size=(100,2))]:
        b=(1-r/s)/2
        a=r*(1-b)
        h=lambda t:a*t/(1+b*t)
        assert abs(-h(-1)-r)<1.e-12
        assert abs(h(-1)-h(-2)-s)<1.e-12
        ratio=h(T)/T
        err=max(err,abs(integral(lambda t:a/(1+b*t)**2,0,T)/T-ratio))
        assert .99/(1.01+.01*T)-2e-10<=ratio<=1.01/(.99-.01*T)+2e-10
    assert abs(ratio)>0.
assert err<1e-10
print("Verified common and one-sided geodesic counterexamples, negative K periods and 612 paired calibrations. Max ratio residual:",err)

