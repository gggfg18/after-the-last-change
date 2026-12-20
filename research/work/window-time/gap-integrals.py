"""Checks of Appendix K. No observations of the real universe are used."""
import numpy as np
from scipy.integrate import quad
from math import exp,log,log1p,sqrt,expm1,asinh
def profile_integral(g,r):
    a=log(r)
    # v=exp(y)-1. Stable for close pairs. Tail at y=80 negligible here.
    return quad(lambda y:exp((1-2*g)*y)*expm1(-g*log1p(expm1(a)*exp(-y)))**2,0.,80.,epsabs=1e-19,epsrel=2e-11)[0]
def late():
    for g in [.1,.25,.5,.75,1.]:
        for z in [1,10,1000,1e5]:
            for d in [1.,.02*z,z,10*z]:
                val=profile_integral(g,1+d/z)*z**(1-2*g)
                assert val<=d*z**(-2*g)
                assert val<=g*g*d*d*z**(-1-2*g)/(1+2*g)*(1+1e-8)
        print("gamma %.2f, decade factors for 2:1 and neighboring dates %.6g %.6g"%(g,10**(1-2*g),10**(-1-2*g)))
    for r in [1.002,1.2,2.,4.,1e2,1e6]:
        exact=2*log1p(np.sinh(log(r)/4)**2)
        assert abs(exact-profile_integral(.5,r))<2e-12
    print("critical integral %.12f, Pinsker limsup %.12f"%(profile_integral(.5,2),.5+sqrt(.25*profile_integral(.5,2)/192)))
    print("ten expansion times: %.12g bits"%(-log(-expm1(-10))/(6*log(2))))
def fermion():
    for s in [.01,.05,.5,1.,2.,4.,10.]:
        for left in [.05,1.,8.]:
            for right in [.2,1.,7.]:
                a,b,c,d=-exp(left),-1.,-exp(-s),-exp(-s-right)
                x=(b-a)*(d-c)/((c-a)*(d-b))
                mutual=-log1p(-x)/6
                assert 0<x<exp(-s)
                G2=(log(b-a)+log(d-c)+log(d-a)+log(c-b)-log(c-a)-log(d-b))/6
                assert abs((log(b-a)+log(d-c))/6-G2-mutual)<2e-13
                assert mutual<=-log1p(-exp(-s))/6
    print("63 conformal interval identities and bounds verified")
def stationarity():
    # Non-constant H=coth((t+2)/2), a=sinh²((t+2)/2), eta=-2*coth((t+2)/2).
    for t in np.linspace(0,6,13):
        for gap in [.12,.24,.5,1.,2.,4.]:
            x,y=(t+2)/2,(t+2+gap)/2
            p=1/(np.sinh(x)*np.sinh(y)*2*(1/np.tanh(x)-1/np.tanh(y)))**2
            np.testing.assert_allclose(p,.25/np.sinh(gap/2)**2,rtol=2e-10)
    print("78 nonconstant-rate pairs share the stationary field kernel")
if __name__=="__main__":
    late()
    fermion()
    stationarity()
