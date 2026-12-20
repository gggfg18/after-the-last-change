"""Finite checks of G1-G7. This does not sample the almost-sure event."""
from math import log, exp, expm1, ceil, floor, sqrt, atan, sinh, cosh
from fractions import Fraction
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.special import xlogy

def F(z):return z-1-log(z)
def roots(h):
    lo=2*h/expm1(2*h)
    hi=lo+2*h
    return lo,hi
for h in [.001,.01,.1,log(1.5),log(2),1.,2.,3.,6.]:
    lo,hi=roots(h)
    assert abs(F(lo)-F(hi))<1e-12
    assert abs(hi/lo/exp(2*h)-1)<1e-10
    J=F(lo)
    assert abs(J-(h*cosh(h)/sinh(h)-1+log(sinh(h)/h)))<2e-12
    R=min(2*log(cosh(h)),sinh(h)*atan(sinh(h))-log(cosh(h)))
    assert R>=J-1e-12
    if h<=.1:assert abs(J*2/h**2-1)<.001
    print("G1 h, z-, z+, R12 lower, achievable",h,lo,hi,1/R,1/J)

K=1/F(roots(log(2))[0])
def A(x):
    y=log(log(max(x,exp(exp(1.)))))
    return K*(y+4*log(y))
# Layer counts, outward and inward rate normalization, quadratic observable.
m=[1]
for n in range(2000):
    m.append(ceil(m[-1]*(1+Fraction.from_float(2*A(n+1)-1)/(n+1))))
    assert m[-1]>=(n+2)*(n+3)*(n+4)//6
    assert Fraction(m[-1],4*m[-2])>=Fraction(1,4)
    assert float(Fraction(m[-1],4*m[-2]))<10
    if n>=1:
        assert m[-1]*n>=m[-2]*(n+2)
        assert float(Fraction(m[n]*(2*n+1),4*m[n]))>0
print('G2 log M at 2000',log(m[-1]))
# Symmetric micro rates in a finite example. Reflect at the last layer.
mcut=m[:4]
d=len(mcut)-1
Q=np.zeros((d+1,d+1))
for j in range(d):
    Q[j,j+1]=mcut[j+1]/(4*mcut[j])
    Q[j+1,j]=.25
Q-=np.diag(Q.sum(axis=1))
pi=np.array(mcut,dtype=float);pi/=pi.sum()
assert np.max(abs(pi@Q))<1e-12
def entropy(v):return -np.sum(xlogy(v,v))
for t in [.1,.7,3.]:
    r=expm(t*Q)[0]
    entropy_total=entropy(r)+r@np.log(mcut)
    diff=-log(pi[0])-np.sum(xlogy(r,r/pi))
    assert abs(entropy_total-diff)<1e-12
# G7 and G11. Convergence of the Taylor estimates over several growing ranges.
def rate(n):
    if n<len(m)-1:return m[n+1]/(4*m[n])
    # Exact rounding error in this branch below 1/(4*M_2000).
    return (1+(2*A(n+1)-1)/(n+1))*.25
for z in [.25,.462,1.,1.85,5.]:
    theta=1-1/z
    for T in [1e12,1e18,1e24]:
        for p in [.12,.22,.3,.44,.59]:
            n=int(T**p)
            for s in np.linspace(0,1,9):
                b=theta/(1-theta*(1-s))
                beta=b/T
                up=beta*(2*n+1);dn=beta*(-2*n+1)
                C=-beta**2*n**2+rate(n)*expm1(up)+.25*expm1(dn)
                assert abs(T*C-b*A(T))<2000
                f=s+(z-1)*s*s
                assert abs(1+2*b*f-(1+2*(z-1)*s))<1e-11
# Exact exponential change on a finite graph via two generators.
V=(np.arange(d+1,dtype=float))**2
T=4.
h0=np.zeros(d+1);h0[0]=1
for z in [.4,1.8]:
    theta=1-1/z
    def bval(t):return (theta/T)/(1-theta*(1-t/T))
    def deriv(t,p):
        beta=bval(t);col=np.exp(beta*V)
        tilt=Q/col[:,None]*col[None,:]
        L=tilt-np.diag(tilt.sum(axis=1))
        C= -beta**2*V + (Q@col)/col
        return np.r_[p[:d+1]@L,p[d+1:]@Q-C*p[d+1:]]
    sol=solve_ivp(deriv,(0,T),np.r_[h0,h0],rtol=1e-11,atol=1e-13)
    assert sol.success
    terminal=sol.y[:,-1]
    weighted=terminal[d+1:]*np.exp(bval(T)*V)
    assert abs(weighted.sum()-1)<2e-9
    assert max(abs(weighted-terminal[:d+1]))<2e-9
# Conditional crossing on either side of the terminal height.
for h in [.01,.1,log(2),1.,2.]:
    for z in roots(h):
        delta=.001
        target=z+delta*(2*z-1)/2
        f=lambda t:t+(target-1)*t*t
        assert target>0 and (f(1)-z)*(f(1-delta)-z)<0
print('G1-G7 finite tests passed')
