"""Finite checks for v33 C, E, F, H, I. Infinite statements are proved in the text."""
import math
import numpy as np
from scipy.integrate import quad
from scipy.special import expit
rng=np.random.default_rng(20261216)
# C7-8: for these illustrative rules each finite observed prefix still
# admits the stationary completion at the point of a negative answer.
for width in [1,4,17,50]:
    reports=[]
    bits=[True]
    for _ in range(100):
        bits.extend([False]*width)
        assert not any(bits[-width:])
        reports.append(len(bits))
        bits.append(True)
    assert len(set(reports))==100 and all(bits[i] for i in reports)
print('C7: four finite-memory examples, 100 adversarial completions each')
# E6: rank two lower bound using perpendicular components.
D=np.diag([1.,1.,-.5])
assert np.trace(D)**2==np.trace(D@D)
smallest=np.inf
for _ in range(5000):
    Y=rng.normal(size=(3,2))
    V=rng.normal(size=3)
    x=V@Y
    z=np.array([x[1],-x[0]])/np.linalg.norm(x)
    a,b=rng.normal(size=2)
    rhs=np.linalg.norm(D@(a*Y@z-b*V))
    minimum=abs(a)*np.linalg.svd(Y,compute_uv=False)[-1]
    assert rhs+1e-13>=minimum/2
    smallest=min(smallest,rhs/minimum)
print('E6: 5000 rank-two projections, minimum bound ratio',round(float(smallest),6))
# E9: shrinking the oscillation leaves room under the scalar condition.
for e in 10.0**(-np.arange(1,13)):
    b=np.sqrt(e/12.)*(2+np.sin(np.linspace(0,math.tau,400)))/3
    chi=1.5-6*b*b
    assert np.all(chi>=1.5-e) and max(chi)>min(chi)
print('E9: distinct extrema for 12 threshold deficits, from 1e-1 to 1e-12')
# H4: increasingly dense zeros have a controlled Rolle envelope.
for m in range(2,7):
    roots=np.sort(rng.uniform(0.,1.,2*m))
    f=np.polynomial.Polynomial.fromroots(roots).integ()
    for s in (1.,.1,.01):
        for k in range(1,m+1):
            x=np.linspace(-1,2,200)
            v=f.deriv(k)(x)*s**(2*m+1-k)
            assert np.max(np.abs(v))<=math.factorial(2*m)*(3*s)**(2*m+1-k)
print('H4: dense critical groups checked for orders 2..6')
# H5-6: integrate the endpoint-preserving speed and compare to the exact increment.
def ramp(x):
    if x<=0: return 0.
    if x>=1: return 1.
    return expit(-1/x+1/(1-x))
def cutoff(x):
    return 1-ramp((3*x-1)/2)
def packet(x):
    return 0. if x<=0 or x>=1 else math.exp(4-1/(x*(1-x)))
def integ(f,a,b):
    return quad(f,a,b,epsabs=2e-13,epsrel=2e-11,limit=200)[0]
worst=0
for m in (2,3,5,8):
    for h in (.003,.04,.1):
        W=.37
        delta=(W*.93)**m
        left,right=W*h,W*.11
        al,ar=.02/W,.04/W
        # f(x)=delta*(3x^2-2x^3) on [0,1] has zeros of f' at both ends.
        def fp(x): return 6*delta*x*(1-x)
        def v0(x): return al*fp(al*x)*cutoff(x/left)
        def v1(x): return ar*fp(1-ar*(W-x))*cutoff((W-x)/right)
        def gap(x): return ramp((x-left/4)/(left/3))*ramp((W-right/4-x)/(right/3))
        def middle(x): return packet((x-W/4)/(W/2))
        eps=.001*delta*min(left,right)**m
        pts=sorted([0.,left/4,left/3,7*left/12,left,W/4,3*W/4,W-right,W-7*right/12,W-right/3,W-right/4,W])
        def total(f):return sum(integ(f,x,y) for x,y in zip(pts,pts[1:]))
        small=lambda x:v0(x)+v1(x)+eps*gap(x)
        scale=(delta-total(small))/total(middle)
        assert scale>0
        p=lambda x:small(x)+scale*middle(x)
        assert min(p(x) for x in np.linspace(0,W,2001)[1:-1])>0
        err=abs(total(p)/delta-1)
        worst=max(worst,err)
        assert err<1e-8
        assert abs(p(left*.1)-al*fp(al*left*.1))<1e-15
        assert abs(p(W-right*.1)-ar*fp(1-ar*right*.1))<1e-15
print('H5-6: 12 cut-and-fill integrals, endpoint and strict positivity checks, worst rel error',worst)
# I9: finite partial sums to check formulas and distinguish the two necessary conditions.
for k in [10,100,1000,10000]:
    j=np.arange(1,k+1,dtype=float)
    geo=np.sum(2**(-j/2))
    harm=np.sum(1/np.sqrt(j*(j+1)))
    assert abs(geo-(1-2**(-k/2))/(math.sqrt(2)-1))<1e-12
    assert harm>=np.sum(1/(j+1))
print('I9: at 10000 terms two partial square-root sums',round(float(geo),5),round(float(harm),5))
