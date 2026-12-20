"""Finite tests for A1-A8. The asymptotic statements use analytic estimates."""
import numpy as np
from math import log,exp,expm1,sqrt,ceil
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.linalg import expm
from scipy.special import exprel,xlogy

def integ(f,lo,hi):
    return quad(f,lo,hi,epsabs=1e-13,epsrel=1e-12)[0]
def y(alpha):
    return 1/exprel(-alpha)
def I(alpha):
    return integ(lambda v:1-1/exprel(v),0,alpha)
def root(sign,J):
    b=1.
    while I(sign*b)<J:b*=2
    return sign*brentq(lambda u:I(sign*u)-J,0,b,xtol=1e-14)
def const(h):
    def ratio(J):
        return log(y(root(1,J))/y(root(-1,J)))/2
    b=1.
    while ratio(b)<h:b*=2
    J=brentq(lambda z:ratio(z)-h,0,b,xtol=1e-15)
    return J,np.array([root(-1,J),root(1,J)])

for h in [.001,.01,.1,log(1.1),log(1.5),log(2),log(3)]:
    J,alpha=const(h)
    assert abs(log(y(alpha[1])/y(alpha[0]))-2*h)<1e-9
    assert np.max(np.abs([I(v)-J for v in alpha])) < 2e-12
    print("h=%.10g a=%.10g J=%.12g jumps=%.12g entropy>=%.12g"%(h,exp(h),J,1/J,1/log((1+exp(2*h))/2)))
    if h<=.01:assert abs(J/h**2-1)<.001
    for v in alpha:
        theta=-expm1(-v)
        D=integ(lambda x:-np.log1p(-x*theta)/x,0,1)
        assert abs(v-D-J)<1e-11
        def phi(x):
            z=1/(1-theta*x)
            return (z-1-log(z))/x
        assert abs(integ(phi,0,1)-J)<1e-11

# A3. The weighted sum test uses the two tilted means from a slightly wider pair.
a=2.; h=log(a)
J,alpha=const(h+.025)
c=.97/J
th=-np.expm1(-alpha)
C0=2*a*a
L=14*c
gap=y(alpha[1])-a*a*y(alpha[0])
assert gap>0
eta=.3*gap
rng=np.random.default_rng(39)
for n in [500,5000,50000]:
    m=ceil(L*log(n)); assert m<n
    x=np.arange(m)/log(n)
    f=1/(1-th[:,None]*np.exp(-x/c))
    k=np.r_[f[1]-a*a*f[0],-C0*a*a]
    delta=-np.diff(k)
    assert min(delta)>=0
    v=exp(-1/(c*log(n)))
    left=delta@(v**np.arange(1,m+1))
    right=k[0]-(1-v)*(k[:-1]@(v**np.arange(m)))-k[-1]*(v**m)
    assert abs(left-right)<1e-10 and left<k[0]-eta
    mu=rng.uniform(.1,2,n)
    S=np.r_[0,mu.cumsum()]
    val=(k[:-1]@mu[:-m-1:-1])+k[-1]*S[n-m]
    assert abs(val-(k[0]*S[n]-delta@S[n-1:n-m-1:-1]))<1e-6
    print('A10 n',n,'margin',k[0]-left,'target',eta)
# A4. Verify the log-MGF estimate directly at endpoints. No simulation needed.
J,alpha=const(h)
c=1/J
t=-np.expm1(-alpha)
for n in [1000,10000,100000,500000]:
    j=np.arange(3,n+1)
    R=c*(np.log(j)+2*np.log(np.log(j)))
    ratios=np.exp(-np.r_[0,np.cumsum(1/R[::-1])])
    ratios=np.r_[ratios,ratios[-1]]
    assert len(ratios)==n
    mgf=np.array([-np.log1p(-t[0]*ratios[1:]).sum(),-np.log1p(-t[1]*ratios).sum()])
    offset=mgf-R[-1]*(alpha-J)
    assert np.max(np.abs(offset))<8
    assert abs(ratios.sum()-R[-1])<5
    print('A12 n',n,'log-MGF correction',offset)
# A6. Radial mean first passage times and equality of full and radial entropy.
depth=14
m=np.exp(np.cumsum(np.r_[0,np.linspace(.24,.05,depth-1)]))
Q=np.zeros((depth+1,depth+1))
for i,v in enumerate(m):
    Q[i,i+1]=3/v
    Q[i+1,i]=1/v
Q-=np.diag(Q.sum(1))
for n in range(1,depth+1):
    actual=np.linalg.solve(-Q[:n,:n],np.ones(n))[-1]
    expected=.5*m[n-1]*(1-3.**(-n))
    assert abs(actual-expected)<1e-10
# A7. Conditional probability comparison in radial reduction by depth.
pi=3.**np.arange(depth+1); pi/=pi.sum()
assert abs(pi@Q).max()<1e-12
def kl(p,q):
    return float((xlogy(p,p)-xlogy(p,q)).sum())
def state(t):
    return expm(t*Q)[0]
def D(t):
    return kl(state(t),pi)
for s in [.1,.8,2.1,10]:
    d=2*s
    p=state(s); P=expm(d*Q); q=p@P
    r=p[:,None]*P
    f=q[:,None]*P
    loss=D(s)-D(s+d)
    assert abs(loss-kl(r.T,f))<1e-9
    g=np.arange(depth+1)+.1
    good=(g>=s/2)&(g<=2*s)
    past=r[good,:].sum(0)/q
    future=P[:,good].sum(1)
    joint=np.column_stack([past,1-past])*q[:,None]
    trial=np.column_stack([future,1-future])*q[:,None]
    assert loss+1e-10>=kl(joint,trial)
    assert kl(joint,trial)+1e-10>=-np.dot(q*past,np.log(future))-log(2)
# A8. The two-point divergence inequality and an exact rational comparison for d.
from fractions import Fraction as F
for r in np.arange(.05,1,.05):
    for w0 in np.linspace(.01,r,10):
        for q0 in np.arange(.05,1,.05):
            assert r*log(r/q0)+(1-r)*log((1-r)/(1-q0))+1e-12>=w0*log(w0/q0)+(1-w0)*log(1-w0)
# Conditional chances can vary with earlier observations, including a sure error.
from itertools import product
for with_one in (False,True):
    mass=F(0); eM=F(0); selected=F(0); logq=0.; logsurvival=0.
    for seed in (0,1):
        for bits in product((0,1),repeat=4):
            prob=F(1,2)
            factor=F(1)
            qs=[]
            for j,y0 in enumerate(bits):
                q0=F((1+seed+j+sum(bits[:j]))%8+1,10)
                if with_one and j==2 and seed==1:q0=F(1)
                qs.append(q0)
                prob*=q0 if y0 else 1-q0
                factor*=0 if y0 or q0==1 else F(1)/(1-q0)
            mass+=prob
            eM+=prob*factor
            if not any(bits) and prob:
                selected+=prob
                logq+=float(prob)*sum(-log(q) for q in qs)
                logsurvival+=float(prob)*sum(-log(1-q) for q in qs)
    assert mass==1 and eM<=1 and selected>0
    assert logsurvival<=-float(selected)*log(selected)+1e-12
    assert logq+1e-12>=-4*float(selected)*log(1-float(selected)**.25)
p=F(19,20); m=7; z=F(251,100)
assert 2*z-1>4 and (2*z-1)*z**(m-1)<=1024
lo=F(992699168020,10**12); hi=lo+F(1,10**12)
assert lo**m<p<hi**m
def raised(x):
    # With x=p^(1/m), this is exp(20 times the bound in A20).
    return ((p/(1-x))**19*(1-p))**m
assert 2**45<4027*10**10 and 4028*10**10<2**46
assert (4027*10**10)**20 < raised(lo) < raised(hi) < (4028*10**10)**20
entropy=m*(-float(p)*log(1-float(p)**(1/m))+float(p)*log(p)+float(1-p)*log(1-p))
assert 31.32684<entropy<31.32685 and 45<entropy/log(2)<46
print('A20 entropy, equivalent bit lower bound',entropy,entropy/log(2))
print('Autonomous trigger A1-A8: finite checks passed')
