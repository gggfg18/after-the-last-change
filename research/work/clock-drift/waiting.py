"""Independent numerical checks of W1-W6. This script is not the proof."""
import math as m
from scipy.stats import poisson
import numpy as np
ph=(1+m.sqrt(5))/2
def bound(x,err,L=1.):
    x=abs(x)
    a=min(1.,L*x)
    # For fixed j minimize at a kink in i, rounded to either integer.
    jmax=int(a/err)+1
    for j in range(-jmax,jmax+1):
        h=x-j*ph
        a=min(a,*(err*(abs(j)+abs(i))+L*abs(h-i) for i in (0,m.floor(h),m.ceil(h))))
    return a
def brute(x,err,L=1.):
    n=int(1/err)+1
    i,j=np.ogrid[-n:n+1,-n:n+1]
    return min(1.,np.min((abs(i)+abs(j))*err+L*abs(x-j*ph-i)))
for err in (.01,.02,.05,.075,.1,.25):
    for L in (.25,1.,3.7):
        for h in (0,.007,.25,.5,.875,1,1.25,ph,m.pi,5.81,98.2):
            assert abs(brute(h,err,L)-bound(h,err,L))<2e-13
            assert bound(h,err,L)<=min(1.,L*h,h*err/ph+4*m.sqrt(L*err))+1e-12
        assert abs(bound(1,err,L)-err)<1e-12
        assert abs(bound(ph,err,L)-err)<1e-12
for e in (.00001,.001,.01,.1,.3,1):
    a,b=1,1
    while b<m.sqrt(1/e):a,b=b,a+b
    amp=1/(m.pi*b)
    assert amp*abs(m.sin(m.pi*b*ph))<=e+1e-13
    assert amp>=m.sqrt(e)/(2*m.pi)
    assert amp<=bound(1/(2*b),e)+1e-13
for x in (.002,.04,.3,1.01,1.4,2.7,9.366,-.25):
    for y in (.06,.45,1,ph,2,3.14,-1.8):
        assert bound(x+y,.015)<=bound(x,.015)+bound(y,.015)+1e-13
print('W2-W3 checks passed',[(e,bound(.5,e)) for e in (.01,.03,.1)])
def tv(t,h):
    b=m.floor(h/m.log1p(h/t))
    return poisson.cdf(b,t)-poisson.cdf(b,t+h)
for c in [.1,.5,1,2,3,5,8]:
    for t in (1,10,100,1e3,1e4,1e6,1e8):
        h=c*m.sqrt(t)
        z=tv(t,h)
        rho=m.exp(-.5*(m.sqrt(t+h)-m.sqrt(t))**2)
        assert 1-rho-1e-10<=z<=m.sqrt(1-rho*rho)+1e-10
        if t<2000:
            k=np.arange(0,int(2*(t+h)+200))
            assert abs(z-.5*sum(abs(poisson.pmf(k,t)-poisson.pmf(k,t+h))))<2e-12
    assert abs(z-m.erf(c/(2*m.sqrt(2))))<1e-4
for n in range(1,17):
    t=4**n
    for h in (1,2*m.sqrt(t),t):
        assert 0<=tv(t,h)<=min(1,h/(2*m.sqrt(t)))+1e-10
    print('W5',t, *(round((1+tv(t,h))/2,9) for h in (1,2*m.sqrt(t),t)))
# W6 random density matrices
r=np.random.default_rng(341)
for n in (2,3,12,40):
    for _ in range(8):
        M=r.standard_normal((n,n))+1j*r.standard_normal((n,n))
        rho=M@M.conj().T
        rho=rho/rho.trace().real
        k=int(r.integers(1,n))
        diff=rho.copy()
        diff[:k,:k]=0
        p=rho.diagonal().real[k:].sum()
        assert np.linalg.norm(diff,ord='nuc')<=p+2*m.sqrt(p*(1-p))+1e-14
        assert p<=np.dot(rho.diagonal().real,np.arange(n))/k+1e-14
print('Waiting checks passed.')
from scipy.special import gammainc
from scipy.integrate import quad
from scipy.optimize import brentq
def exact(T,W,r):
    k=np.arange(int(T+W+100+15*m.sqrt(T+W)))
    h=2*r
    l=np.zeros_like(k,dtype=float)
    l[1:]=h/np.expm1(h/k[1:])
    l=np.clip(l,T,T+W-h)
    def mass(left,right):
        return np.sum(gammainc(k+1,right)-gammainc(k+1,left))/W
    return mass(l,l+h),mass(np.clip(k-r,T,T+W),np.clip(k+r,T,T+W))
for T,W,r in [(0,2,.5),(0,4,1),(7,20,1.3),(15,72,7),(100,54,1),(0,100,1)]:
    h=2*r
    cutoff=lambda t:h/m.log1p(h/t) if t else 0.
    a,b=T,T+W-h
    xs=[brentq(lambda x: cutoff(x)-k,a,b) for k in range(int(cutoff(a))+1,m.ceil(cutoff(b)))]
    v=quad(lambda x: tv(x,h),a,b,points=xs,limit=len(xs)+100,epsabs=1e-10,epsrel=1e-10)[0]
    opt,naive=exact(T,W,r)
    assert abs(opt-(v+h)/W)<5e-12 and opt>=naive-1e-13
    print('W18',T,W,r,opt,naive,(h+v)/W)
for W in (16,64,256,1024,4096,16384,65536,262144):
    opt,naive=exact(0,W,1)
    est=2*m.sqrt(2/(m.pi*W))
    assert abs(naive-est)<5/W and abs(opt-est)<5/W
    print('W16',W,opt,naive,est)
