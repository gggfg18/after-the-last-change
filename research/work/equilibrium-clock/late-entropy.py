"""Check entropy comparison by scalar integration of positive parts for noncommuting finite states."""
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigvalsh
from scipy.special import entr
rng=np.random.default_rng(305)
def state(d):
    x=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
    a=x@x.conj().T+np.eye(d)*.3
    return a/a.trace().real
def plus(x):return np.maximum(0,np.linalg.eigvalsh(x)).sum()
def logm(s):
    w,x=np.linalg.eigh(s)
    return (x*np.log(w))@x.conj().T
def D(r,s):return np.trace(r@(logm(r)-logm(s))).real
def integ(r,s):
    vals=eigvalsh(r,s)
    pts=np.sort(np.r_[1.,vals])
    ans=0
    for a,b in zip(pts[:-1],pts[1:]):
        if b-a<1e-13:continue
        f=(lambda x:plus(r-x*s)/x) if a>=1 else (lambda x:plus(x*s-r)/x)
        ans+=quad(f,a,b,epsabs=1e-10)[0]
    return ans
def reduced(r,n):
    m=r.shape[0]//n
    return np.einsum('iaja->ij',r.reshape(n,m,n,m))
def trace1(x):return abs(np.linalg.eigvalsh(x)).sum()
if __name__=='__main__':
    for j in range(10):
        r,s=state(8),state(8)
        before=10.
        for n in [8,4,2,1]:
            a,b=reduced(r,n),reduced(s,n)
            x=D(a,b)
            assert x<before+1e-11 and abs(x-integ(a,b))<1e-9
            before=x
        # Model a tail with two matrix blocks. Field reset may differ per block.
        n=4
        total=state(n*2)
        tau=np.diag(np.exp(-np.arange(n)*.5))
        tau/=tau.trace()
        sigma=reduced(total,n)*np.kron(np.eye(2),np.ones((2,2)))
        s1,s2=state(2),state(2)
        lift=lambda a:np.kron(a*np.array([1,1,0,0]),s1)+np.kron(a*np.array([0,0,1,1]),s2)
        bars=np.diag(sigma.diagonal())
        assert abs(D(sigma,tau)-D(sigma,bars)-D(bars,tau))<1e-11
        assert abs(D(lift(sigma),lift(tau))-D(sigma,tau))<1e-11
        for h in np.linspace(0,30,37):
            t=np.exp(1j*np.arange(n)*h)
            U=np.repeat(t,2)
            c=trace1(U[:,None]*total*U.conj()-total)
            v=trace1(t[:,None]*sigma*t.conj()-sigma)
            assert v-1e-10<=c<=v+2*trace1(total-lift(sigma))+1e-10
    j=np.arange(1,2001,dtype=float)
    p=1/(1+j)**2
    cost=p*(j*j+3)+ (1-p)*(-np.log1p(-np.exp(-j*j-3)))-entr(p)-entr(1-p)
    assert np.all(cost[-500:]>.99)
    print('F: 40 entropy integrals, 10 block lifts, 370 norm bounds, 2000 independent-bit terms OK.')
