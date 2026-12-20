"""Checks for A,F,G. Inputs synthetic. Numerical tests supplement analytic bounds."""
from math import log,exp,pi,sqrt
from fractions import Fraction
import numpy as np
from scipy.linalg import expm
from scipy.stats import poisson
rng=np.random.default_rng(17391)
def entropy(probs):
    x=np.asarray(probs)
    assert x.min()>-1e-10
    q=x[x>1e-15]
    return -float(q@np.log(q))
def binary(p):
    return entropy([p,1-p])
def kl(p,q):
    return -entropy(p)-float(p@np.log(q))
def A():
    d=12
    star=.14
    K=np.arange(d)
    Z=sum(np.exp(-star*K))
    y=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
    x=y@y.conj().T;x=x/np.trace(x)
    def B(x,b):
        E=float(np.diag(x).real@K)
        F=(b*E-entropy(np.linalg.eigvalsh(x))+log(Z))/(b-star)
        assert F>=E-1e-10
        return F
    b=.4
    init=B(x,b)
    for j in range(150):
        k=b+.02
        assert B(x,k)<=B(x,b)+1e-10
        phases=np.exp(1j*rng.normal(size=d))
        q=np.exp(-k*K);q/=q.sum()
        mix=rng.uniform(.01,.16)
        new=(1-mix)*phases[:,None]*x*phases.conj()[None,:]+mix*np.diag(q)
        assert B(new,k)<=B(x,k)+1e-10
        b,x=k,new
        for cutoff in range(1,d):
            v=rng.normal(size=(d,5))+1j*rng.normal(size=(d,5))
            v=np.linalg.qr(v)[0]
            F=v@np.diag(rng.random(5))@v.conj().T
            lhs=sqrt(np.trace(F@x).real)
            rhs=sqrt(np.trace(F[:cutoff,:cutoff]).real)+sqrt(np.trace(x[cutoff:,cutoff:]).real)
            assert lhs<=rhs+1e-10
    print(f'A1, A3: 1650 projections, 150 channel pairs. Budget {init:.6f} -> {B(x,b):.6f}')
def F():
    # Sampled gap stream with geometric skipping and a stationary geometric mark.
    z=np.arange(1,110,dtype=float)
    sigma=2.**(-z)
    rho=sigma*np.where(z==1,.3,1.7)
    a=1.67
    grid=sorted(set(z.tolist()+list(z/a)+list(z*a)))
    total=0.
    for u,v in zip(grid,grid[1:]):
        mid=sqrt(u*v)
        total+=log(v/u)*rho[(z>=mid/a)&(z<=a*mid)].sum()
    assert abs(total-2*log(a))<1e-12
    assert total<=1.7*2*log(a)
    n=1000000
    marks=1/rng.random(n)
    t=np.arange(n)+rng.random()
    ok=((marks>=t/2)&(marks<=t*2))
    pred=1.5*np.sum(1/t[2:])
    assert abs(ok[2:].sum()-pred)<6*sqrt(pred)
    print('F1 integral %.7f. F3 Pareto illustration: %d hits after time 2, expectation %.5f'%(total,ok[2:].sum(),pred))
def G():
    # Irreversible biased cycle, stationary uniform. Recovery from labels in the mixed states.
    n=75;Q=-np.eye(n)+np.roll(np.eye(n),1,axis=1)
    Q+=.1*Q.T
    sig=np.ones(n)/n
    initial=np.eye(1,n)[0]
    X=expm(Q)[0]
    def advance(x,s):
        result=x@expm(s*Q)
        assert result.min()>-1e-12
        return result
    def build(base,g,k,m):
        x=X.copy()
        rewards=0.
        for layer in range(m):
            pos=[0.]
            for _ in range(k-1):pos.append(g*(pos[-1]+1))
            raw=np.array([advance(x,u*base**layer) for u in pos])
            y=raw.mean(axis=0)
            chi=entropy(y)-np.mean([entropy(z) for z in raw])
            success=raw.max(axis=0).sum()/k
            Ik=log(k)-binary(success)-(1-success)*log(k-1)
            assert Ik<=chi+1e-10
            assert abs(chi+kl(y,sig)-np.mean([kl(z,sig) for z in raw]))<1e-10
            assert chi<=kl(x,sig)-kl(y,sig)+1e-9
            rewards+=chi
            x=y
        assert kl(initial,sig)+1e-8>rewards
        return rewards
    c=build(7,2,3,3)
    for j in range(2,16):
        step=advance(X,2.)
        V=X.copy();raw=[X]
        for a in range(2,j+1):
            raw.append(advance(raw[-1],2.))
            L=advance(V,2.)
            W=X/a+(1-1/a)*L
            np.testing.assert_allclose(W,np.mean(raw,axis=0),atol=1e-12)
            p=1-np.minimum(X/a,L*(1-1/a)).sum()
            inc=max(0,binary(1/a)-binary(p))
            assert kl(X,sig)-kl(W,sig)+1e-10>=(1-1/a)*(kl(X,sig)-kl(V,sig))+inc
            V=W
        assert abs(sum(i*binary(1/i) for i in range(2,j+1))/j-log(j))<1e-10
    # Exact comparison of the binary information constant for twofold relative accuracy.
    print('G1-G3, finite stochastic cycle: total extractable increments %.8f, log n %.8f'%(c,log(n)))
    for r in [100,10000,100000000]:
        v=log(r+2)
        t=np.geomspace(1,r,100)
        fail=poisson.cdf(np.ceil(.5*v*t)-1,v*t)+poisson.sf(np.floor(1.5*v*t),v*t)
        assert np.max(fail)<=4/v
        print('G2 ring: R=%d tail example %.8f, log size / log R %.5f'%(r,np.max(fail),log(np.ceil(2*v*(r+1)))/log(r)))
if __name__=='__main__':
    A();F();G()
