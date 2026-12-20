"""Check E2-E8, with explicit vectors and channels up to 9 sites."""
from math import comb, exp, pi, floor
from itertools import combinations
import numpy as np
from scipy.stats import hypergeom
rng=np.random.default_rng(71)

def formula(n,j,u):
    return sum(comb(j,l)*comb(n-j,l)*u**l for l in range(min(n-j,j)+1))/comb(n,j)

def tv(C,p):
    M=np.sqrt(p[:,None]*p[None,:])*(1-C)
    v=np.linalg.eigvalsh(M)
    assert abs(v[-1]-.5*sum(abs(v)))<2.e-12
    return v[-1]
for n in range(2,10):
    for j in range(n//2+1):
        words=np.array([[int(i in w) for i in range(n)] for w in combinations(range(n),j)])
        d=len(words);p=np.full(d,1/d)
        l=np.sum(abs(words[:,None,:]-words[None,:,:]),axis=2)//2
        assert abs(np.mean(l)-j*(n-j)/n)<1e-12
        assert abs(np.var(l)-(j*(n-j)/n)**2/(n-1))<1e-12
        for u in [0.,.44,.95,1.]:
            C=u**l
            v=1-formula(n,j,u)
            assert v<=1-formula(n,n//2,u)+1e-12
            assert abs(tv(C,p)-v)<1e-12
            assert tv(C,rng.dirichlet(np.ones(d)))<=v+1e-12
            C=1-4*u*l/n
            assert np.linalg.eigvalsh(C)[0]>-1.e-12
            assert abs(tv(C,p)-4*u*j*(n-j)/n**2)<1e-12
        if j:
            U=rng.standard_normal((d,5))+1j*rng.standard_normal((d,5))
            U=U/np.linalg.norm(U,axis=1)[:,None]
            C=U@U.T.conj()
            eps=np.max(abs(1-C[l==1]))
            assert tv(C,rng.dirichlet(np.ones(d)))<=n*n*eps/8+1.e-12
            assert np.sum((1-C[l==1]).real)/d>=n*(1-abs(np.mean(C)).real)-1.e-10
            for theta in (pi/(n//2),.02):
                f=words[:,:n//2].sum(axis=1)
                C=np.cos(theta*(f[:,None]-f[None,:]))
                eps=1-np.cos(theta)
                assert np.max(abs(C[l==1]-1))<=eps+1e-12
                if n%2==0 and j==n//2:
                    p0=np.zeros(d);p0[0]=p0[-1]=.5
                    assert abs(tv(C,p0)-(1-np.cos(j*theta))/2)<1e-12
                    assert tv(C,p0)<=n*n*eps/8+1.e-12
    print('E2-E4, E8 checked n=',n)
A=np.array([[0.,0.],[1.,0.]])
def at(b,i,n):
    return np.kron(np.eye(2**i),np.kron(b,np.eye(2**(n-1-i))))
for n in range(2,8):
    p=.7;c=.41
    def kron(b):
        X=np.eye(1)
        for _ in range(n):X=np.kron(X,b)
        return X
    sig=(p*kron(np.array([[.5,c],[c,.5]]))+(1-p)*np.eye(2**n)/2**n)
    S=sum(at(A,i,n) for i in range(n))*2/n
    X=S.T@S
    assert abs(np.trace(sig@X)-(2/n+p*(2*c)**2*(1-1/n)))<1e-12
    for l in (2,3,4):
        assert np.trace(sig@np.linalg.matrix_power(X,l))>=np.trace(sig@X)**l-1.e-13
for n in (100,1000,10000):
    l=np.arange(n//2+1)
    p=hypergeom.pmf(l,n,n//2,n//2)
    for x in (1.,3.6,4.,9.21):
        D=1-p@((1-x/n)**l)
        assert abs(D-1+exp(-x/4)) < 5/n
        print(n,x,D)
print('E checks passed.')
