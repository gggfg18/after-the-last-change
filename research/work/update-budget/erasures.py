"""Explicit finite checks for E1--E7. The arguments in the note handle the limits."""
from itertools import product
from math import exp, floor, log, prod
import numpy as np

def check_permutation(mapping, dimensions, microstate_counts):
    physical = {(a,j,k) for j,n in enumerate(microstate_counts)
                for k in range(n) for a in range(dimensions)}
    assert len(mapping)==len(physical)
    assert set(mapping.keys()) == set(mapping.values()) == physical
    assert all(abs(i[1]-o[1])<=1 for i,o in mapping.items())

def without_work_bit(d,N,w):
    g=[(d-1)**j for j in range(N+1)]
    # At each edge match lower failures to upper blank outputs in both directions.
    perm={(0,0,0):(0,0,0)}
    for j in range(N):
        for k in range(g[j]):
            for a in range(1,d):
                x=(a,j,k)
                y=(0,j+1,k*(d-1)+a-1)
                perm[x]=y
                perm[y]=x
    for k in range(g[N]):
        for a in range(1,d):
            perm[a,N,k]=(a,N,k)
    check_permutation(perm,d,g)
    Z=sum(exp(-j*w)*n for j,n in enumerate(g))
    err=sum(exp(-x[1]*w) for x,y in perm.items() if y[0]!=0)/(d*Z)
    ptop=exp(-N*w)*g[N]/Z
    cmp=(d-1)/d*(exp(-w)+(1-exp(-w))*ptop)
    limiting=max(1-exp(w)/d,(d-1)*exp(-w)/d)
    assert abs(err-cmp)<3e-12 and err+3e-12>=limiting
    return err,limiting

def with_spare(d,D,r,N,w):
    assert r<D
    m=r*d
    g=[m**j for j in range(N+1)]
    perm={}
    # Input numbers <m are occupied. 0 is the requested joint output.
    for j in range(N):
        for k in range(g[j]):
            for a in range(m):
                perm[a,j,k]=(0,j+1,m*k+a)
                perm[m,j+1,m*k+a]=(a+1,j,k)
    occupied=set(perm.values())
    for j in range(N+1):
        block=[(a,j,k) for a in range(D*d) for k in range(g[j])]
        src=[x for x in block if x not in perm]
        dst=[x for x in block if x not in occupied]
        assert len(src)==len(dst)
        perm.update(zip(src,dst))
    check_permutation(perm,D*d,g)
    assert all(y[0]==0 and y[1]==x[1]+1 for x,y in perm.items()
               if x[0]<m and x[1]<N)
    Z=sum(exp(-j*w)*n for j,n in enumerate(g))
    bad=sum(exp(-x[1]*w) for x,y in perm.items() if x[0]<m and y[0]!=0)/(m*Z)
    q=m*exp(-w)
    ptop=exp(-N*w)*g[N]/Z
    assert abs(ptop-q**N/sum(q**j for j in range(N+1)))<1e-12
    assert bad<=ptop+3e-12 and ptop<=q**N+1e-12
    return bad,ptop

def spectral_bounds(rng,d,D,H,w):
    # Work-banded complex unitaries formed by mixing clusters of nearby levels.
    K=len(H)
    m=d*D
    tau=np.exp(-H);tau/=tau.sum()
    U=np.zeros((K*m,K*m),complex)
    j=0
    while j<K:
        k=np.searchsorted(H,H[j]+w,side='right')
        n=(k-j)*m
        a=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        U[j*m:k*m,j*m:k*m]=np.linalg.qr(a)[0]
        j=k
    X=rng.normal(size=(D,D))+1j*rng.normal(size=(D,D))
    rho=X@X.conj().T;rho/=np.trace(rho)
    init=np.kron(np.diag(tau),np.kron(rho,np.eye(d)/d))
    final=U@init@U.conj().T
    Y=np.trace(final.reshape(K,m,K,m),axis1=0,axis2=2)
    x=np.linalg.eigvalsh(rho)
    y=np.linalg.eigvalsh(Y)
    assert y.min()+1e-12>=x.min()*exp(-w)/d
    assert y.max()-1e-12<=x.max()*exp(w)/d
    p=Y[::d,::d]
    assert np.linalg.eigvalsh(p).max()<=x.max()*exp(w)/d+1e-12
    assert abs(np.trace(Y)-1)<1e-12

def block_bound(d,D,energies,ws):
    # Capacity upper relaxation: all sources b may use all slots with
    # lambda <=lambda_b+h. Assign first to the most probable source states.
    L=len(energies)
    r=d**L/D
    assert r>1
    z=(1+r)/2
    h=sum(ws)
    H=sorted(sum(x) for x in product(*energies))
    A=len(H)
    assert H[0]==0
    Z=sum(exp(-x) for x in H)
    total=0;mass=0.
    for x in H:
        count=D*sum(t<=x+h for t in H)
        n=min(d**L,count-total)
        assert n>=0
        mass+=n*exp(-x)/(Z*d**L)
        total+=n
    M=lambda j:sum(x<=j*h for x in H)
    j=next(j for j in range(floor(log(A)/log(z))+1) if M(j+1)<z*M(j))
    actual=(M(j)-M(j+1)/r)*exp(-j*h)/Z
    simple=(1-z/r)/A*exp(-h*log(A)/log(z))
    assert 1-mass>=actual-1e-11 and actual>=simple-1e-11

def run():
    rng=np.random.default_rng(182547)
    for d in (2,3,4):
        for N in (1,3,5):
            for w in [0,.2,log(d-1),log(d),2]:
                without_work_bit(d,N,w)
    print("E2 d=2 N=32 w=ln 2; failure, infimum:",without_work_bit(2,32,log(2)))
    for d,D,r in [(2,2,1),(3,2,1),(2,3,2),(2,5,4),(3,4,3)]:
        for N in [1,2,3]:
            for eps in [.1,.01,.0001]:
                w=log(d*r)+1-log(eps)/N
                bad,top=with_spare(d,D,r,N,w)
                assert top<=eps
    print("E4 d=2 D=2 N=8 w=ln 4; actual joint failure, top:",
          with_spare(2,2,1,8,log(4)))
    for _ in range(50):
        d=int(rng.integers(2,5))
        D=int(rng.integers(1,7))
        H=np.sort(rng.uniform(0,5,size=4))
        spectral_bounds(rng,d,D,H,rng.uniform(.01,4))
        L=1
        while d**L<=D:L+=1
        energies=[np.r_[0.,rng.uniform(0,4,size=2)] for j in range(L)]
        block_bound(d,D,energies,rng.uniform(0,.6,size=L))
        block_bound(d,D,energies,[0.]*L)
    for d in [2,3]:
        for B in range(4):
            L=B+1
            T=rng.lognormal(size=100)
            chosen=sorted(set(n+int(np.argmin(T[n:n+L])) for n in range(len(T)-L+1)))
            assert max(np.diff([-1]+chosen))<=L
            assert sum(T[j] for j in chosen)<=sum(min(T[n:n+L]) for n in range(len(T)-L+1))+1e-10
            assert all(d**(j-i-1)<=d**B for i,j in zip([-1]+chosen,chosen))
    for d in [2,3,7]:
        assert len({((x-y)%d,y) for x,y in product(range(d),repeat=2)})==d*d
    for d in [2,3]:
        for n in [1,2,5,100,100000]:
            eps=.1/(n*(n+1))
            w=log((d-1)/eps)
            p=(d-1)*exp(-w)/(1+(d-1)*exp(-w))
            probs=np.array([1-p]+[p/(d-1)]*(d-1))
            entropy=-np.sum(probs*np.log(probs))
            assert p<=eps+1e-14 and entropy+1e-14>=-log(1-p)>=p-1e-14
            assert abs(entropy-(-p*log(p)-(1-p)*log(1-p)+p*log(d-1)))<1e-12
    for n in [3,8,12]:
        # A thermal ladder with ratio 1/2 and spacing ln(2d).
        m=2;w=log(2*m)
        mass=np.array([2.**(-j) for j in range(n+1)])
        mass/=mass.sum()
        assert np.dot(mass,np.arange(n+1))<=1.
        assert 1-mass[0]>=mass[0]*exp(-w)
    print("E1--E7: spectral, shell, permutation, interval and reversible-copy checks passed")

if __name__=='__main__':
    run()
