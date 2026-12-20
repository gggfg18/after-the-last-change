"""Check square-root readout energy and the bounded-interface estimates of I1-I5."""
import numpy as np
from scipy.special import softmax
rng=np.random.default_rng(3918)
def random_h(d):
    a=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
    return (a+a.conj().T)/(4*np.sqrt(d))
def opnorm(a):return np.max(abs(np.linalg.eigvalsh(a)))
def wave(a,e,w):
    return abs(a)**2*w[None,:]
def spectral(P,e,w):
    X=e[:,None]-e[None,:]
    W=sum(wave(p,e,w) for p in P)
    B=np.sum(W*X*X)
    mean=np.sum(W*X)
    assert abs(np.sum(W*X*np.tanh(X/2))-mean)<1e-10
    return W,X,B,mean
for j in range(128):
    nr=rng.integers(2,6)
    ns=rng.integers(2,6)
    n=nr*ns
    beta=10**rng.uniform(-1.,.7)
    V=beta*random_h(n)
    H=np.kron(np.eye(nr),beta*random_h(ns))+V
    e,U=np.linalg.eigh(H)
    w=softmax(-e)
    R=np.eye(nr) if j%2 else softmax(rng.normal(size=(nr,nr))*6,axis=0)
    kraus=lambda r:U.conj().T@np.kron(np.diag(r),np.eye(ns))@U
    P=[kraus(a) for a in R]
    K=[kraus(np.sqrt(a)) for a in R]
    A,X,B,ma=spectral(P,e,w)
    W,_,_,cost=spectral(K,e,w)
    assert B<=4*opnorm(V)**2+1.e-10 and -1e-10<cost<=2*opnorm(V)+1.e-10
    post=sum(k@np.diag(w)@k for k in K)
    assert abs(cost-e@(post.diagonal().real-w))<1.e-10
    success=sum(np.trace((np.sqrt(w[:,None]*w[None,:])*p)@p).real for p in P)
    err=max(0.,1-success)
    dist=sum(np.sum(wave(p-k,e,w)) for p,k in zip(P,K))
    assert dist<=2*err+1e-10
    for L in (1.,2.,8.,16.):
        outside=np.sum(A[abs(X)>L])
        assert np.sqrt(outside)<=np.sqrt(2*err)+np.sqrt(max(cost,0)/(np.tanh(.5)*L))+1.e-10
    for t in (.25,3.,100.):
        moved=[np.exp(1j*X*t)*p for p in P]
        assert abs(spectral(moved,e,w)[2]-B)<1.e-10
# One-site couplings of bounded strength. Only the terms touching site 0 matter.
for n in range(2,8):
    I=np.eye(2**(n-2))
    local=np.kron(random_h(4),I)
    diff=np.kron(np.eye(2),random_h(2**(n-1)))
    P=np.kron(np.diag([1.,0.]),np.eye(2**(n-1)))
    assert np.max(abs(diff@P-P@diff))<1.e-12
    assert opnorm(1j*((local+diff)@P-P@(local+diff)))<=2*opnorm(local)+1.e-10
print('I: 128 Gibbs systems, 512 spectral cutoffs, 384 rotations, 6 lattice sizes OK.')
