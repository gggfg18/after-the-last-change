"""Finite checks for thin spectra and collective age readouts, not simulations of infinite limits."""
import numpy as np
from scipy.linalg import sqrtm
from math import pi,sqrt,log,log2,floor
rng=np.random.default_rng(7030)
for d in [8,10,12,16]:
    j=np.arange(1,d+1)
    b=.25/np.sqrt(j)
    a=np.arange(2**d)
    digits=((a[:,None]>>(d-j))%2)
    law=np.prod(.5+(2*digits-1)*b,axis=1)
    assert abs(law.sum()-1)<1e-12
    psi=np.sqrt(law)
    for z in [1,d//2,d]:
        t=2**(z-1)
        p=law@np.exp(-2j*pi*t*a/(2**d))
        assert abs(p)+1e-11>=4*abs(b[z-1])/pi
    unif=np.ones(2**d)/2**(d/2)
    dot=psi@unif
    y=(unif-dot*psi)/sqrt(1-dot*dot)
    def align(x):
        return x+(dot-1)*((psi@x)*psi+(y@x)*y)+sqrt(1-dot*dot)*((psi@x)*y-(y@x)*psi)
    assert np.linalg.norm(align(psi)-unif)<1e-11
    for t in (1.1,3.15,6.5):
        phase=np.exp(-2j*pi*t*a/(2**d))
        assert np.linalg.norm(align(phase*psi)-phase*unif)<=2*np.linalg.norm(psi-unif)+1e-10
# Check random-boundary coverage for the digit selector S2-S4
for v in [40,800,8012,90573]:
    w=v**.25
    r=np.arange(5000)/5000
    i=np.floor(np.sqrt(v)-r)
    l=np.floor((i+r)**2)
    e=np.floor((i+1+r)**2)
    risk=np.mean((v-l<=w)|(e-v<=w))
    assert risk <= sqrt(v+w+1)-sqrt(v-w)+.001
    print("S2 boundary probability",v,risk)
for j in range(2,21):
    assert abs(np.prod([1-1/i for i in range(2,j+1)])-1/j)<1e-12
# display bounds on a sparse digit window
j=32;N=2**j;sub=rng.integers(0,N,j**4)
for z in [.00000006,.158255,pi/6]:
    exact=np.expm1(-2j*pi*N*z)/(N*np.expm1(-2j*pi*z))
    mean=np.exp(-2j*pi*z*sub).mean()
    assert abs(exact-mean)<1/j
# Verify M5 compression against a physical basis
for rows in [7,9,13]:
    times=np.linspace(11,89,rows)
    omega=rng.random(29)
    p=rng.dirichlet(np.ones(len(omega)))
    A=np.sqrt(p[:,None])*np.exp(-1j*omega[:,None]*times)
    G=A.conj().T@A
    lam,V=np.linalg.eigh(G)
    S=(V*np.sqrt(np.maximum(lam,0)))@V.conj().T
    assert np.linalg.norm(S.conj().T@S-G)<1e-10
    for i in range(rows-1):
        delta=np.diag([.5,-.5])
        def opt(X):
            B=X[:,i:i+2]
            return .5+.5*abs(np.linalg.eigvalsh(B@delta@B.conj().T)).sum()
        assert abs(opt(A)-opt(S))<1e-10
        assert abs(opt(A)-(.5+.5*sqrt(1-abs(G[i,i+1])**2)))<1e-9
for j in range(4,35):
    for b in range(2,j):
        assert abs(np.prod(1-1/np.arange(b,j))-(b-1)/(j-1))<1e-12
print("S3, S4, S5, M4 and M5 finite checks OK")
