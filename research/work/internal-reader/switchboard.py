"""Verify the finite ladder proof G1–G7 from projections and spectral decompositions."""
import numpy as np
from numpy.linalg import norm
from math import pi,sqrt
def costs(n):
    k=np.arange(1,n*2,2)
    nu=(n*np.sin(pi*k/(2*n)))**(-2)
    c=np.r_[pi/2,k*pi/n+pi/2-pi*nu.cumsum()]
    return k,nu,c
for n in range(1,13):
    m=2*n
    P=np.diag(np.arange(m)<n).astype(complex)
    Q=np.eye(m)-P
    Z=P-Q
    V=np.roll(np.eye(m),1,axis=0)
    f=np.fft.fft(np.eye(m))/sqrt(m)
    Om=np.ones(m)/sqrt(m)
    k,nu,c=costs(n)
    probs=np.abs(f@Z@Om)**2
    assert norm(probs[k]-nu)<1e-11 and norm(probs[::2])<1e-11
    v=P@V@Q@Om
    vs=np.column_stack([np.linalg.matrix_power(V,j)@v for j in range(m)])
    assert norm(vs.conj().T@vs-np.eye(m)/m)<1e-12
    for j in range(n+1):
        shift=0 if j==0 else 2*j-1
        h=pi/n*((np.arange(m)+shift)%m)
        U=f.conj().T@np.diag(np.exp(-1j*h))@f
        assert norm(U-np.exp(-1j*shift*pi/n)*V)<1e-10
        H=f.conj().T@np.diag(h)@f
        assert abs(np.vdot(P@Om,H@P@Om)+np.vdot(Q@Om,H@Q@Om)-c[j])<1e-11
    # Mixed stationary input on two copies with different offsets.
    UU=np.kron(np.diag([1,np.exp(-1j*pi/n)]),V)
    PP=[np.kron(np.eye(2),A) for A in (Q,P)]
    start=np.kron(np.diag(np.sqrt([.27,.73])),Om[:,None])
    nodes={(j,):R@start for j,R in enumerate(PP)}
    for _ in range(n):
        nodes={k+(i,):R@UU@x for k,x in nodes.items() for i,R in enumerate(PP)}
    keep=[]
    for word,X in nodes.items():
        good=sum(s!=t for s,t in zip(word,word[1:]))==1
        assert abs(norm(X)**2-good/m)<1e-12
        if good:keep.append(X)
    assert len(keep)==m
    for i in range(m):
        for j in range(i):assert norm(keep[i].conj().T@keep[j])<1e-12
for n in [2,3,8,10,32,100,512,1000,10000,100000,1000000]:
    k,nu,c=costs(n)
    j=c.argmin()
    assert abs(nu.sum()-1)<1e-8
    if n<600:
        for off in [0.,.345,1.,3.,6.]:
            assert off/2+np.dot(nu,(off+pi*k/n)%(2*pi))/2>=c.min()-1e-8
    print(n,j,n*c.min(),n*c.min()/sqrt(8*n))
assert abs(n*c.min()/sqrt(8*n)-1)<.002
print('G: branches, mixed-state supports, exact construction, asymptotics OK')
