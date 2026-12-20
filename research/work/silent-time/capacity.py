"""Finite matrices for Y2 and Y3. No numerical-rank choice is used in the proof."""
from math import floor,pi,log,exp
import numpy as np
from numpy.linalg import norm
for N in (16,23):
    # Two independent sums give a smooth, finite midpoint spectrum.
    grid=4*(N+1)
    p=np.ones(grid)/grid
    for j in range(3):p=np.convolve(p,np.ones(grid)/grid)
    H=2*pi*np.arange(len(p))/grid
    a=np.sqrt(p)
    def U(t,y):return np.exp(-1j*t*H)*y
    def P(y):return a*(a@y)
    def B(y):
        w=U(1,y-P(y))
        return P(U(1,P(y)))+w-P(w)
    X=U(1,a)
    assert norm(P(X))<1e-12
    v=[X]
    for _ in range(N-1):v.append(B(v[-1]))
    for m in [1,2,3,6]:
        L=N*m
        z=np.column_stack([U(i/m,X) for i in range(L)])
        y=np.column_stack([U((i%m)/m,v[i//m]) for i in range(L)])
        # Only the finite overlap tests used in Y2 are needed for these checks.
        eps=0
        for j in range(m):
            init=U(j/m,X);w=init
            for k in range(N):
                eps=max(eps,.5*(1-U(k,init).conj()@w).real)
                w=B(w)
        D=y.conj().T@y
        assert np.linalg.eigvalsh(D).max()<m+1e-9
        delta=np.arange(L)[None,:]-np.arange(L)[:,None]
        K=np.where(abs(delta)<m,z.conj().T@z,0)
        assert norm(D-K,'fro')**2<=64*m*L*eps+1e-8
        g=np.zeros(L,dtype=complex)
        for h in range(1-m,m):g[h]=X.conj()@U(h/m,X)
        A=g[delta]
        assert norm((A-K)[m-1:L-m+1,:])<1e-10
        vals=np.fft.fft(g)
        assert np.median(abs(vals))>=4096.**(-m)
        assert norm(np.sort(vals.real)-np.linalg.eigvalsh(A))<1e-9
        print("N, m, largest tested error, near-band squared error",N,m,eps,norm(K-D,'fro')**2)
for m in range(1,200):
    assert 100*m*exp(-(40-2*log(4096))*m)<1/8
    assert log(2*m-1)+(2*m-2)*log(12*exp(1))-m*log(4096)<0
assert (1-2/exp(1))**2>=40/640
print("Y1–Y5 checks passed")
