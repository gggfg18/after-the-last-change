"""Finite checks of G. Do not infer an infinite limit from the arrays."""
import numpy as np
from scipy.linalg import block_diag
from math import pi
rng=np.random.default_rng(1616)
def x(n,m):return rng.normal(size=(n,m))+1j*rng.normal(size=(n,m))
def close(a,b,tol=2e-10):np.testing.assert_allclose(a,b,atol=tol,rtol=tol)
norm=np.linalg.norm
for _ in range(48):
    n=8
    U=np.diag(np.exp(-1j*rng.uniform(-pi,pi,n)))
    B=np.linalg.qr(x(n,n))[0]
    P=B[:,:5]@B[:,:5].conj().T
    T=P@U; X=np.zeros_like(U);a=np.eye(n);z=a
    for j in range(1,76):
        a=U.conj().T@a;z=z@T;X+=a@z/75
    assert norm(U@X-X@T,2)<=2/75+1e-12
    psi=B[:,5]
    close(P@psi,0)
    v=psi.copy();R=0;J=np.eye(n)
    for j in range(1,45):
        J=U@J;W=J.conj().T@P@J
        v=W@v;R+=norm(psi-W@psi)**2
        assert norm(v-psi)**2<=R+1e-12
        close(J@v,np.linalg.matrix_power(T,j)@psi)
print("G1-G3: 48 contractions, 2112 noncommuting projection prefixes.")
# Uniform energy on [0,1], g=exp(-it/2)sinc(t/2). Work in Gram coefficients.
for delta in [.3,1,4]:
    for T in [40,80,160,320]:
        t=np.r_[0.,T,T+np.cumsum(delta+rng.exponential(.4,96))]
        d=t[None,:]-t[:,None]
        G=np.sinc(d/(2*pi))*np.exp(1j*d/2)
        v=np.zeros(len(t),complex);v[0]=1
        for j in range(1,len(t)):v[j]=-G[j]@v
        w=v.copy();w[0]=0
        assert np.vdot(w,G@w).real<=sum(abs(G[1:,0])**2)+1e-10
        assert sum(abs(G[1:,0])**2)<=4*(1/T**2+1/(delta*T))
print("G3-G4: 12 nonperiodic separated schedules, exact characteristic functions.")
for k in [2,3,5]:
    for _ in range(12):
        q=np.linalg.qr(x(5*k,k))[0].reshape(5,k,k)
        G=np.array([z.conj().T@z for z in q])
        close(G.sum(axis=0),np.eye(k))
        exact=0;read=0;other=0
        for i,V in enumerate(q):
            L,s,R=np.linalg.svd(V)
            rec=R.conj().T@L.conj().T
            exact+=np.sum(s)**2/k**2
            read+=abs(np.trace(rec@V))**2/k**2
            ops=np.linalg.qr(x(k*3,k))[0].reshape(3,k,k)
            other+=sum(abs(np.trace(A@V))**2 for A in ops)/k**2
        close(read,exact)
        assert other<=exact+1e-12 and exact<=1+1e-12
for a in np.linspace(0,1,17):
    close((a+a+4*(1-a))/4,1-a/2)
print("G5-G9: 36 normalized quantum codes, polar recovery and 17 shifted bands.")
