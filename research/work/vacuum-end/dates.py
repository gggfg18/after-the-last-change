"""Illustrate the uniform late-date scaling in sections 20 and 21.
Numerics are diagnostics, not a proof of the operator estimates."""
from math import exp,log,pi,sqrt
import numpy as np
from scipy.linalg import eigh
from readers import frequencies,bump,bound
a=3.
print('One-direction information bound in bits:', bound(a)**2/(4*(1-bound(a))*log(2)))
n=32768;L=64
x=np.arange(n)*L/n
u=np.fft.fftfreq(n,L/n)*2*pi
w=frequencies(u)
f=bump(x-2.3*np.arange(6)[:,None])
def gram(z,w):
    Z=np.fft.fft(z,axis=1)
    return ((Z*w)@Z.conj().T).real
M=gram(f,w*(1+u*u))
m,U=eigh(M)
R=U/np.sqrt(m)
def K(a):
    return R.T@gram(f/np.sinh(a+x),w)@R
c=4*gram(f*np.exp(-x),w)[0,0]/M[0,0]
def d(q):
    g=f[:1]*np.exp(-x)
    return 4*q*gram(g/(1-q*np.exp(-2*x)),w)[0,0]/M[0,0]
print('Leading d(q)/q',c)
for B in (4.,5.,6.,8.):
    q=exp(-2*B)
    slope=(d(1.0001*q)-d(.9999*q))/(.0002*q)
    assert slope>c/2 and abs(slope/c-1)<.002
    for eps in (.5,.2,.01,.0001):
        delta=3*eps;a=B-delta
        J=K(a);K2=K(B)
        diff=J-K2
        factor=4*delta*bound(a)/np.tanh(a)
        assert np.linalg.norm(diff,'fro')<=factor
        # Stable KL using eigenvalues of whitened covariance *difference*.
        vals=eigh(-diff,np.eye(len(K2))-K2,eigvals_only=True)
        kl=.5*sum(vals-np.log1p(vals))
        assert 0<kl<=factor**2/(4*(1-bound(a))**2)
        gap=d(exp(-2*a))-d(q)
        assert gap>=c*delta*q*.999999
        print(f'B={B:g} eps={eps:g} scaled covariance gap={gap/(delta*q):.9g}, scaled KL={kl/(delta*q)**2:.9g}')

