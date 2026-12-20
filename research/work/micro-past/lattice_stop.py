"""Finite checks for B2-B9. No simulation assumes a compactly supported limit follows from rounding."""
import math as m
import numpy as np
from numpy.linalg import norm
from scipy.linalg import expm
from numpy.polynomial.legendre import leggauss

# B3: a finite chain containing noncommuting bonds and on-site terms.
I = np.eye(2, dtype=complex)
X = np.array([[0,1],[1,0]],dtype=complex)
Z = np.diag([1.,-1.])
N = 5
def ops(*sites):
    out = np.ones((1,1))
    mapping = dict(sites)
    for j in range(N):
        out = np.kron(out,mapping.get(j,I))
    return out
ham = sum(.3 * ops((i,X)) for i in range(N))
ham += sum(.4 * ops((i,Z),(i+1,Z)) for i in range(N-1))
J = 1.1
A = ops((2,Z))
B = A.copy()
for n in range(1,18):
    B = 1j*(ham@B-B@ham)
    assert norm(B,2) <= (2*J)**n * m.factorial(n)
    assert norm(B-B.T.conj(),2)<1.e-10*max(1.,norm(B,2))
print('17 finite-chain nested commutators bounded.')

# B5: directly evaluate the witness schedule for a single-spin precession.
# F=cos(2t), h=pi/2, so f=-cos(2t), d=1, M_n=2^n n!.
Nmax = 0
for T in (.02,.08,.19,.3,.37):
    k,total=0,0.
    while total<=T:
        k+=1
        total+=1/(m.e*2*k)
    threshold=m.exp(-k)
    sampling=[T]
    for j in range(1,k):
        v=min(.1/j,m.exp(j-k)/(4*j*(j+1)))
        bound=.5*m.exp(j-k)*2**j*m.factorial(j)*(v/2)**j
        threshold=min(threshold,bound)
        sampling.extend(T+i*v for i in range(1,j+1))
    assert max(abs(m.cos(2*t)) for t in sampling)>=threshold>0
    assert max(sampling)<=T+.1+1e-13
    Nmax=max(k,Nmax)
print('5 quantitative B5 schedules. Maximum required N:',Nmax)

# B6: a FINITE compact time profile, before passing to the infinite product.
# On the Fourier side the cosine integral is cut at 128; the sinc-product
# tail is bounded analytically. Quadrature tests below are not interval proofs.
j=np.arange(1,65)
q,p=1.5,2.
d=1/(j*np.log(m.e+j)**q)
T=d.sum()
bins=128
tail=np.min(np.cumprod((2/(bins*d))**2)*bins/(2*j-1))
assert tail<2e-14
n=np.arange(bins)
a,A=.02,.07
b=np.exp(-A*(n+1)/np.log(m.e+n+1)**p)
c=np.sqrt(1-b*b)
assert A>3*a
def quadrature(order):
    x,w=leggauss(order)
    omega=n[:,None]+(1+x[None,:])/2
    fg=np.prod(np.sinc(omega[...,None]*d/(2*m.pi))**2,axis=-1)*w[None,:]/2
    return omega,fg
omega,fg=quadrature(64)
omega0,fg0=quadrature(40)
assert fg.sum()>1
u=fg/fg.sum()
zet=(u/b[:,None]**2).sum()
mu=u/b[:,None]**2/zet
assert abs(mu.sum()-1)<1e-14 and zet>1
def mass(t):
    return (np.sin(omega*t/2)**2*b[:,None]**2*mu).sum()
late=T+np.linspace(.01,3.,20)
assert mass(0)==0 and abs(mass(T/4)-.5/zet)>.01
for t in late:
    g=(np.cos(omega*t)*fg).sum()
    g0=(np.cos(omega0*t)*fg0).sum()
    assert abs(g-g0)<1e-13 and abs(g)<1e-13
    assert abs(mass(t)-.5/zet)<1e-13
fixed=[np.sum(np.sin(omega[0]*t/2)**2*u[0])/zet for t in late]
assert np.ptp(fixed)>.01
print('B6 finite product of 64 factors. Frequency-tail bound %.4g; 20 late dates.'%tail)
print('B9 central occupation %.8f, variation in first row %.8f (finite numerical proxy).'%(.5/zet,np.ptp(fixed)))

# B7-B8: evolve the active block by the matrix exponential, without
# using the probability formula under test. Verify the spectral gap.
count=0
for k in (0,1,2,7,34,88,126):
    for z in (0,.25,.5,.75,.999):
        w=k+z
        L=w*np.array([[0.,b[k]/2],[b[k]/2,c[k]]])
        assert abs(np.ptp(np.linalg.eigvalsh(L))-w)<1e-12
        for t in (0.,.1,.8,T,T+3):
            y=expm(-1j*t*L)[:,0]
            assert abs(abs(y[1])**2-b[k]**2*m.sin(w*t/2)**2)<1e-12
            count+=1
print(count,'two-state block matrix-exponential checks passed.')
