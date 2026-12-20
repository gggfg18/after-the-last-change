"""Finite tests of reread.md. No finite array establishes indefinite survival."""
import numpy as np
from itertools import product
from scipy.special import roots_legendre
pi=np.pi

def close(x,y,tol=3e-10):
    np.testing.assert_allclose(x,y,atol=tol,rtol=tol)

# Four words, with reading times chosen on each branch. Conjugate each
# two-outcome question by a rotation whose angle vanishes at late times.
def frame(t):
    c,s=np.cos(np.exp(-t)),np.sin(np.exp(-t))
    return np.kron(np.array([[c,-s],[s,c]]),np.eye(4))

def proj(t,mask):
    u=frame(t)
    return (u*np.r_[mask,1-mask])@u.T

psi=np.sqrt(np.r_[[.1,.2,.3,.4],np.zeros(4)])
leaves=0
dist=0
for seq in product([0,1],repeat=9):
    active=np.ones(4)
    actual=psi.copy()
    t0=1.5
    full=np.eye(8)
    t=t0
    for j,b in enumerate(seq):
        mask=((np.arange(4)+(sum(seq[:j])%3))%4>=2).astype(float)
        if b==0:mask=1-mask
        P=proj(t,mask)
        full=P@full
        actual=P@actual
        active*=mask
        t+=.1*b+.01*j
    close(actual,full@psi)
    for w in np.flatnonzero(active):
        col=np.eye(8)[:,w]
        assert np.linalg.norm(full@col-col)<=2*np.exp(-t0)
    dist+=.5*abs(np.dot(actual,actual)-active@psi[:4]**2)
    leaves+=1
assert dist<2*sum(np.sqrt(psi[:4]**2*np.exp(-t0)))
print("F1-F2: %d adaptive leaves, conditional path checks passed"%leaves)

# Riesz products on a Fourier grid. Enumerate all signed digits and compare
# with direct sampling. Then check the first-return convolution recurrence.
q=4**np.arange(1,7)
a=1/np.sqrt(np.arange(1,len(q)+1))
N=16384
theta=np.arange(N)*2*pi/N
w=np.prod(1+a[:,None]*np.cos(q[:,None]*theta),axis=0)/N
r=np.zeros(N)
for digs in product([-1,0,1],repeat=len(q)):
    n=q@digs
    assert r[n]==0
    r[n]=np.prod((a/2)**np.abs(digs))
close(np.fft.fft(w),r)
for b in (0,3,17,100):
    c=[]
    for n in range(1,501):
        c.append(r[n+b]-np.dot(c,r[1:n][::-1]))
    p=np.cumsum(np.array(c)**2)
    assert np.all((0<=p)&(p<1+1e-10))
    v=np.sqrt(w).astype(complex)*np.exp(-1j*b*theta)
    step=np.exp(-1j*theta)
    for k in range(24):
        v*=step
        x=np.sqrt(w)@v
        close(x,c[k])
        v-=np.sqrt(w)*x
        close(np.linalg.norm(v)**2,1-p[k])
print("F3: signed digits, 4 delayed starts, 96 monitored amplitudes OK")

# F4. On [0,1] use the Fourier transform of a uniform density.
# The derivative is taken by differentiating its spectral integral.
x,w=roots_legendre(84)
x=(x+1)/2
w=w/2
for b in (.02,.5,1.6):
    for t in np.linspace(4,21,9):
        g=np.exp(-1j*(t+b*x[:,None])*x[None,:])
        bound=w@(2*abs(g@w)**2+2*b*b*abs(g@(x*w))**2)
        assert np.sinc(t/(2*pi))**2<=bound
print("F4: 27 local spacing estimates OK")

# Smaller finite packets test the algebra, not the asymptotic constants.
for m,Q,k in [(4,2,2),(8,3,3),(15,4,3)]:
    n=1024
    theta=(np.arange(n)+.5)*pi/n
    x=np.cos(theta)
    G=np.cos(np.outer(theta-pi/2,2*np.arange(-Q,Q+1))).mean(axis=1)
    A=np.sin(theta)**4*G**k
    A/=np.linalg.norm(A)
    D=m+4+2*k*Q
    c=np.cos(np.outer(theta,np.arange(D+1)))
    paths=np.linalg.qr(c[:,:m+2]*A[:,None],mode='reduced')[0]
    c[:,0]/=np.sqrt(2)
    c*=np.sqrt(2/n)
    close(c.T@c,np.eye(D+1))
    close(paths[:,:m+1]-c@(c.T@paths[:,:m+1]),0,2e-8)
    X=(paths.T*x)@paths
    close(np.triu(X,2),0,1e-8)
    z=np.linspace(m+1,3*m+21,17)
    f=A*np.exp(-1j*z[:,None]*x)
    actual=np.linalg.norm(f@paths[:,:m+1],axis=1)
    envelope=np.linalg.norm(f@c,axis=1)
    assert np.all(actual<=envelope+2e-8)
    def app(F):
        return (F@paths[:,:m])@paths[:,:m].T
    left=np.linalg.norm(x*app(f)-app(x*f),axis=1)
    right=abs(X[m-1,m])*np.linalg.norm(f@paths[:,m-1:m+1],axis=1)
    close(left,right,2e-8)
    assert np.all(left<=actual+1e-8)
print("F5-F6: 51 packet, projection and boundary commutator tests OK")
