"""J1-J5. Finite checks for the polynomial construction and shift."""
import numpy as np
from numpy.polynomial import Polynomial as Poly
from math import pi, factorial
def close(x,y):np.testing.assert_allclose(x,y,atol=1e-10,rtol=1e-10)
z=Poly([0.,1.])
for a in [.12,.4,.65,.85]:
    r=np.sin(a*pi/2)
    v=1+z*z-2*(1-r*r)*z
    prev=Poly([2.]);q=v
    for n in range(1,11):
        assert len(q.coef)==2*n+1
        close(q.coef[0],1.)
        ang=np.linspace(-a*pi,a*pi,801)
        vals=2*r**(2*n)*np.exp(1j*n*ang)*np.cos(n*np.arccos(np.clip((np.cos(ang)-1+r*r)/r**2,-1,1)))
        close(q(np.exp(1j*ang)),vals)
        for s in (1,2,3,5):
            coeff=((1-q)**s).coef
            close(coeff[:s],0.)
            assert np.max(abs((1-vals)**s-1))<=(1+2*r**(2*n))**s-1+1e-10
        prev,q=q,v*q-r**4*z*z*prev
print("J1-J2: 160 spectra/degree/power cases with 801 phases each passed.")
for m in (1,2,6,10):
    for x in range(2**m):
        for t in range(m,m+8):
            assert (x<<t)&((1<<m)-1)==0
    for s in range(m):
        for t in range(s+1,m+6):assert ((1<<t)>>s)&1==0
N=8192
phi=np.arange(N)*2*pi/N
for u in (1,1.5,3,4.5,8,8.5):
    mean=np.mean(np.exp(-1j*phi*u))
    assert abs(abs(mean)**2-np.sinc(u)**2)<1e-8
for j in range(1,11):
    for k in range(1,j+1):assert factorial(j)%k==0
print("J3-J4: shifts, visible registers, sinc interpolation, pure point return passed.")
rng=np.random.default_rng(57)
for _ in range(20):
    phi=rng.uniform(-pi,pi,8);h=np.diag(np.exp(1j*phi))
    q=np.linalg.qr(rng.normal(size=(8,8)))[0]
    w=q@np.diag([1]*4+[-1]*4)@q.T
    def W(t):return np.linalg.matrix_power(h,-t)@w@np.linalg.matrix_power(h,t)
    for t in [6,14]:
        for x in [0,1,4,12]:
            L=np.linalg.matrix_power(h,x)
            close(L@(W(t+x+2)-W(t+x))@W(t),(W(t+2)-W(t))@L@W(t))
print("J1/J5: left translation of the four-pulse identity verified on 160 examples.")
