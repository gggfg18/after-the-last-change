"""Finite algebra and differential checks for F1-F8, no PDE or spectral solver."""
from itertools import permutations
import numpy as np
from math import pi, sqrt, sin, cos

def close(a,b,tol=2e-12):
    assert np.max(np.abs(np.asarray(a)-np.asarray(b)))<=tol

def cross(y):
    a,b,c=y
    return np.array([[0.,-c,b],[c,0.,-a],[-b,a,0.]])

def field(E,B):
    f=np.zeros((4,4))
    f[0,1:]=-E
    f[1:,0]=E
    f[1:,1:]=-cross(B)
    return f

eps=np.zeros((4,4,4,4))
for p in permutations(range(4)):
    eps[p]=(-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))

met=np.diag([-1.,1.,1.,1.])
def raise2(f):return met@f@met
def star(f):return np.einsum('abcd,cd->ab',eps,raise2(f))/2
def stress(f):
    g=raise2(f)
    return g@met@g.T-met*np.sum(g*f)/4

rng=np.random.default_rng(622)
for i in range(3):
    # 3 imaginary quaternion units with first two exchanged, bracket -2.
    units=np.eye(3)[[1,0,2]]
    cyc=2*np.cross(units[(i+1)%3],units[(i+2)%3])
    close(-units[i]@cyc,2.)

Amp=1/sqrt(6)
for j in range(80):
    eta=rng.uniform(-15,50)
    b=rng.uniform(.31,3.)
    delay=rng.uniform(-5,12)
    R=Amp**2/b**4
    T=np.zeros((4,4))
    gram=np.zeros((3,3),dtype=complex)
    for e in np.eye(3):
        E=Amp*cos(2*eta)*e/b**2
        B=-Amp*sin(2*eta)*e/b**2
        F=field(E,B)
        Fs=star(F)
        close(Fs,field(-B,E))
        close(star(Fs),-F)
        close(np.sum(F*raise2(F))/2,-R*cos(4*eta))
        close(np.sum(F*raise2(Fs))/2,-R*sin(4*eta))
        # Test a real duality rotation, and conformal preservation of *.
        Ft=field(Amp*cos(2*(eta+delay))*e/b**2,-Amp*sin(2*(eta+delay))*e/b**2)
        close(Ft,F*cos(2*delay)-Fs*sin(2*delay))
        close(b**4*np.einsum('abcd,cd->ab',eps,(met/b**2)@F@(met/b**2))/2,Fs)
        close(stress(Ft),stress(F))
        close(stress(F)[1:,1:],R*(np.eye(3)/2-np.outer(e,e)))
        T+=stress(F)
        v=E+1j*B
        gram+=np.outer(v,v.conj())
        close((v.conj()@(-2j*v)*1j).real*2,4*R)
        close(np.real(v.conj()@(-Ft[0,1:]+1j*star(Ft)[0,1:])), R*cos(2*delay))
    close(T,np.diag([3,1,1,1])/(12*b**4))
    close(gram,np.eye(3)*R)
    assert np.linalg.matrix_rank(gram)==3
print('F1-F4: 240 field states, Hodge signs, duality rotations, individual and total stresses, Gram ranks')

# A compact conformal test with b(eta)=2+0.25 sin eta.
# Differentiate the rescaled fields by complex step and compare with curl.
for t in np.linspace(-pi,pi,29):
    z=t+1e-20j
    a=2+.25*np.sin(z)
    E=Amp*np.cos(2*z)/a**2
    B=-Amp*np.sin(2*z)/a**2
    dE=(a*a*E).imag/1e-20
    dB=(a*a*B).imag/1e-20
    close(dE,2*(a*a*B).real)
    close(dB,-2*(a*a*E).real)
    close(dE*dE+dB*dB,4*Amp*Amp)
print('F2, F7: 29 rescaled evolution tests and equality cases in the round-sphere bound')

def wedge(a,f):
    return a[0]*f[1,2]+a[1]*f[2,0]+a[2]*f[0,1]

for j in range(180):
    E=rng.normal(size=3)
    B=rng.normal(size=3)
    Y=rng.normal(size=3)
    y=np.linalg.norm(Y)
    N=y+rng.uniform(.01,2)
    X=np.r_[N,Y]
    F=field(E,B); G=star(F)
    lhs=wedge((X@G)[1:],F[1:,1:])-wedge((X@F)[1:],G[1:,1:])
    close(lhs,N*(E@E+B@B)-2*Y@np.cross(E,B))
    assert lhs >= (N-y)*(E@E+B@B)-1e-12
    H=cross(Y)
    P=np.block([[N*np.eye(3),-H],[H,N*np.eye(3)]])
    close(np.linalg.eigvalsh(P),[N-y,N-y,N,N,N+y,N+y])
print('F6, F8: 180 contractions in shifted frames and 180 Maxwell principal spectra')

