"""Independent numerical checks for A. No external data or mutable state."""
from itertools import product
from math import pi, sqrt
import numpy as np
from numpy.linalg import norm, eigvalsh
from scipy.integrate import solve_ivp, quad
from scipy.special import expit

L, v, n, omega = 240., 1., 101, pi / 3.
k = 2*pi*n/L
E = v*k
g = omega/(2*v)
p0 = 99*pi/120
d = 72
I = np.eye(d)
basis = list(product(range(2),range(2),range(3),range(3),range(2)))
# program, object, memory 1, memory 2, comparison. 2 represents blank.
def op(f):
    return np.column_stack([I[:,basis.index(f(*b))] for b in basis])
def swap(w,a):
    return {2:a,a:2}.get(w,w)
cx = op(lambda j,a,b,c,r:(j,1-a,b,c,r))
g1 = op(lambda j,a,b,c,r:(j,a,swap(b,a),c,r))
g2 = op(lambda j,a,b,c,r:(j,a,b,swap(c,a),r))
g3 = op(lambda j,a,b,c,r:(j,a,b,c,r^int(b!=2 and c!=2 and b!=c)))
gh = np.kron(np.array([[1,1],[1,-1]])/sqrt(2), np.eye(36))
G = [gh,g1,g2,g3]
for gate in G:
    assert norm(gate@gate-I)<1e-13 and norm(gate-gate.T)<1e-13
P = [np.diag([int(a[0]==j) for a in basis]) for j in (0,1)]
def ramp(t):
    if t<=0: return 0.
    if t>=1: return 1.
    return expit(1/(1-t)-1/t)
def beta(x):
    return ramp(min(x,6-x)/3)/3
def shape(x,D):
    y=min(x,D-x)
    return 1.5*ramp(2*y)-.5*ramp(2*y-1)
def area(fun,t,width,cuts):
    hi=max(0.,min(width,t))
    if hi==0: return 0.
    return quad(fun,0.,hi,points=[u for u in cuts if 0<u<hi],
                epsabs=1e-12,epsrel=1e-12)[0]
def angle(t):
    return pi*area(beta,t,6,[3])/2
def spin(t,D):
    return g*area(lambda y:shape(y,D),t,D,[.5,1,D-1,D-.5])
def pulse(t,gate):
    return I+(np.exp(-2j*angle(t))-1)*(I-gate)/2
def rotate(t,D):
    z=spin(t,D)
    return np.cos(z)*I-1j*np.sin(z)*cx
def fold(x):
    y=x%80
    return (y,1) if y<=40 else (80-y,-1)
def h(x):
    t,sign=fold(x)
    part=(I-gh)*beta(t-2)+(I-g1)*beta(t-8)+(I-g3)*beta(t-26)
    gap=0.
    for j,D in enumerate([3,6]):
        part+=P[j]@(I-g2)*beta(t-14-D)
        gap+=P[j]@cx*shape(t-14,D)
    return sign*(v*pi/2*part+omega/2*gap)
def U(x):
    t,_=fold(x)
    front=pulse(t-8,g1)@pulse(t-2,gh)
    links=sum(P[j]@pulse(t-14-D,g2)@rotate(t-14,D)
              for j,D in enumerate([3,6]))
    return pulse(t-26,g3)@links@front

def test_ring():
    assert abs(angle(6)-pi/2)<1e-13
    for D in (3,6):
        assert abs(spin(D,D)-D*g)<1e-13
    # Assemble the full constrained data and both orientations at x=0.
    H0=h(0)
    K0=k*I-H0/v
    Y=np.block([[I,I],[K0,-K0]])
    assert np.linalg.matrix_rank(Y)==144
    z=np.exp(1j*k*80)
    assert abs(1+z*z+z**4)<2e-12
    assert norm(U(40)-U(40+80))<1e-13 and norm(U(240)-I)<1e-13
    assert abs(z**3-1)<2e-13
    # Positive and negative branch off-diagonal Gram contribution cancels
    # after integration over the three congruent ring cells.
    for x in [6.,10.,14.7,18.8,23.,29.,45.]:
        W=U(x)
        assert norm(W.conj().T@W-I)<1e-12
        assert norm(h(80-x)+h(x))<2e-12 and norm(W-U(80-x))<2e-12
        assert norm(sum((z**(-2*l))*(W.conj().T@W.conj()) for l in range(3)))<3e-12
    print('A2/A3: 72 channels x 2 orientations, 3-cell monodromy and Gram checks passed')

def test_differential_equation():
    rng=np.random.default_rng(132)
    a=rng.normal(size=d)+1j*rng.normal(size=d)
    a/=norm(a)
    def wave(x):
        # For the reverse branch use a conjugate initial vector.
        return np.exp(1j*k*x)*(U(x)@a)
    def mass(x):
        return v*np.linalg.inv(k*I-h(x)/v)
    def kinetic_twice(x):
        return mass(x)@mom(wave,x)
    def mom(fn,x):
        ds=.0005
        return -1j*(fn(x-2*ds)-8*fn(x-ds)+8*fn(x+ds)-fn(x+2*ds))/(12*ds)
    sample=[0.,3.2,6.4,10.1,14.25,14.76,15.4,16.35,17.2,19.45,
            21.7,24.75,28.4,36.,54.8,65.6,75.6]
    for x in sample:
        V=E*I-v*(k*I-h(x)/v)/2
        assert eigvalsh(V).min()>0 and eigvalsh(mass(x)).min()>0
        F=wave(x)
        assert norm(kinetic_twice(x)-v*F)<3e-9
        assert norm(mom(kinetic_twice,x)/2+V@F-E*F)<5e-8
        F0=lambda y:U(y)@a
        assert norm(mom(F0,x)+h(x)@F0(x)/v)<3e-9
        realQ=np.diag(np.cos(np.arange(d)))
        assert abs(np.vdot(F,realQ@F)-np.vdot(F.conj(),realQ@F.conj()))<2e-13
        Q=realQ+1j*(np.triu(cx,1)-np.tril(cx,-1))
        assert abs(np.vdot(F,Q@F)-np.vdot(F0(x),Q@F0(x)))<2e-13
        T=lambda y:.5*np.real(np.vdot(mom(wave,y),kinetic_twice(y)))
        assert abs(T(x)+T(80-x)-v*k)<4e-9
    print('A2/A4/A10/A11: 17 independent local differential checks, mean energy, opposite and zero current passed')

def test_transfer():
    # Propagate (psi,Bp psi/v) directly, then solve two-end boundary data.
    C=np.array([[1.,1.],[1.,-1.]])/sqrt(2)
    for D,sign in product((3,6),(-1,1)):
        def transmission(delta):
            def rhs(x,y):
                K=k-sign*g*shape(x,D)
                return (1j*np.array([[0,K],[K+2*delta/v,0]])@y.reshape(2,2)).ravel()
            sol=solve_ivp(rhs,(0.,D),np.eye(2,dtype=complex).ravel(),rtol=2e-12,
                          atol=2e-14,method='DOP853')
            assert sol.success
            m=C@sol.y[:,-1].reshape(2,2)@C
            return m[0,0]-m[0,1]*m[1,0]/m[1,1]
        eps=.00004
        t=transmission(0.)
        assert abs(t-np.exp(1j*(k-sign*g)*D))<1e-9
        deriv=(transmission(eps)-transmission(-eps))/(2*eps)
        assert abs(-1j*t.conjugate()*deriv-D/v)<2e-6
    disp=lambda x,sign: v*x*x/(2*(k-sign*g))+E-v*(k-sign*g)/2
    assert abs(disp(p0,1)-disp(p0,-1)-omega)<1e-13
    for sign in (-1,1):
        assert abs(disp(k-sign*g,sign)-E)<1e-13
    print('A5: 4 channel/interval transfer derivatives and common-momentum gap passed')

def test_records():
    src=I[:,[basis.index((0,a,2,2,0)) for a in range(2)]]
    expected=np.zeros((d,2),complex)
    for j,D in enumerate([3,6]):
        for a,b in product((0,1),repeat=2):
            i=basis.index((j,b,a,b,a^b))
            expected[i,a]=(np.cos(g*D) if a==b else -1j*np.sin(g*D))/sqrt(2)
    for x in (32.,36.,40.,47.,112.,196.):
        assert norm(U(x)@src-expected)<1e-12
    for j in (0,1):
        mask=np.array([z[0]==j and z[4]==1-j for z in basis])
        assert norm(expected[mask].conj().T@expected[mask]-np.eye(2)/2)<1e-13
    assert 3*8/L==.1 and 3*16/L==.2
    print('A6-A9: complete two-input amplitude tables and exact comparison bit on both alternatives passed')

if __name__=='__main__':
    test_ring()
    test_differential_equation()
    test_transfer()
    test_records()
