"""Cross-check A1-A9 by finite-dimensional examples and analytic inequalities."""
from math import log, log1p, sqrt, exp, atan, ceil, pi
import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm
rng=np.random.default_rng(315)
def norm(v):return np.linalg.norm(v)
for b in range(2,15):
    u=rng.normal(size=b)+1j*rng.normal(size=b)
    u/=norm(u)
    energies=np.arange(b,dtype=float)
    def orbit(t):
        return u*np.exp(-1j*t*energies)
    tau=2*pi/b
    mat=np.column_stack([orbit(j*tau) for j in range(b)])
    assert np.linalg.matrix_rank(mat)==b
    q,_=np.linalg.qr(mat[:,:-1])
    P=q@q.T.conj()
    assert norm(P@mat[:,:-1]-mat[:,:-1])<1e-12
    assert norm(P@mat[:,-1]-mat[:,-1])>1e-4
    if b==4:
        pts=np.stack([orbit(0),orbit(1),orbit((1+sqrt(5))/2)],axis=1)
        R=np.linalg.qr(pts)[0]
        assert norm(R@(R.T.conj()@orbit(3))-orbit(3))>.01
for u in [.01,1.,5.,10.]:
    for y in [.01,.5,1.,3.]:
        for x in [0.,-u]:
            p=quad(lambda s:y/pi/((s-x)**2+y*y),0,u)[0]
            assert abs(p-(atan((u-x)/y)-atan(-x/y))/pi)<1e-10
            if y<=u:assert p>=y/(5*pi*u)
# Positive energy exponential law with density exp(-x), g(-iy)=1/(1+y).
for y in [.01,.1,1.,10.]:
    I=quad(lambda t:log1p(t*t)*y/(pi*(t*t+y*y)),0,np.inf,epsabs=1e-10)[0]
    assert abs(I-log1p(y))<1e-9 and I<=y
print('A2-A6 spectral and Poisson kernel checks passed')
# An infinite law w(t)=t^alpha gives the exact integral x=1/(1-alpha) for T0=1.
for alpha in [0.,.15,.5,.85,.95]:
    x=1/(1-alpha)
    # Bound ceilings by <1 excess to avoid extremely large integers.
    halfwidth=pi/2*((2**alpha/(1-2**(alpha-1))+2*log(x))/log(4)+12)
    assert halfwidth<24*x
    assert (2*sqrt(2)+4*(2+1/sqrt(3))*24)/256<1.
    for j in range(6):
        m=ceil((2**((j+1)*alpha)+log(x))/log(4))+j+4
        assert -m*log(4)<=-2**((j+1)*alpha)-(j+4)*log(4)-log(x)+1.e-12
    print('A9 alpha, integral, halfwidth upper',alpha,x,halfwidth)
# A10-A11: use smaller powers to avoid underflow; test the derivative by central differences.
for m in ((1,2,3),(2,3,4),(4,4,2)):
    a=np.repeat(pi/2.**np.arange(len(m)),m)
    def f(t):return np.prod(np.sinc(t*a/pi))
    def df(t):
        v=np.sinc(t*a/pi)
        return sum((np.cos(t*a[i])-v[i])/t*np.prod(np.delete(v,i)) for i in range(len(a)))
    assert abs(f(0)-1)<1e-13 and abs(f(1))<1e-13
    for j in range(len(m)):
        for t in np.linspace(2**j,2**(j+1),71):
            assert abs(f(t))<=.25**sum(m[:j+1])
            assert abs(df(t))<2*sum(a)*.25**sum(m[:j+1])
            assert abs(df(t)-(f(t+1.e-6)-f(t-1.e-6))/(2.e-6))<2e-9
# Replace the continuum by one finite Fourier ring. This checks finite protocols,
# not decay at infinite time (the finite ring necessarily recurs).
n=13;E=np.arange(n)*2*pi/n;W=E.mean()
I=np.eye(n);X=np.array([[0.,1.],[1.,0.]])
psi=np.ones(n)/sqrt(n);P=np.outer(psi,psi)
V=np.kron(I-P,np.eye(2))+np.kron(P,X)
H0=np.kron(np.diag(E),np.eye(2));H=V@H0@V
psi0=np.kron(psi,[0.,1.])
assert abs(np.vdot(psi0,H@psi0)-W)<1.e-12
def pt(t):return psi*np.exp(-1j*E*t)
def U(t):return (V*np.repeat(np.exp(-1j*E*t),2))@V
def b(t):
    return 2*np.linalg.norm((E-W)*psi)*abs(np.vdot(psi,pt(t)))+2*abs(np.vdot(psi,(E-W)*pt(t)))
for t in np.linspace(0,n,55):
    a=U(t)@psi0
    assert abs(norm(a[1::2])**2-abs(np.vdot(psi,pt(t)))**2)<1e-11
    assert norm(U(t)-expm(-1j*t*H))<1e-11
    V0=np.kron(pt(t)[:,None],np.eye(2))
    assert np.linalg.norm((H-H0)@V0,ord=2)<=b(t)+1e-10
assert norm((U(1)@psi0)[1::2])<1.e-12 and norm(U(n)@psi0-psi0)<1e-11
def measure(Y):
    return [np.kron(I,np.outer(Y[:,i],Y[:,i].conj())) for i in range(2)]
def gate():
    return np.linalg.qr(rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)))[0]
for k in range(20):
    t=1+.01*k;v=U(t)@psi0;dist=[[],[]]
    steps=[.05,.09]
    for j,K in enumerate(measure(gate())):
        for M in measure(gate()):
            dist[0].append(norm(M@K@v)**2)
            dist[1].append(norm(M@U(steps[j])@K@v)**2)
    tv=.5*sum(abs(np.subtract(*dist)))
    assert tv<=2*sqrt(2)*abs(np.vdot(psi,pt(t)))+quad(b,t,t+max(steps))[0]+1.e-12
print('A10-A13 finite ring check, first flip, recurrence and adaptive instrument checks passed.')
