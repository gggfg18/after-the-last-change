"""Independent finite checks for J and K. Continuous limits use the analytic proofs."""
from math import pi,log,exp
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import quad
from numpy.linalg import norm
rng=np.random.default_rng(5193)
# Shorting to the kernel in J3, including noncommuting input.
for n in range(3,17):
    V=np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))[0]
    eig=rng.uniform(.05,1,n);eig/=eig.sum()
    root=(V*np.sqrt(eig))@V.conj().T
    rho=root@root
    f=np.diag((np.arange(n)>=n//2)*1.)
    e,v=eigh(root@f@root)
    ker=v[:,e<1e-12]
    s=root@ker@ker.conj().T@root
    assert norm(f@s)<1e-11 and abs(np.trace(s)-np.trace(ker.conj().T@rho@ker))<1e-12
    assert np.linalg.eigvalsh(rho-s)[0]>-1e-11
print('J3: kernel, dominance and probability OK')
# Positive energy seed proportional to (1+i*s)^-6. Sample smooth h by positive quadrature,
# with a mollified atom just below 1 and a smoothed interval.
a=.27;beta=2*pi*a;c=2.2;p=.36;zeta=.04
v=np.linspace(-.019,.019,30)
weights=np.exp(-1/(1-(v/.02)**2));weights/=weights.sum()
nodes=(np.r_[1,np.linspace(1,c,301)]-.04)[:,None]+v[None,:]
mass=np.r_[1,(c-1)*np.r_[.5,np.ones(299),.5]/300][:,None]*weights[None,:]
v=nodes.ravel();w=mass.ravel()
kappa=w@(1/v)
assert 1+log(c)<kappa<1.12*(1+log(c))
for x in np.linspace(1,c,401):
    assert w[v<=x].sum()+1e-12>=x
def m(s,R):
    return np.exp(1j*a*R*(np.log(1-s/v/R)@w))
for R in (20,50,100):
    for x in (.5,1,1.24,2,c,3):
        logmod=-2*pi*a*R*w[v<=x].sum()
        assert abs(2*log(abs(m(R*x-1e-10j,R)))-logmod)<1e-5
        if 1<=x<=c:assert logmod<=-beta*R*x+1e-9
    assert abs(m(-1j,R))<=1
# Independent convergence of functions and derivatives on the central interval.
s=np.linspace(-7,7,420)
ds=s[1]-s[0]
f=(1+1j*s)**(-6);f/=norm(f)
u=f*np.exp(-1j*a*kappa*s)
W=[]
for R in [24,48,96,192,384]:
    g=np.array([m(t-.000000000001j,R) for t in s])*f
    g/=norm(g)
    diff=g-u
    err=norm(diff);deriv=norm(np.gradient(diff,ds))
    print("J10 R, R times norm difference, R times derivative difference",R,R*err,R*deriv)
    assert .01<R*err<.09 and R*deriv<.45
    W.append(diff)
# Work in the span of u and the perturbations to avoid any rank truncation of a matrix square root.
V=np.column_stack([u]+W)
Q=np.linalg.qr(V)[0]
v=Q.conj().T@V
r0=(v*np.r_[p+zeta,np.full(len(W),p*(p+zeta)/zeta)])@v.conj().T
assert np.trace(r0).real<1
for j in range(1,1+len(W)):
    vv=v[:,0]+v[:,j]
    assert abs(norm(vv)-1)<1e-10
    assert np.linalg.eigvalsh(r0-p*np.outer(vv,vv.conj()))[0]>-1e-11
# Tail log-integral and multiplicative calibration loss.
for k in (1.,1.2,2.,6.):
    T=5.
    u=lambda t:beta*min(t,k*T)
    val=quad(lambda t:u(t)/t**2,T,k*T)[0]+quad(lambda t:u(t)/t**2,k*T,np.inf)[0]
    assert abs(val-beta*(1+log(k)))<1e-10
    ratio=1.9
    starts=ratio**np.arange(17)
    for x in np.geomspace(1,starts[-1],1000):
        start=starts[starts<=x][-1]
        assert start<=x and k*x<=start*k*ratio*(1+1e-12)
    assert abs(np.log(starts[-1])/16-log(ratio))<1e-12
for _ in range(200):
    mass=rng.dirichlet(np.ones(12))
    risks=rng.random(12)
    ax=rng.uniform(0,1,12)
    G=(rng.random(12)<.8)
    b=(mass*ax*G).sum()
    if b<1e-8:continue
    assert np.sum(-mass[G]*np.log(risks[G]))>=b*log(b/(mass*ax@risks))-1e-12
print('J7,K1–K4: phase, mixture, conditional logarithms, covering and terminal cost OK')
