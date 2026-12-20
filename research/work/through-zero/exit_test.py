"""Numerical sanity checks for C, F, H, I. No numerical limit is a proof."""
import math
import numpy as np
rng=np.random.default_rng(20261216)
for k in range(500):
    beta=rng.normal(size=3)
    beta*=rng.uniform(0,.999)/np.linalg.norm(beta)
    gm=(1-beta@beta)**(-.5)
    x=rng.normal(size=3)
    s=rng.normal()
    V=x@x-s*s
    rhs=V+gm**2*(beta@x-s)**2
    assert np.linalg.norm(x-beta*s)**2<=rhs+1e-11
    z=rng.normal(size=(4,4))
    eta=np.diag([-1,1,1,1])
    A=eta@(z-z.T)@np.r_[1.,beta]
    assert abs(-A[0]+beta@A[1:])<1e-12
    assert abs(-2*beta@(-A[1:]+beta*A[0])-2*A[0]*(1-beta@beta))<1e-12
print("C5 | residual, flow invariance on 500 samples")
for k in range(200):
    u=rng.uniform(-.8,.8)
    du=rng.uniform(0.,.25)
    slope=rng.uniform(0.,.99)
    t=rng.uniform()
    V=1-.1*math.exp(-t)
    h=t**3*(10-15*t+6*t*t)
    dh=30*(t*(1-t))**2
    assert (1-h)*du+h*(1-V)+dh*(V-u)>=0 and abs((1-h)*slope)<1
    assert -1<(1-h)*u+h*V<1
print("F5 | monotone splice preserves strict spatial inequality on 200 samples")
j=np.arange(1,10001,dtype=float)
for m in (1,2,3,4):
    a=.05*j**(-2*m)
    widths=a**(1/m)*np.sqrt(j)
    assert np.allclose(a/widths**m,j**(-m/2),rtol=2e-13,atol=1e-16)
    assert np.allclose((a**(1/m)).sum(),.05**(1/m)*np.sum(j**-2))
    d=j**(-2*(m+1))
    assert np.allclose(d**(1/(m+1)),j**-2)
    b0=.05
    assert np.all(6*a*(2*b0+a)>=12*b0*a-1e-15)
print("H5-6 | tested peak and width identities at m=1..4 with 10,000 pulses each")
def b(t,f):
    q=t*f-1.
    return .25*q*np.sin(t)/np.hypot(1,q)
r=np.geomspace(1e-4,.7,2048)
y1=r*np.sqrt(2-r*r)
y4=1-r*r
assert np.allclose(y1*y1+y4*y4,1)
assert np.max(abs(b(r**-2,r*r)))<1e-15
for f in [0,.002,.05,1,2]:
    peaks=math.pi*(np.arange(2000,2050)+.5)
    zeros=peaks-.5*math.pi
    assert np.min(np.abs(b(peaks,f)))>.16
    assert np.max(np.abs(b(zeros,f)))<1e-11
f=np.geomspace(.003,.4,200)
u=rng.uniform(-1,1,f.size)
t=1/f+np.exp(-1/f)*u
assert np.allclose(t*f-1,f*np.exp(-1/f)*u,atol=1e-15)
assert np.all(abs(b(t,f))<=.25*f*np.exp(-1/f)+2e-16)
print("I7 | 2048 points of moving escape, 5 stationary positions, 200 punctured chart checks")
# Check the one-dimensional C1 parametrisation with a smooth model velocity.
for k in range(128):
    t=rng.uniform(0,150)
    norm=np.exp(-t)*rng.uniform(0,10)
    rho=np.hypot(norm,np.exp(-t))
    r=rng.uniform(1e-8,4)
    assert abs(norm/(-rho/(2*r)))<=2*r*(1+1e-15)
print("I6 | chain-rule bound with the finite variation parametrisation on 128 samples")
