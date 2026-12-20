"""Finite checks for C2-C12. No claim to simulate the Einstein Cauchy problem."""
from math import comb, factorial, pi
import numpy as np
from scipy.special import eval_legendre, ndtr, roots_legendre

def close(a,b,tol=2e-11):
    assert np.max(np.abs(np.asarray(a)-np.asarray(b))) <= tol,(a,b)

def grid(lo,hi,n):
    x,h=roots_legendre(n)
    return (hi+lo)/2+(hi-lo)*x/2, (hi-lo)*h/2

# C2. Integrate one geodesic by a real ambient 4D rotation. Check the
# complex scalar separately, for alpha of both signs.
rng=np.random.default_rng(4504)
for i in range(200):
    x=rng.normal(size=4); x=x/np.linalg.norm(x)
    u=rng.normal(size=3); u=u/np.linalg.norm(u)
    xu=np.r_[-x[1:]@u,x[0]*u+np.cross(x[1:],u)]
    phi=rng.uniform(-60,60)
    y=np.cos(phi)*x-np.sin(phi)*xu
    close(y@y,1)
    close(y[0]+1j*(y[1:]@u), (x[0]+1j*(x[1:]@u))*np.exp(-1j*phi))
print('C2: 200 great circles, left-invariant directions and phases')

# C3. Compare thermodynamic derivative of B with spatial stress.
for mass in (0.,1.):
    if mass==0:
        z,h=grid(-12,12,160)
        q=np.exp(z)
        wt=4*pi*1e-4*h*np.exp(-z*z/2)/np.sqrt(2*pi) # q^2 g0(q)dq
    else:
        q,h=grid(.02,2.,160)
        wt=4*pi*1e-4*h*q*q*np.exp(-.05/((q-.02)*(2.-q)))
    def B(V): return wt@np.sqrt(mass*mass+q*q*V**(-2/3))
    for b in (.71,.95,1.,1.023,1.35):
        V=b**3
        E=np.hypot(mass,q/b)
        P=(wt@(q*q/E))/(3*b**5)
        dB=B(V+1e-20j).imag*1e20
        close(B(V)/V,(wt@E)/b**3,2e-14)
        close(-dB,P,2e-14)
        assert P>0 and 0<B(V)<.03
print('C3: 10 independent pressure derivative and density comparisons')

# C4-C7. Phase CDF by wrapped-normal sum in ordinary coordinates.
def phase(w):
    u=w-np.floor(w)
    return sum(ndtr(u+j)-ndtr(j) for j in range(-11,12))*2*pi

z,h=grid(0.,1.,48)
w=np.concatenate([z+i for i in range(-12,36)])
wi=np.tile(h,48)
ang=phase(w)
for k in range(-1,25):
    wk=wi*np.exp(-.5*w*w+k*w-.5*k*k)/np.sqrt(2*pi)
    close(wk.sum(),1,2e-13)
    for n in (1,2,5,12):
        close(wk@np.exp(1j*n*ang),0,3e-13)
print('C4-C5: 26 radial tilts times 4 phase harmonics, all zero within 3e-13')

# Finite exact-degree cubature on S^2, normalised to total mass 1.
Z,W=grid(-1.,1.,14)
Z=np.repeat(Z,24); W=np.repeat(W,24)/48
phi=np.tile(np.arange(24)*2*pi/24,14)
U=np.stack([np.cos(phi)*np.sqrt(1-Z*Z),np.sin(phi)*np.sqrt(1-Z*Z),Z],axis=1)
vec=np.column_stack([np.ones_like(Z),U])
eps=.66
Y=eval_legendre(5,Z)
A=np.array([.23,.36,-.45,.72])
A/=np.linalg.norm(A)
X=A[0]+1j*(U@A[1:])
for s in (0.,.27,1.47,120.6):
    for D in (abs(X)**2,X**2*np.exp(-2j*s)):
        close(vec.T@((W*Y*D)[:,None]*vec),np.zeros((4,4)),1e-13)

z,h=grid(0.,1.,64)
w=np.concatenate([z+i for i in range(-11,11)])
ww=np.tile(h,22)*np.exp(-w*w/2)/np.sqrt(2*pi)
logg=-3*w-w*w/2-.5*np.log(2*pi)
theta=np.exp(1j*phase(w))
def ent_and_norm(D):
    H=1+eps*Y[None,:]*(theta[:,None]*D[None,:]).real
    assert np.min(H)>0
    spec=-(ww@(H*(logg[:,None]+np.log(H)-1)))
    fac=(ww*theta.conj())@(H-1)
    close(fac,eps*Y*D/2)
    return (W*spec)@vec, 4*pi*(W@(fac.imag**2))

for X in (X,np.ones(len(Z)),1j*U[:,0]):
    ref,base=ent_and_norm(abs(X)**2)
    close(ref[1:],0.)
    close(base,0.)
    for s in (0.,.29,pi/4,1.3,3.4):
        ent,val=ent_and_norm(X**2*np.exp(-2j*s))
        close(ent,ref,4e-13)
        if np.all(X==1):
            close(val,pi*eps**2*np.sin(2*s)**2/11)
print('C5-C7: 8 shell stress tests; entropy, parity and spectral invariants at 15 moving states')

# C8-C9. Compute the four real filters by direct piecewise integration.
# Independent checks use the complex Fourier formula, also at late dates.
A=.18; d=.095; lam=12.
def filters(n):
    z,h=grid(0,d,n)
    t=np.concatenate([z+j*d for j in range(5)])
    h=np.tile(h,5)
    poly=np.stack([sum((-1)**j*comb(5,j)*np.maximum(t-j*d,0)**(4-k)
                       for j in range(6))/factorial(4-k) for k in range(4)])
    allw=np.stack([sum(comb(i,k)*lam**(i-k)*poly[k] for k in range(i+1))
                   for i in range(4)])
    return A+t, allw*(h*np.exp(lam*t))
v,Wj=filters(120)
Y=eval_legendre(6,Z)
Y4=np.stack([np.prod(U**np.array([i,j,k]),axis=1)
             for i in range(5) for j in range(5-i) for k in range(5-i-j)])
def analytic(s):
    z=lam+1j*s
    return np.exp(1j*(A*s+pi/4))*(np.expm1(z*d)/z)**5

for s in (0.,.003,.1,1.,pi,8.,18.,65.,157.,320.,610.,1350.):
    wave=np.exp(1j*(v*s+pi/4))
    exact=analytic(s)*np.array([1,-1j*s,-s*s,1j*s**3])
    integrals=Wj@wave
    close(integrals,exact,5e-10)
    for x in (np.array([1.,0,0,0]),np.array([0.,0,1,0]),np.array([.5,.5,.5,.5])):
        Ae=x[0]*Y; Ao=(U@x[1:])*Y
        close(Y4@(W*Ae),0.)
        close(Y4@(W*Ao),0.)
        M=integrals.real[:,None]*Ae+integrals.imag[:,None]*Ao
        den=(M[0]**2+M[1]**2)@W
        assert den>0
        age2=-((M[2]*M[0]+M[3]*M[1])@W)/den
        assert abs(age2-s*s)<3e-6*max(1,s*s),(s,age2,den)
print('C8-C9: 36 four-filter ages, including pure even and pure odd angular branches')
for s in (20,200,2000,20000):
    norm=abs(analytic(s))*s**3
    print('largest Fourier coefficient modulus at s=%d: %.7g'%(s,norm))

