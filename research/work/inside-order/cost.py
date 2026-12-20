"""Physical units hbar=1. These tests approximate the variational quantities."""
from math import pi, sqrt
import numpy as np
from scipy.integrate import quad
from scipy.special import airy, ai_zeros
from scipy.linalg import eigh_tridiagonal
from numpy.polynomial.legendre import leggauss
z=-ai_zeros(1)[0][0]
f=lambda x: (airy(x-z)[0]/airy(-z)[1])**2
M=quad(lambda x:x*f(x),0.,36)[0]
B=quad(lambda x:f(x)/x,0.,36)[0]
K=quad(lambda x:(airy(x-z)[1]/airy(-z)[1])**2,0.,36)[0]
assert abs(M-2*z/3)<1e-10 and abs(K-z/3)<1e-10
print("E4: Airy S0=%.10f R0=%.10f"%(M*sqrt(K),M*B))
def sample(s,h):
    x=np.arange(h,34+2*sqrt(s),h)
    value,q=eigh_tridiagonal(x+s/x+2/h**2,np.full(x.size-1,-1/h**2),select="i",select_range=(0,0))
    g=q[:,0];v=g*g
    m=x@v;b=np.sum(v/x);k=np.linalg.norm(np.diff(np.r_[0,g,0]))**2/h**2
    assert abs(2*k-m+s*b)<5*h*h
    assert abs((m+s*b+k)-value[0])<3e-7
    return np.array([m*b,m*sqrt(k)])
res=[]
for s in (0.,.01,.05,.2,.5,1.,3.,10.,30.,100.,300.,1000.):
    y=sample(s,.0025);x=sample(s,.005)
    assert np.max(abs(x-y))<1.3e-4
    r,t=(4*y-x)/3
    res.append([r,t])
    print("s=%8.2f  R=%.8f  S=%.8f"%(s,r,t))
    if r<2:assert 1<2*sqrt(r-1)*t<r/sqrt(2-r)
assert np.max(abs(np.array(res[0])-[M*B,M*sqrt(K)]))<5e-8
assert np.all(np.diff(res,axis=0)*np.array([-1.,1.])>0)
# E2 exact area on positive energies. f(u) uniform on [1,3], frequency unit spacing 5/T via Fourier series.
# Independently integrate the negative-energy kernel in v, then in t via FFT over one period.
n=4096;du=2/n;u=1+du*(np.arange(n)+.5)
x,w=leggauss(72);v=(1+x)/(1-x);dv=2*w/(1-x)**2
g=1/(np.sqrt(2)*2*pi*(u[None,:]+v[:,None]))
L=2*dv@np.sum(abs(du*np.fft.fft(g,axis=1))**2,axis=1)*(2*pi/(n*du))
assert abs(L-np.log(3)/(2*pi))<3e-9
print("E2: half-line L = %.9f, pi*2*L = %.9f"%(L,2*pi*L))
for d in (.01,.0001):
    r=1+d;k=1+1/d
    t=k/(2*sqrt(k-2))
    assert abs(t-r/(2*sqrt((r-1)*(2-r))))<3e-10
    print("E5: r=%.5f S in [%.6f, %.6f]"%(r,.5/sqrt(d),t))
