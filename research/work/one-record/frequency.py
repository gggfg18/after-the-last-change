"""Independent spectral methods and the samples used by the offline lab."""
from math import prod, factorial
import json
import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.optimize import brentq
from scipy.special import roots_legendre
from functools import lru_cache

@lru_cache(None)
def rule(n):
    x,w=roots_legendre(n)
    return x,np.sqrt(w)

def eig(alpha,n=64):
    c=alpha/2
    x,r=rule(n)
    K=c/np.pi*np.sinc(c/np.pi*(x[:,None]-x))*r[:,None]*r
    return np.linalg.eigh(K)

def err(alpha):
    return (1-eig(alpha)[0][-1])/2

def dfact(j):
    return prod(range(j,0,-2))

# Monomial integrals against orthonormal Legendre polynomials, via Rodrigues.
def moment(j,l):
    if l<j or (l-j)%2:return 0.
    return np.sqrt((2*j+1)/2)*2*factorial(l)/(dfact(l-j)*dfact(l+j+1))

M=np.array([[moment(j,l) for l in range(58)] for j in range(25)])
def direct(alpha):
    c=alpha/2
    A=np.sqrt(c/(2*np.pi))*(M*np.array([(1j*c)**l/factorial(l) for l in range(M.shape[1])]))@M.T
    return (1-np.linalg.svd(A,compute_uv=False)[0]**2)/2

def profile(a):
    x,r=rule(48)
    la,v=eig(a,48)
    amp=r*v[:,-1]*np.sqrt(a/(2*np.pi))
    assert np.max(abs(amp-amp[::-1]))<1e-11
    # Integral over the central interval, using a new Gauss rule.
    z,w=rule(52)
    test=(w*(np.cos(a*z[:,None]*x*.5)@amp))**2
    assert abs(np.sum(test)*.5-la[-1])<2e-12
    assert abs((1-la[-1])/2-direct(a))<2e-12
    u=np.linspace(0.,1.7,160*16+1)
    q=(np.cos(a*u[:,None]*x)@amp)**2
    d=cumulative_simpson(q,x=u,initial=0)[::16]
    ys=np.r_[.5-d[:0:-1],.5+d]
    assert np.min(np.diff(ys))>=-1e-12 and 0<min(ys)<=max(ys)<1
    return [round(float((1-la[-1])/2),12),*ys.round(10).tolist()]

def make_slep():
    return json.dumps([profile(j/10) for j in range(10,101)],separators=(',',':'))

def check():
    roots=[]
    for target in (.1,.01,.001,.0001):
        a,b=[brentq(lambda z:fun(z)-target,1,12,xtol=1e-13) for fun in (err,direct)]
        assert abs(a-b)<1e-9
        roots.append([target,np.arccosh(target**-.5),a,b])
    assert np.allclose(np.array(roots)[:3,1:3],[[1.8184,3.2627],[2.9932,6.2209],[4.1468,8.7871]],rtol=0,atol=5e-5)
    maxdev=0.
    for n in range(4,29):
        a=2.; P=n*np.pi/a
        lam=1/np.cos(a/n)
        p,q=np.array([1.]),np.full(2,lam/2)
        for i in range(2,n+1):
            p,q=q,lam*np.convolve(q,[1.,1.])-np.pad(p,1)
        q=q/q.sum()
        assert np.min(q)>0 and np.max(abs(q-q[::-1]))<1e-10
        freq=np.linspace(-a,a,n+1)
        times=n/a*np.arccos(np.cos(a/n)*np.cos(np.pi*np.arange(n+1)/n))
        eps=np.cosh(n*np.arccosh(lam))**-2
        amps=np.exp(1j*times[:,None]*freq)@q
        ts=np.linspace(1,P-1,1501)
        probs=abs(np.exp(1j*ts[:,None]*freq)@q)**2
        maxdev=max(maxdev,abs(probs.max()-eps),max(abs(amps-(-1.)**np.arange(n+1)*np.sqrt(eps))))
        assert abs(abs(np.exp(1j*P*freq)@q)-1)<1e-13
    assert maxdev<2e-10
    rows=json.loads(make_slep())
    assert len(rows)==91 and all(len(z)==322 for z in rows)
    return dict(columns=['error','one_blank','sinc_Nystrom','Legendre_SVD'],roots=roots,
                max_chebyshev_error=maxdev,profiles=len(rows))
if __name__=='__main__':print(json.dumps(check(),indent=2))
