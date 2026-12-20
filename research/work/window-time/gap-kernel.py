"""Finite tests for passive two-sided gap measurements at unit thermal scale."""
import numpy as np
from scipy.special import roots_legendre
from scipy.linalg import block_diag
from math import pi

def quad(n,a,b):
    x,w=roots_legendre(n)
    return a+(x+1)*((b-a)/2),w*((b-a)/2)
u,w=quad(90,1.,2.)
b=np.exp(4-1/((u-1)*(2-u)))
p=w*b
# Zero-temperature homogeneous H^{1/2} quadratic form, positive band truncation.
def vflat(hi):
    k,v=quad(360,0.,hi)
    f=np.exp(-1j*np.outer(k,u))@p
    return np.sum(v*k*abs(f)**2)/(4*pi*pi)
v0=vflat(260.)
assert abs(v0-vflat(200.))<1e-7

def thermal_variance(r):
    k,v=quad(140,0.,40.)
    f=np.exp(-1j*r*np.outer(k,u))@p
    return v0+2*r*r*np.sum(v*k*abs(f)**2/np.expm1(2*pi*k))/(4*pi*pi)

def kernel(x):
    return np.exp(-x)/np.expm1(-x)**2

def cross(r,s,T):
    x=r*u[:,None]+s*u[None,:]+T
    return -r*s*(p@kernel(x)@p)/(4*pi*pi)
def cross_rate(r,s,T):
    x=r*u[:,None]+s*u[None,:]+T
    return r*s*(p@(kernel(x)/np.tanh(x/2))@p)/(4*pi*pi)
def laplace(n,r):
    return r*np.exp(-r*np.outer(n,u))@p
def covariance(rs,T):
    diag=np.diag([thermal_variance(r) for r in rs])
    n=len(rs)
    joint=block_diag(diag,diag)
    for j,r in enumerate(rs):
        for k,s in enumerate(rs):
            if j!=k:
                v=-r*s*(p@kernel(abs(r*u[:,None]-s*u[None,:]))@p)/(4*pi*pi)
                joint[j,k]=joint[n+j,n+k]=v
            joint[j,n+k]=joint[n+k,j]=cross(r,s,T)
    assert np.min(np.linalg.eigvalsh(joint))>1e-8
    return joint

def checks():
    for T in [.04,.35,1.,4.,9.]:
        r=min(T,1.)
        n=np.arange(1,1+int(np.ceil(40./T)))
        f=laplace(n,r)
        q=n*np.exp(-n*T)*f**2/(4*pi*pi)
        np.testing.assert_allclose(-sum(q),cross(r,r,T),rtol=2e-10)
        np.testing.assert_allclose(n@q,cross_rate(r,r,T),rtol=2e-10)
        U=T+min(1.,T/2)
        gap=(np.arcsin(cross(r,r,U)/thermal_variance(r))-
             np.arcsin(cross(r,r,T)/thermal_variance(r)))/pi
        logratio=np.log(np.expm1(-U)/np.expm1(-T))
        assert gap>0 and gap/min(1,logratio)>1e-4
        print('J2-J3 T=%.3g sign difference %.8g, normalized %.7g' %
              (T,gap,gap/min(1,logratio)))

    for m in (2,5,9):
        T=4.**(1-m)
        U=2.
        rs=T*4.**np.arange(m)
        A=covariance(rs,T)
        B=covariance(rs,U)
        meanA=np.trace(A[:m,m:])
        meanB=np.trace(B[:m,m:])
        V=np.block([[np.zeros((m,m)),np.eye(m)],[np.eye(m),np.zeros((m,m))]])/2
        for C in (A,B):
            R=np.linalg.cholesky(C)
            lam=np.linalg.eigvalsh(R.T@V@R)
            assert max(abs(lam))<1.
            for s in (-.1,.1):
                mgf=np.sum(-s*lam-.5*np.log1p(-2*s*lam))
                assert 0 < mgf <= 4*m*s*s
        assert (meanB-meanA)/m>.0001
        # Compressed real Riesz norms on finite test spaces for the left side.
        for n in (1.,8.,1./T,2./T):
            l=np.r_[np.array([laplace([n],r)[0] for r in rs]),np.zeros(m)]
            rho=l@np.linalg.solve(A,l)
            assert 0<rho<=200*n**-2*(1+max(0.,np.log(1/(T*n))))
        print('J4 scales %d: eigenvalue %.7f, difference per scale %.8f' %
              (m,np.linalg.eigvalsh(A)[-1],(meanB-meanA)/m))

    # An explicit FLRW example a(t)=exp(t)(1+t), K=-d log conformal tail/dt.
    # Compute tails by Gauss quadrature after splitting at an endpoint.
    a=lambda t: np.exp(t)*(1+t)
    def tail(t):
        z,wgt=quad(120,0.,50.)
        return np.sum(wgt/a(t+z))
    for t,u0 in [(0.,.1),(.7,3.),(8.,19.)]:
        q=tail(u0)/tail(t)
        K1=1/(a(t)*tail(t))
        K2=1/(a(u0)*tail(u0))
        z,wgt=quad(120,t,u0)
        direct=1/(a(t)*a(u0)*np.sum(wgt/a(z))**2)
        np.testing.assert_allclose(direct,K1*K2*q/(1-q)**2,rtol=1e-10)
        assert 0<q<=np.exp(t-u0)
    print('J5 three conformal gaps matched')
if __name__=='__main__':
    checks()
