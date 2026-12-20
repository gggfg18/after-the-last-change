"""Trace distance, Jensen-Shannon bounds, Pauli saturation, homogeneous moment constraints."""
import math
import numpy as np
from scipy.linalg import expm
from scipy.special import xlogy
rng=np.random.default_rng(284433)
def distance(x,y):return np.linalg.norm(x-y,ord='nuc')/2
def S(x):
    p=np.maximum(np.linalg.eigvalsh(x),0.)
    return -sum(xlogy(p,p))
def cut(x):
    m=x.reshape(2,3,2,3)
    return np.trace(m,axis1=1,axis2=3), np.trace(m,axis1=0,axis2=2)
def I(x):
    a,b=cut(x)
    return S(a)+S(b)-S(x)
def g(d):return math.log(2)+sum(xlogy(p,p) for p in [(1+d)/2,max(0,(1-d)/2)])
def sample():
    a=rng.normal(size=(6,6))+1j*rng.normal(size=(6,6));a=a@a.conj().T
    return a/a.trace()
def js(x,y):return S(.5*(x+y))-.5*(S(x)+S(y))
for _ in range(140):
    x,y=sample(),sample()
    u,v=cut(x);r,s=cut(y)
    d=distance(x,y)
    assert js(x,y)+1e-12>=g(d)
    assert abs(.5*(I(x)+I(y))+js(u,r)+js(v,s)-I((x+y)/2)-js(x,y))<1e-11
    assert I(x)+I(y)+1e-12>=max(0,d-distance(u,r)-distance(v,s))**2
X=np.array([[0.,1.],[1.,0.]])
for d in np.linspace(0,1,41):
    rho=(np.eye(4)+d*np.kron(X,X))/4
    H=np.diag([1.,1.,0.,0.])
    for t in (.2,.85,4.,6.23):
        U=expm(-1j*H*t)
        V=expm(-1j*H*(t+np.pi))
        r=U@rho@U.conj().T;s=V@rho@V.conj().T
        assert abs(distance(r,s)-d)<1e-12 and abs(js(r,s)-g(d))<2e-12
V=2*math.pi**2
for a in [0.3,1.,10.]:
    m=V*a
    c=np.diag(np.sqrt(np.arange(1,14)),1)
    Q=(c+c.T)/np.sqrt(2*m*a**3);P=(c-c.T)*np.sqrt(m*a**3/2)/1j
    for t in np.linspace(0,2,25):
        z=np.zeros(14,dtype=complex);z[0]=1/np.sqrt(2);z[3]=np.exp(-3j*m*t)/np.sqrt(2)
        f=lambda A:np.vdot(z,A@z)
        assert np.allclose([f(Q@Q),f(Q@P+P@Q),f(P@P)],[2*V/(m*a)**2,0.,2*V*a**4])
        assert np.isclose(f(Q@Q@Q),np.sqrt(6)*np.cos(3*m*t)/(2*m*a**3)**1.5)
print('140 random pairs; 164 trace-distance saturations; 75 second and third moments.')
