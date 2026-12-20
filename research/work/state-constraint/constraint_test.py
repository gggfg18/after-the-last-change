"""Independent finite checks. The spectral matching example is a finite network,
not a numerical assertion of the continuum inverse theorem."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import root
from math import cos, sin, tan, atan, asinh, sqrt, pi, exp, log

mu=lambda q:8/(3*pi)*(1+q*q)**-3
assert abs(quad(mu,-np.inf,np.inf)[0]-1)<2e-13
for gamma,primitive in [(0,lambda x:x),(1,asinh),(2,atan)]:
    for Q in (.1,.5,1,4,10,100):
        distance=quad(lambda x:(1+x*x)**(-gamma/2),0,Q)[0]
        assert abs(distance-primitive(Q))<3e-12
    def prob(q):
        return mu(q)*q*q/(1+q*q)
    assert abs(quad(prob,-np.inf,np.inf)[0]-1/6)<1e-12
    print('gamma =',gamma, 'd(0,100) = %.7f'%distance,'same static probability 1/6')
# Mapping to the round sphere. Test the radial equation on a nonconstant function.
for q in np.linspace(-5,5,81):
    t=atan(q)
    assert abs(mu(q)*(1+q*q)-8/(3*pi)*cos(t)**4)<1e-13
    # In q coordinates M=-a^2 D^2 + 2q(1+q^2)D, acting on sin(arctan q).
    f1=(1+q*q)**-1.5
    f2=-3*q*(1+q*q)**-2.5
    assert abs(-(1+q*q)**2*f2+2*q*(1+q*q)*f1-5*sin(t))<2e-12
    for c in (.4,1,1.7):
        K=(1-c*c*sin(t)**2)/(c*cos(t))**2
        assert abs(8+12*K-(20+12*(c**-2-1)/cos(t)**2))<2e-12
# Resonant pendulum branch on the incoming and absorbed arcs.
for s in np.linspace(-6,6,101):
    q=4*atan(exp(s))-pi
    p=2/np.cosh(s)
    assert abs(p*p/2+1-cos(q)-2)<1e-12
    assert abs(-2*np.tanh(s)/np.cosh(s)+sin(q))<1e-12
    assert (q>=0)==(s>=0)
# Local inverse: derivative of a compactly supported C^1 test bump.
for gamma in (0,1,2):
    p=lambda x:mu(x)*(1+x*x)**gamma
    w=lambda y:(-4*y*(1-y*y))**2
    Z=quad(w,-1,1)[0]
    for q in (0.,.5,2.):
        def err(ep):
            est=quad(lambda y:p(q+ep*y)*w(y),-1,1)[0]/Z
            return abs(est/p(q)-1)
        assert err(1e-4)<2e-8 and err(1e-4)<err(.01)
for alpha in (.1,.5,.9):
    # x=exp(-t)
    val=quad(lambda t:exp(-t*(1-alpha)/2),0,np.inf)[0]
    assert abs(val-2/(1-alpha))<1e-10
print('Pendulum, weighted radial operator, sectional curvature, local recovery and endpoint integrals verified.')
# Finite network analogue of flux compensation. Every node has unit mass.
links=np.ones(29)
B=np.diff(np.eye(30),axis=0)
levels=(.04,.3,1.2)
def read(edges,lam):
    A=B.T@(edges[:,None]*B)+lam*np.eye(30)
    v=np.r_[1.,np.linalg.solve(A[1:,1:],-A[1:,0])]
    return A[0]@v,(B@v)**2
def response(edges):
    return np.array([read(edges,lam)[0] for lam in levels])
J=np.array([read(links,lam)[1][:3] for lam in levels])
assert abs(np.linalg.det(J))>1e-6
for j in range(3):
    bump=np.eye(29)[j]*1e-5
    assert np.allclose((response(links+bump)-response(links-bump))/2e-5,J[:,j],rtol=2e-6)
target=response(links)
def new_edges(c):
    x=links.copy()
    x[0:3]+=c
    x[16:]=4.
    return x
def residual(c):
    return response(new_edges(c))-target
sol=root(residual,np.zeros(3))
x=new_edges(sol.x)
assert np.linalg.norm(residual(sol.x))<1e-11 and min(x)>.95
assert abs(read(x,.009)[0]-read(links,.009)[0])>1e-5
print("Finite network: three fluxes agree to 1e-11; a fourth differs by more than 1e-5.")
# NC57-60. Use the log-log cutoff itself to avoid underflow.
def counts(K,a,b,compact=False,tilted=False):
    acc=0
    for k in range(1,K+1):
        xx=(np.arange(k if compact else min(k*k, int((b+2)*k)))+.5)/k
        if compact:xx=xx/(1-xx)
        if tilted:
            # A smooth adapted chart h(x,y)=asinh(x)+0.2*y1; unchanged transverse chart, window [0,2).
            ys=np.exp(-np.exp(np.minimum(9,k*k/2+np.arange(len(xx))/(2*k))))
            keep=(np.arcsinh(xx)+.2*ys>=asinh(a))&(np.arcsinh(xx)+.2*ys<asinh(b))
        else:keep=(a<=xx)&(xx<b)
        acc+=np.count_nonzero(keep)
    return acc
for bounded,ratio in ((False,1.),(True,3.)):
    for tilted in (False,True):
        K=1024
        left=counts(K,0,1,bounded,tilted)
        right=counts(K,1,2,bounded,tilted)
        if bounded:
            for n in [128,256,512,1024]:
                R=counts(n,0,1,True,tilted)/counts(n,1,2,True,tilted)
                assert 0<3-R<13/n, (n,R)
        assert abs(left/right-ratio)<.016
        print("Neighbouring entries, finite tail",bounded,"adapted chart",tilted,"left/right %.4f"%(left/right))
# NC62-64. The cutoff fixes y and implements a fixed nontrivial interior point
# displacement. A flat sample f=x*exp(-1/y^2) changes uniformly less and less.
def h(x):
    u=1-((x-1)/.75)**2
    return x+.08*exp(1-1/u) if u>0 else x
assert abs(h(1)-1.08)<1e-14
xs=np.linspace(0,2,5001)
assert min(np.diff([h(x) for x in xs]))>0
for delta in [.5,.25,.125,.0625]:
    for y in np.linspace(.03*delta,.98*delta,50):
        w=exp(1-1/(1-(y/delta)**2))
        change=.08*w*exp(-1/y**2)
        assert change<=.08*exp(-1/delta**2)
print("Local stretch retains a 0.08 shift with a flat reading error <= 0.08 exp(-1/delta^2).")
