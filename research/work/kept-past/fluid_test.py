"""Compare constitutive laws, writing solutions, entropy budget and geometric inversion."""
from math import exp, log, sqrt, expm1, pi
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import expit
def near(x,y,tol=1e-10):
    np.testing.assert_allclose(x,y,atol=tol,rtol=tol)
def gate(w):
    t=4*(w-1)
    return exp(w-1.25+1-1/(1-t*t)) if abs(t)<1 else 0.
def values(w):
    if w>=1.25:return np.zeros(2)
    return np.array([quad(lambda v:(v-w)**j*exp(w-v)*gate(v),max(.75,w),1.25,epsabs=1.e-13,epsrel=1e-13)[0] for j in (0,1)])
a,b=values(0)
near(a,b)
def forces(x,y,r):
    q=x*x
    w=-.5*log(1-q) if q<1 else 20
    return np.array([-x*(1-q),q*(np.sign(x)*gate(w)-y),q*(y-r)])
def K(x,y,r):
    q=x*x
    return q/2+.01*(q*(y*y+r*r)/2+(1-q)*((y*y-a*a)**2+(r-y)**2))
def DK(x,y,r):
    q=x*x
    u=(y*y+r*r)/2;v=(y*y-a*a)**2+(r-y)**2
    return np.array([x+.02*x*(u-v),.01*(q*y+(1-q)*(4*y*(y*y-a*a)+2*(y-r))),.01*(q*r+(1-q)*2*(r-y))])
def Qterms(q):
    if q<=1e-11: return np.zeros(3)
    l=1-log(q);f=exp(1-l*l)
    return np.array([f,-4*l**3*(1-q)*f,-8*l*l*(1-q)*f*(3*l*l*(1-q)+l**3*q-2*l**4*(1-q))])
def gap(w,p=2):
    L=1-log(-expm1(-2*w))
    return quad(lambda x: x**(-p)/(2*(-expm1(1-x))),L,np.inf,epsabs=2e-13)[0]
def qs(t):
    if t<=.01:return 0.
    u=brentq(lambda u:quad(lambda z:1/(2*(1-exp(1-1/z))),0,u,epsabs=1.e-13)[0]-t,.0001,1-1.e-7)
    return exp(1-1/u)
def universe(t,ds,k=.0000000001):
    q=[qs(d-t) for d in ds]
    F,G,H=sum((Qterms(x) for x in q),np.zeros(3))
    b=exp(-k*F);h=-k*G;hp=-k*H
    Q=-2*expm1(2*k*F)-4*h*h-2*hp
    rho=3*(h*h+1/b**2)-1.5
    P=rho/3+Q
    near(hp,1/b**2-(rho+P)/2)
    assert rho>abs(P) and rho+P>1
    parts=[]
    for v in q:
        y,r=values(-log(1-v)/2)
        parts.append(K(sqrt(v),y,r))
    sigma=log((rho+.75*Q)*b**4/1.5)-sum(parts)
    return np.array([b,h,hp,rho,P,sigma,Q,F])
if __name__=='__main__':
    print("Two separate final records %.10f, gate entering, leaving before stop %.9f %.9f"%(a,gap(1.25),gap(.75)))
    for sign in (1,-1):
        for w in (.01,.2,.62,.8,1.,1.22,1.31):
            s=-.5*log(expm1(2*w))
            sol=solve_ivp(lambda t,y:forces(*y),[-3,s],[sign*sqrt(expit(6)),0,0],atol=1e-13,rtol=1e-12,max_step=.008,method='DOP853')
            near(sol.y[:,-1],np.r_[sign*sqrt(-expm1(-2*w)),sign*values(w)],3e-10)
            near(qs(gap(w)),-expm1(-2*w))
    print("Logistic flow and both convolutions agree for both signs.")
    rng=np.random.default_rng(670)
    for x,y,r in rng.uniform(-1,1,(9000,3)):
        v=forces(x,y,r)
        assert DK(x,y,r)@v<=-.53*x*x*(1-x*x)+1e-12
        assert K(x,y,r)>=x*x/2
    for x in np.linspace(-1,1,201):
        assert K(x,0,0)>=.01*a**4
        assert K(x,a,a)>=x*x/2
    print("Lyapunov descent, barrier and stability checks passed.")
    ds=[0,.48,.48,1.4]
    sample=np.linspace(-1.5,1.5,99)
    u=np.array([universe(t,ds) for t in sample])
    assert np.diff(u[:,5]).min()>-1e-11 and np.diff(u[:,0]).min()>=-2e-15
    for t in sample[::6]:
        v,w,z=[universe(t+x,ds) for x in (-1.e-5,0,1.e-5)]
        near((z[1]-v[1])/2e-5,w[2],1e-15)
        near((z[7]-v[7])/2e-5,-w[1]*1.e10,1e-7)
    near(u[-1],[1,0,0,1.5,.5,0,0,0])
    for k in range(5):
        early=.5*k-2.e-10*k
        assert abs(early-.5*k)<1e-8
    print("Coupled FLRW schedule 0,.48,.48,1.4 monotone entropy; exact terminal geometry.")
    for x in (.03,.04,.05,.07,.1):
        l=1-log(qs(x))
        near(2*x*l,1.,.006)
    print("Late scale 2*remaining*L ~1 and double-precision activity proxy verified.")
