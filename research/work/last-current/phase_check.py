"""Independent checks of C and E in conformal variables. No network or external data."""
import math as m
from scipy.integrate import quad,solve_ivp
from scipy.optimize import brentq
import numpy as np
from scipy.linalg import expm
def curve(L,p):
    H=L**p-p*L**(p-1)+4/L**p
    x=L-.5*m.log1p(L**(2*p)/4)
    w=2/L**p
    dx=1-p/L/(1+w*w)
    return x,H,w,dx
worst=0.
for p in (1.001,1.01,1.1,1.5,2.,3.,5.):
    for L in np.geomspace(max(8.,4*p),200,45):
        x,H,w,dx=curve(L,p)
        assert x>1.4 and H>0 and dx>0
        e,m0=.5*L**p*m.exp(-L),m.exp(-L)
        de=(p/L-1)*L**p*e
        dm=-L**p*m0
        err=max(abs(de-2*m0+H*e)/(H*e),abs(dm+2*e)/e,abs((1+w*w)*dx*L**p/H-1),
                abs((-p*w/L)/dx-w*(1+w*w)+2*(1+w*w)**2/H))
        worst=max(worst,err)
        assert err<1e-11
        assert abs(np.log(np.hypot(e,m0))+x)<1e-12
        # C4 thermal exchange, one unit comoving volume
        assert abs((e*de+m0*dm)/(H*e*e)+1)<1e-11
print('315 amplitude, entropy and ODE checks. Relative residual',worst)
for L in (6,8,15,20,35,70):
    x,H,w,dx=curve(L,2)
    inv=lambda t:brentq(lambda q:curve(q,2)[0]-t,5,t+100)
    def kernel(u):
        q=inv(u+x); _,h,v,_=curve(q,2)
        return m.exp(-u)*(2*(1+v*v)**2/h-v**3)
    assert abs(quad(kernel,0,50,epsabs=1e-14)[0]-w)<1e-12
    # Compare the late constant law from E8 with its two real eigenmodes
    A=np.array([[-H,2],[-2,0]])
    a=(H+m.sqrt(H*H-16))/2;b=4/a
    ms=(a*w-2)/(a-b);mf=w-ms
    for t in np.linspace(0,2/L,21):
        y=expm(t*A)@np.array([1,w])
        fast=mf*m.exp(-a*t);slow=ms*m.exp(-b*t)
        assert np.linalg.norm(y-[(a*fast+b*slow)/2,fast+slow])<5e-13
    y=expm(A/L)@np.array([1,w])
    print('Cap ell',L,'energy fraction at old stopping time',float(y@y)/(1+w*w))
    assert 0<y@y<1
# E5-E6: integrate independently in slow variables, not the asymptotic expression
def d(t,y):
    x,v=y
    L=brentq(lambda q:curve(q,2)[0]-x,5,x+100)
    h=curve(L,2)[1]
    return [h*v*v/(1+v*v),2*(1+v*v)-h*v]
z=solve_ivp(d,(0,1e7),[12.,.01],method='Radau',rtol=1e-9,atol=[1e-9,1e-15],t_eval=[1e4,1e5,1e6,1e7])
assert z.success and np.all(np.diff(z.y[0])>0)
r=z.y[0]**3/(12*z.t)
assert np.all(np.diff(r)>0) and .90<r[-1]<1
print('Slow trajectory x^3/(12 t)',r.tolist())
for a in (0.1,1.,3.999,4.,4.001,15,40):
    A=np.array([[-a,2],[-2,0]])
    for t in np.linspace(0,4,33):
        c=a/2;z=m.sqrt(abs(c*c-4))
        if z==0:f,g=1,t
        elif c>2:f,g=m.cosh(z*t),m.sinh(z*t)/z
        else:f,g=m.cos(z*t),m.sin(z*t)/z
        test=m.exp(-c*t)*np.array([2*g,f+c*g])
        assert np.linalg.norm(test-expm(A*t)[:,1])<1e-11
print('231 constant conductivity checks passed')
