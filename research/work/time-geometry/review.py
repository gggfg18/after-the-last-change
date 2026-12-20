"""Independent checks of formulas used in the report."""
import numpy as np
from math import cos,cosh,tan,tanh,pi,log,sqrt,exp
from scipy.optimize import brentq, minimize
from scipy.integrate import quad,solve_ivp
from fractions import Fraction as F
def I(f,a=0,b=1):
    v,e=quad(f,a,b,epsrel=2e-12,epsabs=2e-12,limit=200)
    assert e<1e-9*max(1,abs(v))
    return v
p=[F(a,3) for a in [-1,2,2]]
assert sum(p)==sum(a*a for a in p)==1
K=4*sum(a*a*(a-1)**2+sum(a*a*b*b for b in p[:i]) for i,a in enumerate(p))
assert K==F(64,27)
for t in range(1,21):
    assert abs(I(lambda z:1/z,t,3*t)-log(3))<2e-14
print("Kasner K =",K,"/t^4. 20 echo times checked.")
for t in [.001,.2,.5,.98,.999]:
    for sgn in [1,-1]:
        assert abs(I(lambda x: 1/(1+sgn*x),0,t)-sgn*log(1+sgn*t))<1e-12
for a in [-.5,0,.1,1,20]:
    A=1.5
    B=I(lambda v:1/(1+a*v)**2,0,A)
    assert abs(1/B-1/A-a)<1e-12
# Arbitrary curved auxiliary metric h=exp(2 omega)eta on t>=0, omega oscillatory.
# s is h-affine, ds/dt=exp(2 omega). Q = exp(-4omega)(omega_t^2-omega_tt).
# Auxiliary ODE in t is z_tt=2 omega_t z_t-(omega_t^2-omega_tt)z .
def ode(t,state):
    z,zp,y,yp=state
    w1=.23*np.cos(t);w2=-.23*np.sin(t)
    return zp,2*w1*zp-(w1*w1-w2)*z,yp,2*w1*yp-(w1*w1-w2)*y
sol=solve_ivp(ode,[0.,30.],[1.,0.,0.,1.],t_eval=[1.,5.,15.,30.],rtol=1e-12,atol=1e-13,method="DOP853")
assert sol.success
z,_,y,_=sol.y
err=max(abs(.23+z/y-1/sol.t))
assert err<3e-11
print("Null reconstruction finite endpoint identity residual",err)
def exact(T):
    if T==1:return 0.,lambda r:1.,lambda r:0.
    high=T>1
    co,ta,end=(cosh,tanh,20.) if high else (cos,tan,pi/2-.00001)
    u=brentq(lambda u:2*u/(ta(u)+u/co(u)**2)-T,1e-8,end,xtol=2e-14)
    m=1/co(u)**2
    sig=1 if high else -1
    def y(r):return co((2*r-1)*u)/co(u)
    def yp(r):return y(r)*2*sig*u*ta((2*r-1)*u)
    d=4*(1-m-sig*m*m*u*u)
    assert abs(I(lambda r:y(r)**2)*T-1)<1e-12
    assert abs(I(lambda r:yp(r)**2)*4/T-d)<2e-10
    return d,y,yp
for T in [j/10 for j in range(5,61)]+[.1,.999,1.001,8,16]:
    d,_,_=exact(T)
    assert d>=0
    if T>1:assert d<4
print("Independent mass and energy quadrature validated 61 targets.")
def trial(am):
    b=lambda t:t*(1-t)
    f=lambda t:1+am*b(t)*(1+.2*t)
    fp=lambda t:am*((1-2*t)*(1+.2*t)+.2*b(t))
    T=I(lambda t:1/f(t))
    d,Y,Yp=exact(T)
    def defect(t):
        r=I(lambda s:1/f(s),0,t)/T
        return (fp(t)-2/T*Yp(r)/Y(r))**2
    D=I(lambda t:fp(t)**2)
    assert abs(D-d-I(defect))<1e-11
    assert D>d
for a in [-3.,-1.,2.,5.]:trial(a)
print("Positive square identity checked on asymmetric curves.")
# Optimize in the original time coordinate; no solution curve as an initial input.
def approx(T,n=100):
    x=np.arange(1,n)/n
    def full(y):return np.r_[1.,y,1.]
    def fun(y):return n*np.sum(np.diff(full(y))**2)
    def jac(y):return -2*n*np.diff(full(y),n=2)
    def eq(y):return ((1+sum(1/y))/n-T)
    a=brentq(lambda a:eq(1+a*4*x*(1-x)),-.99999,10)
    q=minimize(fun,1+a*4*x*(1-x),jac=jac,method='SLSQP',bounds=[(.001,None)]*(n-1),constraints={'type':'eq','fun':eq,'jac':lambda y:-1/(n*y*y)},options={'ftol':1.e-10,'maxiter':500})
    assert q.success and abs(eq(q.x))<2.e-10, q.message
    return q.fun
for T in [.7,1.5,2.]:
    d,_,_=exact(T)
    a,b=approx(T,36),approx(T,72)
    print("T",T,"exact",d,"SLSQP 36/72",a,b)
    assert abs(b-d)<.002 and abs(b-d)<.35*abs(a-d)
for T in [1.1,2.,3.,5.,10.]:
    assert abs(4*pi/9*(1-4/T**3+3/T**4)-16*pi/3*I(lambda z:z*z*(1-z),1/T,1))<1e-13
print('Fixed proper radius constants checked.')
# Toy spectral density: the normalized prediction for p(E)=E exp(-E).
for t in [.03,.3,1.,3.,9.]:
    C=I(lambda e:e*exp(-e)*np.cos(e*t),0,50)+1j*I(lambda e:e*exp(-e)*np.sin(e*t),0,50)
    assert abs(C-(1-1j*t)**(-2))<1e-12 and abs(C)<1.
print("Fourier check for a positive energy density, no field experiment implied.")

