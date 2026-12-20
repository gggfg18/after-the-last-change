"""Dimensionless, SI and stochastic-model checks for C1–C8. No external data."""
from math import exp, expm1, log, pi, sqrt
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import spence, zeta
import numpy as np

def integral(f,a,b):
    return quad(f,a,b,epsabs=1e-11,epsrel=1e-11,limit=180)[0]

def bose(x):
    return exp(-x)/(-expm1(-x))

def F(x):
    return -x*log(-expm1(-x))+spence(-expm1(-x))

for x in (.001,.1,1.,3.,10.):
    assert abs(F(x)-integral(lambda u:u*bose(u),x,np.inf))<1e-10
root=brentq(lambda x:2*F(x)-x*x*bose(x),1,5)
fixed=root**2*F(root)
def peak(j):
    x=brentq(lambda h:j*(-expm1(-h))-h,1,j)
    return x,x**j*bose(x)
x4,M4=peak(4)
x5,M5=peak(5)
assert fixed<M4/2
print("C2,C3  x_fixed, fixed, x4, M4/2, x5, M5:",root,fixed,x4,M4/2,x5,M5)
# Check the integrated kernel and its maximum from independently integrated bands.
for A in (1.,2.,5.):
    for w in (.125,.5,1.,1.8,2.,4.,8.):
        v=integral(lambda a:a*w**4*bose(a*w),A,np.inf)
        assert abs(v-w*w*F(A*w))<1e-10
        assert v<=fixed/A**2+1e-11
    assert abs(integral(lambda a:a*(x4/a)**4*bose(x4),A,np.inf)-M4/(2*A**2))<1e-10
widths=[.2,.02,.002]
means=[integral(lambda w:w*w*F(w),root-h,root+h)/(2*h) for h in widths]
assert means[0]<means[1]<means[2]<fixed and fixed-means[2]<2e-6
# CODATA SI units; T from Fixsen (2009), temperature only a model input.
c=299792458.
hbar=6.62607015e-34/(2*pi)
kb=1.380649e-23
G=6.67430e-11
T0=2.72548
w0=kb*T0/hbar
density=2*zeta(3)/pi**2*(w0/c)**3
rho=pi**2*hbar*w0**4/(15*c**3)
Hrad=sqrt(8*pi*G*rho/(3*c*c))
K4=M4*w0**4/(2*pi**3*c**3)
K5=M5*hbar*w0**5/(2*pi**3*c**3)
print("C1,C2  n, rho, H_rad, N/m2 plane, bound per m3 of wavelength budget:",density,rho,Hrad,c*density/(4*Hrad),K4/(2*Hrad))
# C4: incident beam direction is integrated in the cosmic frame.
for beta in (0.,.1,.5,.99,.999):
    g=1/sqrt(1-beta**2)
    average=integral(lambda mu:(g*(1-beta*mu))**2/(2*g),-1,1)
    assert abs(average/g-(1+beta*beta/3))<1e-10
    for mu in [-1.,-.1,.5,1.]:
        D=g*(1-beta*mu)
        for j in (4,5):
            # Integrate a unit wavelength budget over 1<=rest frequency<=2
            v=integral(lambda w:D/g*w**(j-2)*bose(w)*(D*w)**2,1/D,2/D)
            v2=integral(lambda u:u**j*bose(u/D)/(g*D**(j-2)),1,2)
            assert abs(v-v2)<=1e-8*max(1,v2)
            assert v<=peak(j)[1]*D**2/g*(1+1e-11)
# C5: compare a saturating differential equation against its upper envelope.
for s in (.01,.1,1.):
    b5=4*s*K5/(3*c*c)
    gain=exp(b5/(3*Hrad))
    value=integral(lambda a:exp(b5*(1-a**-3)/(3*Hrad))*a**-3,1,np.inf)
    assert value<=gain/2
    print("C5  eta m3/kg, b5/(3Hrad), gain:",s,b5/(3*Hrad),gain)
# C6: power and count use the same band by independent integration.
for r in (-2.,-1.,0.,.5,1.,1.5,2.):
    for y in (.2,3.,8.):
        a=exp(y)
        for j in (2,3):
            lhs=integral(lambda w:w**j*bose(a*w)*a*(1+y)**r,1/a,2/a)*a*a
            rhs=integral(lambda x:x**j*bose(x),1,2)*(1+y)**r*a**(2-j)
            assert abs(lhs/rhs-1)<1e-9
# C7: check the high wavelength record probability and inequalities.
band=integral(lambda x:x**2*bose(x),1,2)
for h in (.05,.1,.4,.65):
    ph=integral(lambda x:x**2*bose(x),1,exp(h))/band
    assert h*bose(2.)/band<=ph<=1
# C8: aggregate Poisson affinity by summing PMFs and compare to its closed form.
for a,b in ((.2,.3),(2,5),(20,28),(40,50)):
    q=exp(-(a+b)/2)
    val=q
    for i in range(1,300):
        q*=sqrt(a*b)/i
        val+=q
    assert abs(val-exp(-.5*(sqrt(a)-sqrt(b))**2))<1e-12
for r in (0.,.5,1.,1.5,2.):
    y=1e5
    f=lambda y:expm1((r+1)*log(1+y))/(r+1)
    diff=(sqrt(f(y+2))-sqrt(f(y)))**2
    assert abs(diff/((r+1)*y**(r-1))-1)<1e-4
print("C6-C8  band integral, geometric-grid checks and Poisson affinities OK")
# C9: compare the two integrations of the triangular avoidance measure.
def g(z):
    return exp(3*z)*bose(exp(z))/band
L=log(2.)
assert abs(integral(g,0,L)-1)<1e-10
for y in (4.,44.,444.,4444.):
    # lambda(y)=(1+y)^2, K(s)=int_0^s g(z)*int_0^(s-z) lambda(y-u)du dz
    b=1+y
    def triangle(s):
        return integral(lambda z:g(z)*(s-z)*(b*b-b*(s-z)+(s-z)**2/3),0,s)
    if y<10:
        for h in [.04,.3,L]:
            B=integral(lambda u:(b-u)**2*integral(g,0,h-u),0,h)
            assert abs(B-triangle(h))<1e-11
    ratio=integral(lambda z:g(z/b)*exp(-triangle(z/b)),0,min(30.,b*L))/sqrt(pi*g(0)/2)
    print("C9  y, j(y) / prediction",y,ratio)
assert abs(ratio-1)<1e-3
# C10: quantization commutes with recording the largest label.
for y in (1,10,100):
    marks=np.random.default_rng(5).uniform(-L,y,size=500)
    def cell(z):
        if z<0:return -1.
        i=int(z);k=1+int(log(i+1.))
        return i+int((z-i)*k)/k
    rounded=np.array([cell(x) for x in marks])
    saved=np.maximum.accumulate(rounded)
    assert np.allclose(saved,[cell(x) for x in np.maximum.accumulate(marks)])
    assert np.count_nonzero(np.diff(saved)>0)<=sum(1+int(log(i+1.)) for i in range(y))
print("C10  quantized record update bounds OK")
