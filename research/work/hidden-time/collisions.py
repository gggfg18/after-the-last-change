"""Deterministic checks for D. These finite tests do not prove the ancient-solution result."""
from math import exp, expm1, factorial, isclose, log, lgamma, pi
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_laguerre, roots_legendre

def near(a, b, tol=1e-11):
    assert isclose(float(a),float(b),rel_tol=tol,abs_tol=tol), (a,b)

def H(z):
    t=np.asarray(z,dtype=float)
    s=np.maximum(t,0.03)
    regular=2*(s+np.expm1(-s))/(s*s)
    series=1.0
    # Truncate at n=9: the remainder is tiny for z<0.03
    for j in range(9,0,-1):
        series=1-t*series/(j+2)
    return np.where(t<.03,series,regular)

def F(k,q):
    w=q/(1+k*q)
    return (1-(1-k)*w)/(1+k*q)

def spectrum(k,r):
    return ((4*k-3)/k**4+(1-k)*r/k**5)*np.exp(-r/k)

# D2-D3. Average outgoing Z over incoming angle and centre-of-mass angle.
c,wc=roots_legendre(60)
w=wc/2
incoming=w*(1-c)
v=(1+c)/2
near(incoming.sum(),1)
samples=0
for x in [.1,1.,5.,13.]:
    for y in [.5,1.,6.]:
        a=x+y
        R=np.sqrt(x*x+y*y+2*x*y*c)
        z=(a+R[:,None]*c[None,:])/2
        weight=incoming[:,None]*w[None,:]
        # Simultaneous on-shell and four-momentum conservation after boost.
        p_par=(R[:,None]+a*c[None,:])/2
        p_perp2=(a*a-R[:,None]**2)*(1-c[None,:]**2)/4
        assert np.max(np.abs(z*z-p_par*p_par-p_perp2)) < 2e-12
        assert np.max(np.abs((a-z)**2-(R[:,None]-p_par)**2-p_perp2)) < 2e-12
        for j in range(14):
            m=2*factorial(j+2)/(j+1)*sum(x**i*y**(j-i)/
                 (factorial(i+2)*factorial(j-i+2)) for i in range(j+1))
            near(m,np.sum(weight*z**j))
            samples+=1
        for q in [.01,.25,1.,6.]:
            near(np.sum(weight*H(q*z)),np.sum(w*H(q*v*x)*H(q*v*y)))
            samples+=1
print('D2-D3: incoming and outgoing angles, moments and bounded transforms',samples)

# D4. Check original energy spectrum and transform equation by integrating.
nodes,lweights=roots_laguerre(95)
for k in [.75,.76,.811,.89,.95,.99,1.]:
    r=k*nodes
    pm=lweights*r**2*k/2*((4*k-3)/k**4+(1-k)*r/k**5)
    assert np.min(pm)>=0
    for j in range(11):
        near(2*np.dot(pm,r**j)/factorial(j+2),k**j+j*(1-k)*k**(j-1))
    for q in [.01,.2,.9,2.5,4.]:
        near(np.dot(pm,H(q*r)),F(k,q))
        rhs=-F(k,q)+np.dot(w,F(k,q*v)**2)
        near(rhs,(1-k)**2*q*q/(3*(1+k*q)**3))
assert spectrum(.749,.0001)<0
print('D4: 77 independent spectral moments, 35 Boltzmann transform equations')

def entropy(k):
    def integrand(r):
        y=((4*k-3)/k**4+(1-k)*r/k**5)*exp(-r*(1-k)/k)
        term=y*log(y)-y+1 if y>0 else 1
        return r*r*exp(-r)*term/2
    return quad(integrand,0,90,epsabs=1e-14,epsrel=1e-10)[0]

def production(k):
    # Direct four-fold collision integral in equilibrium variables.
    # Use incoming gamma measures and integrate scattering angles separately.
    u,z=roots_legendre(22)
    r,beta=roots_laguerre(27)
    x,y,c0,w0=np.ix_(r,r,u,u)
    A=x+y
    R=np.sqrt(x*x+y*y+2*x*y*c0)
    E=(A+R*w0)/2
    a0,a1=(4*k-3)/k**4,(1-k)/k**5
    B=(a0+a1*x)*(a0+a1*y)
    C=(a0+a1*E)*(a0+a1*(A-E))
    b1,b2,b3,b4=np.ix_(beta*r*r/2,beta*r*r/2,z*(1-u)/2,z/2)
    return np.sum(b1*b2*b3*b4*np.exp(-A*(1-k)/k)*(B-C)*np.log(B/C))/4

last=1.
for k in [.8,.87,.9,.95,.98,.995]:
    rel=entropy(k)
    assert 0<rel<last
    last=rel
    h=.00001
    derivative=(entropy(k+h)-entropy(k-h))/(2*h)
    prod=production(k)
    assert prod>0
    near(prod,-derivative*(1-k)/6,3e-8)
assert abs(last/(1-k)**4-3)<.01
print('D5: 6 strict entropy-production checks, last relative-entropy coefficient %.7f' %
      (last/(1-k)**4))

# D6-D7. Mixing estimate for a fixed shift of the Poisson-gamma law.
# Check the weighted moment of the same Markov operator independently.
last=3.
for t in [1,3,10,30,100,300]:
    j=np.arange(int(5*t)+80)
    prob=np.array([exp(-t+i*log(t)-lgamma(i+1)) for i in j])
    near(sum(prob),1)
    near(np.dot(prob,(2/3)**j),exp(-t/3))
    gradient=[2.,2.]+[min(2.,4*exp((i-1)*(log(i-1)-1)-lgamma(i))) for i in j[2:]]
    tv=float(np.dot(prob,gradient))
    assert 0<tv<last
    last=tv
print('D6-D7: compound Poisson semigroup and unit shift upper bound at 300 = %.7f'%last)

# D8-D10. The input geometry is the one verified in LC03-LC05.
def rate(L):
    b=exp(-exp(-L*L))
    chi=-expm1(1-1/(11-L)) if L<11 else 1.
    return b**(-3)*expm1(10-L)**2/(L*L*chi)
u0=quad(rate,10,11,epsabs=1e-14)[0]+quad(rate,11,np.inf,epsabs=1e-14)[0]
assert .07<u0<.12
for eps in [1e-3,1e-6,1e-8]:
    near(rate(10+eps)/eps,1/100,4e-5)
n0=1/12
near(8*pi/(96*pi),n0)
near(3*n0+5/4,1.5)
near((3*n0+5/4)/3,.5)
def m2(s):
    return 1-exp(-(u0+s)/3)/64
for s in [0,1,4,9,18]:
    delta=1.25
    near(3*log((1-m2(s))/(1-m2(s+delta))),delta,2e-10)
print('D8-D10: full past exposure %.12f, M2(0) %.12f, 5 interval recoveries'%(u0,m2(0)))
