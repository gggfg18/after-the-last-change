"""Independent checks for C1-C6. Quadratures here are numerical tests, not proofs."""
from math import exp, factorial, log, log1p, pi, sin, sqrt
from statistics import NormalDist
from fractions import Fraction
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import zeta, roots_legendre


def elapsed():
    # Compare the original coordinates before passing to cumulative rate.
    for i in range(1, 13):
        def arrival(u):
            return exp(-u) * u**(i-1) / factorial(i-1) * (.4+.1*sin(11*u))
        a = quad(lambda t: arrival(1-(1+t)**-2)*2/(1+t)**3, 0, np.inf, epsabs=1e-20)[0]
        b = quad(lambda s: arrival(1-(1-s)**2)*2*(1-s), 0, 1, epsabs=1e-20)[0]
        assert abs(a-b) < 1e-9*b
    print('C1-C2: 12 two-geometry arrival and label probabilities agree.')


def calibration():
    # Check the scales by comparing discrete sums to integrals at both endpoints.
    z=NormalDist().inv_cdf(.60)
    a=.25
    for gamma in (.25, .5):
        v=1e8
        N=round((z/a)**2*v**(2*gamma) if gamma<.5 else (exp((z/a)**2)-1)*v)
        def area(v):
            if gamma==.5:
                return a*a*log1p(N/v)
            return a*a*((v+N)**(1-2*gamma)-v**(1-2*gamma))/(1-2*gamma)
        # Integral comparison traps the sum, using decreasing probability.
        assert abs(area(v+1)-z*z)<1e-5 and abs(area(v)-z*z)<1e-5
    for gamma in (.55,.85,1.1):
        v=1e5
        A=zeta(2*gamma,v+1)*a*a
        assert abs(A/(a*a*v**(1-2*gamma)/(2*gamma-1))-1)<1e-5
    # Exact likelihood product comparison on a finite product space.
    x=1-2*((np.arange(4096)[:,None]>>np.arange(12))&1)
    for v in (2.,10.,100.):
        b=a/(v+np.arange(1,13))**.65
        err=np.prod(1+2*b*x,axis=1)-1-2*x@b
        assert abs(np.mean(err**2)-(np.prod(1+4*b*b)-1-4*b@b))<2e-14
    print('C4: critical and off-critical scales, product likelihood identities checked.')


def boxes():
    j=np.arange(1,3001)
    q,w=roots_legendre(36)
    v=(q+1)/2
    # Compare actual singleton integrals with the cancelling bound.
    def g(y):return .5/(y*np.sqrt(1+2*np.log(y)))
    z=g(j[:,None]+v[None,:])@(w*np.sin(2*pi*v))/2
    m=2*np.log1p(1/j)
    assert (np.abs(z)<=g(j)-g(j+1)).all()
    assert ((1-(1+m)*np.exp(-m))<=2/j**2).all()
    # At J=10^6 use exact rational arithmetic for the coarse bound.
    assert Fraction(1,2)+Fraction(9,4*10**6)==Fraction('0.50000225')
    J=1e6
    v=1+2*log(J)
    lead=.25/(2*pi*J*sqrt(v))
    assert abs(lead-7.44e-9)<.01e-9
    print('C5-C6: 3000 period checks. Leading term at J=10^6 =', lead)


def projection():
    # Check the full finite-word distribution by integrating its Walsh moments.
    # First 2 direct marginal tests use separate oscillatory quadrature.
    a=.25
    def wave(y):return 2*a*sin(2*pi*y)/sqrt(1+2*log(y))
    def single(y,j,with_arrival=True):
        def f(z):
            h=2*log(z/y)
            return 4*a*(exp(-h) if with_arrival else 1)*h**(j-1)/factorial(j-1)/(z*sqrt(1+2*log(z)))
        return quad(f,y,np.inf,weight='sin',wvar=2*pi,epsabs=2e-12,limlst=180)[0]
    n=5
    ids=np.arange(2**n)
    prev=ids>>1
    odd=np.array(ids&1,dtype=bool)
    def rhs(y,c):return (2/y)*(c-c[prev]*np.where(odd,wave(y),1.))
    # Artificial terminal data at a large y, exact singletons, independent others.
    # Comparing two terminal points checks sensitivity to the truncation.
    def solve(Y):
        c=np.ones(2**n)
        for j in range(n):
            c[(ids>>j)&1==1]*=single(Y,j+1)
        values=solve_ivp(rhs,(Y,7.),c,method='DOP853',t_eval=starts,rtol=4e-11,atol=2e-14)
        assert values.success
        return values.y.T
    starts=[200.,100.]+[k+r for k in (80.,40.,20.,10.) for r in (.25,0.)]
    coeff=solve(800.)
    coeff2=solve(1050.)
    assert np.max(np.abs(coeff-coeff2))<1e-9
    basis=np.array([[(-1)**int(i&j).bit_count() for i in ids] for j in ids])
    for y,c in zip(starts,coeff2):
        assert abs(c[1]-single(y,1))<1e-10 and abs(c[2]-single(y,2))<1e-10
        Q,R=single(y,1,False),single(y,2,False)
        vals=basis@c
        assert vals.min()>0 and abs(vals.mean()-1)<1e-12
        full=np.mean(abs(vals-1))/4
        chosen=max(abs(c[1]),abs(c[2]))/4
        asym=max(abs(Q-R),abs(R))/4
        v=1+2*log(y)
        assert full>=chosen-1e-12 and full<=.5*(4+2*a)/int(y)
        assert abs(full-asym)<a*a/(y*y*v)+a/(y**3*sqrt(v))
        if y>=100:
            assert np.all((vals-1)*basis[:,1]>0)
            assert np.abs(vals-1-Q*basis[:,1]).max()<62*a/y**2/sqrt(v)
            assert abs(full-a/(2*pi*y*sqrt(v)))<=4/(pi*y)*a/(2*pi*y*sqrt(v))
            print('C7 first-color optimality for all 32 five-symbol words passed at J =',y)
        print('C6 y=%g, best of first two %.8g, five symbols %.8g, asymptotic %.8g'%(y,chosen,full,asym))


if __name__=='__main__':
    elapsed()
    calibration()
    boxes()
    projection()
