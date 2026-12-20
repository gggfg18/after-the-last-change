"""Independent finite checks for NT65-74. Run with python -B -W error.

Flat unit three-torus; start late enough that a future reach ball fits.
All source counts concern separate pulses and first arrivals only.
The almost sure quantifiers and dimension bounds in NT67-69 require
the arguments in the text, not a finite spatial or temporal sample.
"""
from math import exp, expm1, log, pi

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq


C = 4*pi/3


def near(x, y, tol=2e-10):
    np.testing.assert_allclose(x, y, atol=1e-17, rtol=tol)


def integrate(f, a, b):
    return quad(f, a, b, epsabs=1e-19, epsrel=5e-12, limit=250)[0]


def radius(t, beta):
    return t**(1-beta)/(beta-1)


def log_moment(t0, T, power):
    # Integral of t^(power-1) from t0 to T.
    return (log(T/t0) if power == 0 else
            t0**power*expm1(power*log(T/t0))/power)


def shell(t0, T, beta, m, strength):
    """Compare volume of sources in flight, new emissions, and arrival CDF."""
    h = beta-1
    assert h > 0 and m > 4 and radius(t0,beta) <= .5
    power = 3*beta-m
    scale = C*strength/h**3
    rt = radius(T,beta)
    # Count photons still in flight at T. Integrate over log emission time.
    # a^3 - (a-b)^3 = b(3a(a-b)+b^2), avoiding loss for small b.
    def at_time(s):
        a = radius(exp(s),beta)
        return C*strength*exp((1+power)*s)*rt*(3*a*(a-rt)+rt*rt)
    old = integrate(at_time,log(t0),log(T))
    analytic = scale*sum(coeff*T**(-n*h)*log_moment(t0,T,4-m+n*h)
                         for n,coeff in ((1,3),(2,-3),(3,1)))
    near(old, analytic)
    bound = scale*T**(-h)*log_moment(t0,T,beta+3-m)
    assert bound*(1-1e-12) <= old <= 3*bound*(1+1e-12)
    # Direct independent integral from T to infinity.
    new = integrate(lambda t: C*strength*t**power*radius(t,beta)**3,
                    T,np.inf)
    near(new,scale*T**(4-m)/(m-4))
    # Arrival by T comes from the inner ball of each past light cone.
    received = integrate(lambda t: C*strength*t**power*(radius(t,beta)-rt)**3,
                         t0,T)
    total = scale*t0**(4-m)/(m-4)
    near(old+new+received,total)
    return old,new


def horizon_checks():
    for beta,m,t0 in [(1.5,4.25,32.),(1.5,4.5,32.),(2.,5.,2.),
                      (2.,6.,2.),(2.,7.,2.),(2.,8.,2.),(3.,5.,2.)]:
        for t in (t0,2*t0,7*t0):
            r = radius(t,beta)
            near(integrate(lambda v:v**(-beta),t,np.inf),r)
            for fraction in (.1,.6,.99):
                end = t*(1-fraction)**(-1/(beta-1))
                near(integrate(lambda v:v**(-beta),t,end),r*fraction)
        # On [T,2T], doubling T multiplies each candidate count by 2^d
        # with the exponents checked below. The d=0 case gives log growth.
        dstar = (3*beta+1-m)/(beta-1)
        for power in (0.,3.,max(0.,dstar)):
            def block(T):
                return integrate(lambda t:t**(3*beta-m)*radius(t,beta)**power,
                                 T,2*T)
            near(block(2*t0)/block(t0),2**(3*beta+1-m-power*(beta-1)))
        # The moving-receiver bound uses a ball of twice the base radius.
        def cover(T):
            return C*(2*radius(T,beta))**3*log_moment(T,2*T,3*beta+1-m)
        near(cover(2*t0)/cover(t0),2**(4-m))
        for T in (1.125*t0,2*t0,10*t0):
            shell(t0,T,beta,m,1.25)
    # One random fixed source of unit rate and independent homogeneous
    # emissions have identical first moments. Their temporal laws differ.
    mu = integrate(lambda t:C*radius(t,2)**3,2,4)
    # Given radius d to that source, the visible emission time in [2,4]
    # has length max(0, min(4,1/d)-2). Average over uniform source position.
    def radial(f):
        return C*(.25**3)*f(2)+integrate(
            lambda d:4*pi*d*d*f(1/d-2),.25,.5)
    near(mu,radial(lambda x:x))
    assert radial(lambda x:-expm1(-x)) < -expm1(-mu)
    print('NT65-71: null radii, dyadic powers, shell/arrival partitions and '
          'correlated-source first moments checked.')


def stats(t):
    # Exact tail expectation and its derivatives, beta=2,m=6,A=1,t0=2.
    l = log(t/2)
    M = C*(1.5/t-(1.5+3*l)/t**2-2/t**3)
    dM = C*(-1.5/t**2+6*l/t**3+6/t**4)
    ddM = C*(3/t**3+6*(1-3*l)/t**4-24/t**5)
    return M,-expm1(-M),exp(-M)*dM,exp(-M)*(ddM-dM*dM)


def last_signal():
    near(stats(2)[0],pi/6)
    for t in (2.,3.,10.,100.,1000.):
        old,new = shell(2.,t,2.,6.,1.)
        M,f,fp,fpp = stats(t)
        near(M,old+new)
        near(new,C/(2*t*t))
        # Differentiate received ball volume, independently of stats().
        d = integrate(lambda u:4*pi*(1/u-1/t)**2/t**2,2.,t)
        dd = integrate(lambda u:8*pi*((1/u-1/t)/t**4-
                                       (1/u-1/t)**2/t**3),2.,t)
        near(fp,-exp(-M)*d)
        near(fpp,-exp(-M)*(dd+d*d))
        print('T=%g  in-flight=%.10f  new=%.10f  risk=%.10f' %
              (t,old,new,f))
    # If no signal has arrived by a, announce then. Otherwise announce at b.
    # Enumerate the independent Poisson increments [2,a], (a,b], (b,infty).
    a,b = 4.,16.
    m0,m1,m2 = stats(2.)[0],stats(a)[0],stats(b)[0]
    p0,p1,p2 = exp(-(m0-m1)),exp(-(m1-m2)),exp(-m2)
    exact = p0*(1-p1*p2)+(1-p0)*(1-p2)
    near(exact,p0*stats(a)[1]+(1-p0)*stats(b)[1])
    t=1.e10
    _,f,fp,fpp=stats(t)
    near([t*f,-t*t*fp,t**3*fpp],[2*pi,2*pi,4*pi],2e-8)
    print('NT72-73: M(2)=pi/6, adaptive two-date risk=%.10f, tail checked.'%exact)


def supporting_line():
    # Sufficient explicit bounds, not the earliest possible thresholds.
    # For t>=64, log(t/2)/t decreases and |M'| <= 2*pi/t^2.
    # Thus (M''-M'^2)*t^3/C is bounded below as follows.
    margin=3-18*log(32)/64-24/64**2-(2*pi)**2/(C*64)
    assert margin>0
    # For any tangent date T>=256, f(T)<=M(T)<=2*pi/T and
    # |f'(T)|<=2*pi/T^2, so its value on [2,64] <=4*pi/T<f(64).
    assert 4*pi/256 < stats(64)[1]
    assert stats(256)[1] > .02
    for eps in (.02,.01,.001,1.e-5,1.e-8):
        T = brentq(lambda t:stats(t)[1]-eps,256.,2*pi/eps,xtol=1.e-12)
        _,risk,slope,curve=stats(T)
        near(risk,eps)
        assert slope<0 and curve>0
        for t in np.geomspace(2.,3*T,180):
            assert stats(t)[1] >= eps+slope*(t-T)-1.e-14
        # A randomized earlier/later choice that exactly spends epsilon.
        early,late=.5*T,2*T
        w=(eps-stats(late)[1])/(stats(early)[1]-stats(late)[1])
        assert 0<w<1 and w*early+(1-w)*late>T
        print('NT74 epsilon=%.1e  T_epsilon=%.8f  epsilon*T/(2pi)=%.9f' %
              (eps,T,T*eps/(2*pi)))


if __name__ == '__main__':
    horizon_checks()
    last_signal()
    supporting_line()
