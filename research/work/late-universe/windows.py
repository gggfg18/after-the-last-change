"""Finite numerical checks for A1--A9. Run with Python 3, standard library only."""

from cmath import exp as cexp
from math import asin, cos, exp, expm1, fsum, log, log1p, pi, sin, sinh, sqrt


def gauss(n, length=1.0):
    """Gauss-Legendre on [0,length], with nodes and weights in increasing order."""
    nodes = []
    for i in range(1, n + 1):
        x = cos(pi * (i - 0.25) / (n + 0.5))
        for _ in range(24):
            p, q = 1.0, 0.0
            for k in range(1, n + 1):
                p, q = ((2*k-1)*x*p-(k-1)*q)/k, p
            dp = n * (x*p-q) / (x*x-1)
            dx = p / dp
            x -= dx
            if abs(dx) < 1e-15:
                break
        nodes.append(((1-x)*length/2, length/((1-x*x)*dp**2)))
    assert abs(fsum(w for _, w in nodes) - length) < 1e-11 * length
    return nodes


def smooth_window(n):
    samples = [(x, w*exp(4-1/(x*(1-x)))) for x, w in gauss(n)]
    norm = fsum(w for _, w in samples)
    return [(x, w/norm) for x, w in samples]


def kernel(d, h=1):
    return 1/d**2 if h == 0 else (h/(2*sinh(h*d/2)))**2


def vacuum(samples, cutoff):
    # h=1. Positive-frequency integral for a compact smooth window.
    window = [(-expm1(-u), w*exp(-u)) for u, w in samples]
    def power(k):
        return k * abs(sum(w*cexp(-1j*k*z) for z, w in window))**2
    V = fsum(w*power(k) for k, w in gauss(cutoff, cutoff))/(4*pi**2)
    def probability(s):
        C = -fsum(p*q*kernel(s+v-u) for u,p in samples
                  for v,q in samples)/(4*pi**2)
        assert -V < C < 0
        return .5 + asin(C/V)/pi
    p1, p2 = probability(1.25), probability(2.25)
    assert 0 < p1 < p2 < .5
    assert p2-p1 >= (kernel(2.25)-kernel(3.25))/(4*pi**3*V)
    return V, p1, p2


def cancellation(samples):
    # A4. Test D for a smooth bump supported on an interval of length 0.2.
    # The actual continuum positivity proof uses Fourier differences, not this matrix.
    width = .2
    def q(t):
        z = t/width
        return exp(4-1/(z*(1-z))) if 0 < z < 1 else 0
    weights = gauss(128, width)
    norm = fsum(w*q(t)**2 for t,w in weights)
    slope = fsum(w*(q(t)*(1-2*t/width) /
                    (width*(t/width)**2*(1-t/width)**2))**2 for t,w in weights)
    def added(d):
        if d == 0:
            return slope/(8*pi**2*norm)
        r = 0 if abs(d) >= width else fsum(
            w*q(t)*q(t+abs(d)) for t,w in weights)/norm
        return (1-r)/(4*pi**2*d*d)
    grid = [.036*i for i in range(14)]
    L = [[0. for _ in grid] for _ in grid]
    for i, x in enumerate(grid):
        for j in range(i+1):
            val = added(x-grid[j])-fsum(L[i][k]*L[j][k] for k in range(j))
            L[i][j] = sqrt(val) if i == j else val/L[j][j]
    for s in (1.25, 2.25, 10.0):
        residual = fsum(p*r*(added(s+v-u) - kernel(s+v-u, 0)/(4*pi**2))
                        for u,p in samples for v,r in samples)
        assert abs(residual) < 1e-13
    return added(0), min(L[i][i] for i in range(len(grid)))


def power_kernel(x, y, beta):
    m = abs(beta-1)
    L = log1p((y-x)/x)
    return kernel(L, m)/(x*y)


def power_checks():
    for beta in (.5, 1, 1.5, 2, 3):
        for x,y in ((1, 3), (4, 4.2), (10, 40)):
            I = log(y/x) if beta == 1 else (
                y**(1-beta) - x**(1-beta))/(1-beta)
            target = 1/((x*y)**beta*I**2)
            assert abs(power_kernel(x, y, beta)/target-1) < 1e-11
            if beta == 2:
                assert abs(target*(y-x)**2-1) < 1e-11
        T = 500
        coeff = T*T*(1-power_kernel(T, T+1, beta))
        assert abs(coeff-beta*(beta-2)/12) < .001
        s = 1e10
        if beta == 1:
            asymp = T**2*s**4*log(s/T)**4
        elif beta < 1:
            asymp = T**(2*beta)*s**(6-2*beta)/(1-beta)**4
        else:
            asymp = T**(4-2*beta)*s**(2+2*beta)/(beta-1)**4
        assert abs((s/power_kernel(T,T+s,beta))**2/asymp-1) < .002


def asymptotics():
    # A6. H(t)=1+2/(1+t), so a(T)/a(T+s) differs from exp(-s).
    T, s = 10000., 35.
    I = fsum(w*exp(-u)/(1+u/(1+T))**2 for u,w in gauss(96, s))
    assert abs(I**(-2)-1) < .001
    # A8. Compute the conformal-time integral by independent quadrature.
    u,v = .1, 1.4
    A,B = exp(-u), exp(-v)
    nodes = gauss(48, v-u)
    def ratio(func):
        J = fsum(w*func(u+t) for t,w in nodes)
        return func(u)*func(v)/(J*J*kernel(v-u))
    c = .07
    for nu in (.5, 1., 2., 3.):
        eps = c*exp(-nu)
        R = ratio(lambda z: exp(-z)*(1+eps*exp(-nu*z)))
        if nu == 1:
            assert abs(R-1+eps**2*(A-B)**2/(4*(1+eps*(A+B)/2)**2)) < 1e-13
        else:
            assert (R-1)*(nu-1) > 0
    assert abs(ratio(lambda z: exp(-z)/(1-c*exp(-z)/2)**2)-1) < 1e-13


def costs():
    # A9. Compute the inverse transforms via the three exponentials.
    points = gauss(128, 55)
    def covariance(t, sign):
        def term(a):
            triple = (2*exp(-a*abs(t)) + sign*(
                exp(-a*abs(t-1)) + exp(-a*abs(t+1)))) / 4
            squared_inv = 4*exp(-a)/(1+sign*exp(-a))**2
            return a**(2-sign)*triple*squared_inv/(4*pi**2)
        return fsum(w*term(a) for a,w in points)
    d0, e0 = covariance(0, 1), covariance(0, -1)
    assert abs(d0 - 1/24) < 1e-11
    assert abs(e0 - pi**2/30) < 1e-11
    for t in (1.0, 1.25, 2.5, 5.):
        assert abs(covariance(t, 1) - 1/(4*pi**2*t**2)) < 1e-11
        assert abs(covariance(t, -1) + 6/(4*pi**2*t**4)) < 1e-11
    energy_optimal_variance = fsum(
        w*(a*a+a*expm1(-a)) * 4*exp(-a)/expm1(-a)**2
        for a,w in points)/(8*pi**2)
    assert abs(energy_optimal_variance - 2*d0) < 1e-11
    return d0, e0, energy_optimal_variance


if __name__ == "__main__":
    low = vacuum(smooth_window(144), 240)
    high = vacuum(smooth_window(208), 360)
    assert max(abs(a-b) for a,b in zip(low,high)) < 5e-7
    print("A1-A2 smooth bump V, p(1.25), p(2.25)", high)
    # Separate analytic bound for the smoothed quadratic example in A2.
    V_upper = exp(.5)*sqrt(14.4)/(.98**2*4*pi)
    bound = (kernel(2.25)-kernel(3.25))/(4*pi**3*V_upper)
    assert bound > .00139
    print("A2 smoothed quadratic lower bound", bound)
    print("A4 D(0), minimum Cholesky diagonal", cancellation(smooth_window(48)))
    power_checks()
    asymptotics()
    print("A6-A8 power laws, critical correction and exact degeneracy OK")
    print("A9 unit cutoff, variance infimum, energy infimum, variance at energy limit", costs())
