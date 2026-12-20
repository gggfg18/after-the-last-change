"""Numerical consistency checks for R2–R8. Natural logarithms throughout."""
from math import asinh, atan, cosh, exp, isclose, log, sinh, sqrt
from random import Random

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm


def close(x, y):
    assert isclose(x, y, abs_tol=2e-9, rel_tol=1e-9), (x, y)


def ell(x, y):
    return x * log(x / y) - x + y


def sigma(x, y):
    return (x - y) * log(x / y)


def tilt(x, y, alpha):
    s = sqrt(x*y)
    b = asinh(alpha*(x-y)/(2*s))
    return s*exp(b), s*exp(-b)


def F(v):
    return (v - 1)**2/(4*v)


def integral(fun, a, b):
    return quad(fun, a, b, epsabs=2e-11, epsrel=2e-11)[0]


def I(u):
    return log(u) - 1 + 1/u


def check_flows():
    rng = Random(4551)
    for _ in range(3000):
        f, g = (exp(rng.uniform(-3, 3)) for _ in range(2))
        alpha = rng.uniform(-3, 4)
        d, e = (rng.uniform(.02, .98) for _ in range(2))
        total = 0.
        for d0, e0 in [(d, e), (1-d, 1-e)]:
            u, w, v, z = f*e0, g*d0, f*d0, g*e0
            a, b = tilt(u, w, alpha)
            close(a-b, alpha*(u-w))
            close(a*b, v*z)
            base = ell(a, u)+ell(b, w)
            assert base <= (1-alpha)**2*sigma(u,w)/4+1e-10
            D = ell(u,v)+ell(w,z)
            cross = (u-w)*log(e0/d0)
            close(ell(a,v)+ell(b,z), base+D+(alpha-1)*cross)
            assert abs(cross) <= 4*D+sqrt(2*D*sigma(u,w))+1e-10
            total += sigma(u,w)-D
        close(total, sigma(f,g))


def check_routes():
    for u in [.03, .75, 1, 1.7, 2, 2.2, 7, 60]:
        theta = 4*(u-1)/u**2
        # x=1-r^2 removes the square-root singularity at U=2.
        def root(r):
            return sqrt(max(0,1-theta)+theta*r*r)
        time = integral(lambda r: 2*r/root(r), 0, 1)
        cost = integral(lambda r: 2*r*F(1/root(r))/(1-r*r), 0, 1)
        if u > 2:
            s = sqrt(1-theta)
            time += integral(lambda r: 4/theta, 0, s)
            cost += integral(lambda r: (1+r*r)/(1-r*r), 0, s)
        close(time,u)
        close(cost,I(u))
    for h in [.001, .05, .7, 1, 2, 3]:
        b = cosh(h)
        close(I(b*exp(h))+I(b*exp(-h)), 2*log(b))
        a = exp(2*h)
        beta = 1-1/a
        def v(x):
            return sqrt((1+a*beta*x)/(1-beta*x))
        close(integral(v,0,1), a*integral(lambda x: 1/v(x),0,1))
        cost = sinh(h)*atan(sinh(h))-log(cosh(h))
        for sign in [-1,1]:
            close(integral(lambda x: F(v(x)**sign)/x, 0, 1), cost)


def check_screen():
    Q = np.array([[-3,1,2],[3,-4,1],[.5,1,-1.5]])
    start = np.array([[.6,.35,.05],[.15,.2,.65]])
    weights = np.array([.42,.58])
    def production(row):
        flow = row[:,None]*Q
        return sum(sigma(flow[i,j],flow[j,i]) for i in range(3) for j in range(i))
    def info(t):
        rows = start@expm(t*Q)
        return weights@np.sum(rows*np.log(rows/(weights@rows)),axis=1)
    def gap(t):
        rows = start@expm(t*Q)
        g = weights@[production(row) for row in rows]-production(weights@rows)
        assert g >= -1e-12
        return g
    close(integral(gap,0,1), info(0)-info(1))
    assert info(0) < log(2)


def check_slide():
    c, m = .1, 14
    def K(x):
        return F(1/sqrt(1-.8*x))
    full = integral(lambda x: K(x)/x,c,1)
    for x in [.02,.5,1.,3.,100.,5e5,1e7]:
        total = 0.
        for j in range(m):
            lo = max(0, log(x)-j)
            hi = min(1, log(x/c)-j)
            if hi > lo:
                total += integral(lambda u: K(x*exp(-u-j)),lo,hi)
        assert total <= full+1e-10
        if 1 <= x <= c*exp(m):
            close(total,full)


if __name__ == "__main__":
    check_flows()
    check_routes()
    check_screen()
    check_slide()
    print("R2-R8 checks passed")
