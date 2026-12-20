"""Checks for the integral borderline and the expansion-to-rest examples in G.

Finite, deterministic checks only. The full-sphere argument and all limits
are analytical. No file I/O. Run with python -B -W error extinction_test.py.
"""
from decimal import Decimal as D, localcontext
from math import exp, isclose, log

from scipy.integrate import quad


def rate(ell, p):
    return ell**2*(1+ell)**(p-2)


def segment(ell, p):
    # Independent elapsed time from L to 2L, using log(L) as parameter.
    def f(r):
        x = ell*exp(r)
        return x/rate(x, p)
    return quad(f, 0., log(2.), epsabs=2e-13, epsrel=2e-13)[0]


def tail(ell, p):
    # Keep the endpoint integrable even for p arbitrarily close to 1.
    if p <= 1:
        raise ValueError("Only use the finite-tail formula when p>1.")
    def f(x):
        return (1+x**(1/(p-1))/ell)**(2-p)
    return (ell**(1-p)/(p-1))*quad(f, 0., 1., epsabs=1e-12, epsrel=1e-12)[0]


def time_check():
    for p in (0., .5, 1., 1.001, 1.25, 1.5, 2., 2.5, 3., 4.):
        for ell in (.5, 1., 2., 8., 64.):
            t = segment(ell, p)
            # Integral of 1/(F log^p(1/F)) on an Osgood shell.
            shell = quad(lambda x: x**(-p), ell, 2*ell)[0]
            next_shell = quad(lambda x: x**(-p), 2*ell, 4*ell)[0]
            assert isclose(next_shell/shell, 2**(1-p), rel_tol=1e-12)
            if p <= 1:
                assert t >= log(2.)-1e-12 and next_shell >= shell-1e-12
                if p == 1:
                    assert isclose(t, log(2.)+1/(2*ell), rel_tol=2e-13)
                continue
            left, right = tail(ell, p), tail(2*ell, p)
            assert isclose(left-right, t, rel_tol=1e-9)
            if p == 2:
                assert isclose(left, 1/ell, rel_tol=1e-13)
            h = ell*2.e-5
            deriv = (tail(ell+h, p)-tail(ell-h, p))/(2*h)
            assert abs(deriv*rate(ell, p)+1) < 1.e-7
            # Uniform bound on the elementary scaled tail.
            cap = (1+1/ell)**(2-p)
            scaled = left*(p-1)*ell**(p-1)
            assert min(1., cap)-1e-11 <= scaled <= max(1., cap)+1e-11
    print("G: 50 Osgood shells; p=1 shell at L=64 is %.10f (limit log 2)" %
          segment(64., 1.))
    print("G: integral from L=1 to infinity, p=1.001, 1.5, 2, 3:",
          " ".join("%.10g" % tail(1., p) for p in (1.001, 1.5, 2., 3.)))


LAM, K, EPS = D(".1"), D(4), D("1e-10")


def profile(x, p):
    # Equator z=0. Subtract all static terms analytically before numerics.
    # No call to a reference orbit or ODE solver from a different chapter.
    q = (-K-x).exp()
    bump = EPS*(-x*x).exp()
    a = 1+bump
    r = x*x*(1+x)**(p-2)
    dr = x*(1+x)**(p-3)*(2+p*x)
    da = -2*x*r*bump
    c = 4*x*x-6-2*(p-2)*x/(1+x)
    dc = 8*x-2*(p-2)/(1+x)**2
    dda = bump*r*r*c
    dda_x = bump*r*((dc-2*x*c)*r+2*c*dr)
    a_x = -2*x*bump
    v0 = 1/(1+LAM)
    v = v0/a**3
    # eta=NWV-2, with N=1/A and W=2A^2+2lambda A^3+2A'' A.
    eta = 2*v0*(-bump*(a+1)/a**2-LAM*bump/a+dda/a**3)
    eta_x = 2*v0*(-2*a_x/a**3-LAM*a_x/a**2+
                  dda_x/a**3-3*dda*a_x/a**4)
    sigma = eta-q*q
    sx = eta_x+2*q*q
    # D=V(rho+1/2)-(2+sigma), using factored terms for cancellation.
    d = q*q+v*(bump*(3*a+1+2*LAM*a*a)+3*da**2-2*dda)
    rho = 3*a*a+2*LAM*a**3-D("1.5")+3*da*da
    press = D("1.5")-a*a-3*da*da+2*a*dda
    return q, bump, r, da, dda, v, rho, press, sigma, sx, d


def rel_close(got, expected, tol=D("1e-19")):
    assert abs(got-expected) <= tol*abs(expected), (got, expected)


def fields_check():
    # p can exceed 2 and need not be an integer. The p=1 local equations
    # remain valid, although their time to reach L=infinity is infinite.
    count = 0
    for p in map(D, ("1", "1.001", "1.25", "1.5", "2", "2.5", "3", "4")):
        for x in map(D, ("0", ".13", ".7", "1", "1.5", "2.5", "4", "6", "12",
                         "36", "128", "512")):
            q,b,r,da,dda,v,rho,press,sigma,sx,d = profile(x, p)
            a = 1+b
            assert sx > q*q and d > q*q/2 and 0 < press < rho
            # Central differences avoid using the algebraic derivative formulas.
            h = D("1e-16")
            plus, minus = profile(x+h, p), profile(x-h, p)
            def diff(i):
                return (plus[i]-minus[i])/(2*h)
            rel_close(diff(0), -q)
            rel_close(diff(8), sx)
            if x == 0:
                assert da == 0 and dda == 0 and r == 0
                continue
            rel_close(diff(1)*r, da)
            rel_close(diff(3)*r, dda)
            if x <= 6:
                rel_close(v*(rho+D(".5"))-(2+sigma), d)
                rel_close(diff(6)*r, 3*da*(rho+press)/a, D("1e-16"))
                rel_close(diff(5)*r, -3*v*da/a, D("1e-16"))
            entropy = a*sx*r/v
            assert entropy > 0
            # The comparison multiplier is lapse*b1=1/A at the equator.
            normalized = (entropy/a)/(d*(-d.ln())**p)
            if x >= 12:
                rel_close(d/(q*q), D(1))
                rel_close(entropy/(2*q*q*r/v), D(1))
                # Retain the finite-L correction from R_p and q=exp(-k-L).
                limit = (1+LAM)*D(2)**(1-p)
                correction = (1+1/x)**(p-2)/(1+K/x)**p
                rel_close(normalized, limit*correction)
                if x == 512:
                    assert abs(normalized/limit-1) < D(".04")
            count += 1
        print(f"G: p={p} entropy / [D log^p(1/D)] with lapse factor at L=512 "
              f"{normalized:.8f}; limit {limit:.8f}")
    print(f"G: {count} evolving samples and 8 past endpoints; "
          "density, entropy, derivatives, and asymptotic ratios passed.")


if __name__ == "__main__":
    time_check()
    with localcontext() as ctx:
        ctx.prec = 95
        fields_check()
