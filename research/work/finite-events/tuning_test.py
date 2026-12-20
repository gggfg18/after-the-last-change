"""Checks for chapter C. Python -B -W error tuning_test.py, NumPy and SciPy.

The continuation to infinity uses the regular equations of B4 in the units
s/A and r=a/A. Floating point roots illustrate, but do not prove, exact zeros.
"""
from functools import lru_cache
from math import log, sqrt, exp, expm1, pi, atan2
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

ROOT3 = sqrt(3.)
Y_END = log(3.)
TOL = dict(method="DOP853", rtol=2.e-12, atol=1.e-14)


def evolution(t, nu, stop, integral=False):
    """sigma=s/A; y=log(r), h=A H, w=df/dsigma."""
    d = 2.-2.*t-3.*nu
    assert t > 0. and nu >= 0. and d > 0.
    assert not integral or nu == 0.

    def rhs(_, state):
        y, h, f, w = state[:4]
        z = exp(-2*y)
        dh = t + nu - (d*expm1(-6*y)+nu*w*w)/3. - h*h
        base = [h, dh, w, -3*h*w-3*z*f]
        if not integral:
            return base
        # Integral in C6 with r converted back to sigma.  h_t is at fixed r.
        q = 1.+z+z*z
        ratio = q/(2.*((1.-z)*(2.+z)+t*q))
        return base+[ratio*exp(3*y)*(w*w+3*z*f*f)]

    def end(_, state):
        return state[0]-stop

    def crossing(_, state):
        return state[2]

    end.terminal = True
    ini = [0., 0., 1., 0.] + ([0.] if integral else [])
    sol = solve_ivp(rhs, (0., 90.), ini, events=(end, crossing),
                    max_step=.1, **TOL)
    assert sol.success and sol.status == 1
    y, h, f, w = sol.y[:4]
    z = np.exp(-2*y)
    err = h**2+z-(2+t)/3.-(d*z**3+nu*(w**2+3*z*f**2))/6.
    assert np.max(abs(err)) < 5.e-11
    return sol


@lru_cache(maxsize=512)
def profile(t, nu):
    sol = evolution(t, nu, Y_END)
    _, h, f, w = sol.y[:, -1]
    n = len(sol.t_events[1])
    angle = n*pi+atan2((-1)**(n+1)*(w+1.5*h*f), (-1)**n*ROOT3*f)
    assert abs(angle/pi-n) <= .5+1.e-10
    ell = sqrt((2.+t)/3.)
    d = 2.-2*t-3.*nu

    def terminal(x, state):
        f, g = state
        b = -3*f/ell+x*g
        c = .5*nu*f*f-1.+(d*x**4+nu*x**2*b*b)/6.
        h = sqrt(ell*ell+x*x*c)
        return [-x*b/h, -3*((c/(h+ell))*f+b)/(ell*h)]

    # x=1/r, g=r^3*w+3*r*f/ell.  Exactly x=0 is a regular endpoint.
    tail = solve_ivp(terminal, (1./3., 0.), [f, 27*w+9*f/ell],
                     max_step=.025, **TOL)
    assert tail.success
    F, J_A2 = tail.y[:, -1]
    return F, J_A2, n, angle/pi, sol.t[-1]


def tuned(n, factor):
    # factor=0 is the mathematical comparison, factor=1 the gravitating family.
    def trial(logt):
        t = exp(logt)
        return profile(t, factor*t*(1.-t)/3.)

    def phase(k, upper):
        return brentq(lambda v: trial(v)[3]-k, -2.*pi*(k+2)/ROOT3, upper,
                      xtol=5.e-13)

    hi = phase(n, log(.999))
    lo = phase(n+1, hi)
    assert trial(hi)[0]*(-1)**n > 0. and trial(lo)[0]*(-1)**n < 0.
    logt = brentq(lambda v: trial(v)[0], lo, hi, xtol=5.e-13)
    F, J, nodes, angle, _ = trial(logt)
    assert abs(F) < 5.e-11 and (-1)**n*J < 0.
    assert nodes == n and n < angle < n+.5
    t = exp(logt)
    if factor == 0:
        # Independent positive integral, truncated at r=exp(9), and
        # finite difference at fixed nu=0 in the terminal-value routine.
        def diff(eps):
            return (profile(t*(1.+eps), 0.)[0]-profile(t*(1.-eps), 0.)[0])/(2.*eps*t)

        slope = (4.*diff(.0005)-diff(.001))/3.
        integ = evolution(t, 0., 9., True).y[4, -1]
        assert integ > 0. and abs(-slope*J/integ-1.) < 1.e-7
        return t, abs(-slope*J/integ-1.)
    return t, abs(F)


def main():
    lagrange, residual = [], []
    for n in range(1, 5):
        base, err = tuned(n, 0)
        active, F = tuned(n, 1)
        lagrange.append(err)
        residual.append(F)
        print("C: n=%d t(nu=0)=%.10g t(nu=t(1-t)/3)=%.10g" %
              (n, base, active))

    rows = []
    for share in (0., .03, .3, .8, .999):
        for exponent in (2, 4, 8, 12, 16, 20, 24, 28):
            delta = exp(-exponent)
            _, _, _, angle, duration = profile((1.-share)*delta, share*delta)
            rows.append((duration-.5*exponent, angle-ROOT3*exponent/(2*pi)))
    worst = np.max(np.abs(rows), axis=0)
    assert np.max(worst) < 4.
    print("C: max relative integral mismatch %.3e, tuned |F| %.3e" %
          (max(lagrange), max(residual)))
    print("C: %d near-critical checks, max |T-log(1/delta)/2| %.4g,"
          " |angle/pi-sqrt(3)log(1/delta)/(2pi)| %.4g" %
          (len(rows), *worst))


if __name__ == "__main__":
    main()
