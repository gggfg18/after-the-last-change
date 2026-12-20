"""B. Cross-check a regular solution and the leading phase formulas separately.

The late-phase tests use the comparison curve theta(s) = log(log(s)) in
logarithmic coordinates. They are not long-time integrations of FE51.
"""
from math import acosh, asin, ceil, cos, exp, floor, log, pi, sin, sqrt

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


def bounce(a0, mu, v0):
    """F1-2 with one free spectator; invert without supplying elapsed age."""
    lam = 3.
    p0 = sqrt(6/a0**2-2*lam-3*(mu/a0)**2-v0**2)
    init = np.array([log(a0), 0., 0., p0, mu, 0., .12, v0])

    def rhs(_, state):
        z, h, phi, p, f, g, q, v = state
        return [h, (lam-p*p-g*g-v*v)/3-h*h, p, -3*h*p,
                g, -3*h*g-3*f*exp(-2*z), v, -3*h*v]

    def turn(_, state):
        return state[1]

    turn.terminal = True
    opts = dict(method="DOP853", rtol=4.e-14, atol=1.e-15, max_step=.033)
    t1, t2 = .45, 2.7
    sol = solve_ivp(rhs, (0., t2), init, dense_output=True, **opts)
    assert sol.success
    z, h, phi, p, f, g, q, v = sol.y
    curv = np.exp(-2*z)
    residual = 3*(h*h+curv)-lam-.5*(p*p+g*g+3*f*f*curv+v*v)
    assert np.max(abs(residual)) < 2.e-12
    assert np.max(abs(p/curv**1.5-p0*a0**3)) < 2.e-11
    # Stop backward integration at H=0 using an independently chosen horizon.
    back = solve_ivp(rhs, (0., -12.), sol.y[:, -1], events=turn, **opts)
    assert back.success and back.status == 1
    errs = [abs(t2+back.t[-1]), np.max(abs(init-back.y[:, -1]))]
    assert h[-1]-.01 > 0
    kplus = curv[-1]+.001
    lower = sqrt(2/lam)*acosh(sqrt(lam/(3*kplus)))
    assert kplus < lam/3 and 0 < lower < t2

    # Cross-check both integrals in B1 with independently inverted abscissae.
    def log_signal(t, n):
        state = sol.sol(t)
        return -2*state[0] if n == 2 else log(state[3])

    for n in (2, 3):
        def integrand(x):
            t = brentq(lambda u: log_signal(u, n)-x, 0., t2)
            return 1/(n*sol.sol(t)[1])

        dt = quad(integrand, log_signal(t2, n), log_signal(t1, n),
                  epsabs=1.e-10, epsrel=1.e-10)[0]
        errs.append(abs(dt-(t2-t1)))
    assert max(errs) < 5.e-10, errs
    return max(errs), lower


def winding():
    # Algebraic constraints from the invariant strip, not a simulated orbit.
    rng = np.random.default_rng(621)
    start = 7.4
    worst = 0.
    for _ in range(256):
        d0, d = rng.uniform(.125, .5, 2)
        angle = start+rng.uniform(.5, 19.)
        rin = exp(-brentq(lambda x: x-d0*exp(-x)-start, start, start+1))
        r = exp(-brentq(lambda x: x-d*exp(-x)-angle, angle, angle+1))
        x = (1+r)*np.array([cos(angle), sin(angle)])
        eps = .1*r
        v = rng.uniform(0, 2*pi)
        obs = x+eps*np.array([cos(v), sin(v)])
        rhat = np.linalg.norm(obs)-1
        upper = rhat+eps
        nmin = max(0, floor((log(rin/upper)+rin/8-upper/2)/(2*pi)))
        assert nmin <= floor((angle-start)/(2*pi))
        arg = np.arctan2(obs[1], obs[0])
        lift = round((-log(rhat)-arg)/(2*pi))
        bound = asin(eps/(1+rhat))-log(1-eps/rhat)+upper/2
        assert abs(arg+2*pi*lift+log(rhat)) <= bound < pi
        worst = max(worst, abs(arg+2*pi*lift-angle))
    # Compare the radial differences without subtracting near-unit radii.
    radii = []
    for n in range(9):
        th = start+2*pi*n
        d = .25
        f = brentq(lambda x: x-d*exp(-x)-th, th-1, th+1)
        radii.append(exp(-f))
    ratios = [(radii[n]-radii[n+1])/(exp(-start-2*pi*n)*(1-exp(-2*pi)))
              for n in range(8)]
    assert abs(ratios[-1]-1) < 1.e-11
    print("B3-B4: 256 admissible data; maximum angular error %.3g;"
          " last scaled neighbor gap %.10f" % (worst, ratios[-1]))


def chord(alpha):
    return 2*abs(sin(.5*alpha))


def peak(lo, hi):
    critical = pi+2*pi*ceil((lo-pi)/(2*pi))
    return 2. if critical <= hi else max(chord(lo), chord(hi))


def tails():
    # D=2pi; log(t)=exp(D)*log(s) for the leading comparison phase.
    D = 2*pi
    S = 10000.
    T = exp(D)*S

    def gap(lam, factor):
        log_u = S*lam
        return log(np.logaddexp(T, log_u+log(factor)))-log(np.logaddexp(S, log_u))

    worst = 0.
    for eps in (.02, .10, .25, .5, .9):
        for factor in (.05, 1., 20.):
            lam = brentq(lambda p: chord(gap(p, factor))-2*eps, 1., exp(pi))
            worst = max(worst, abs(lam-exp(2*asin(eps))))
    assert worst < 1.e-10
    print('B5-B6: log-time comparator, threshold exponent error %.2g' % worst)
    maxerr = 0.
    for D in (0., .65, pi, 4.5, 2*pi, 4*pi, 17.5):
        for l in (0., .25, 1.5, pi, 1.5*pi, 2*pi, 22.):
            delta = min(D, l)
            v = np.linspace(0., 35.*(1+D), 50001)
            alpha = delta+(D-delta)*np.exp(-v/(1+D))
            assert np.all(np.diff(v+alpha) > 0) and abs(alpha[0]-D) < 1.e-12
            assert abs(alpha[-1]-delta) < 1.e-12
            observed = np.max(2*abs(np.sin(.5*alpha)))
            maxerr = max(maxerr, abs(peak(delta, D)-observed))
    assert maxerr < 1.5e-5
    print('B7-B8: 49 alignment curves, maximum grid discrepancy %.2g;'
          ' adjacent turn growth threshold %.8f' % (maxerr, exp(2*pi)))


if __name__ == '__main__':
    checks = [bounce(*args) for args in ((.85, .14, .20), (.93, .05, .38),
                                         (.97, .11, -.25))]
    print("B1-B2: three complete initial states, maximum inverse error %.3g,"
          " minimum certified lower age %.4f" %
          (max(x[0] for x in checks), min(x[1] for x in checks)))
    winding()
    tails()
