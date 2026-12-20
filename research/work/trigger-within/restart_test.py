"""H1-H11: deterministic examples, not a test of the general theorems."""
from math import copysign, cos, exp, expm1, log, sqrt

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import expit


def q(y):
    return -copysign(exp(-1/abs(y)), y) if y else 0.


def coordinate(x):
    return -copysign(1/log(1/abs(x)), x) if x else 0.


def kernel(y, t, rate, f):
    """Expected readout from the ordinary exponential Markov family."""
    if y > 0 or y+t <= 0:
        return f(y+t)
    a = t+y
    return exp(-rate*a)*f(0.) + quad(
        lambda u: rate*exp(-rate*u)*f(a-u), 0., a, epsabs=2e-13, epsrel=2e-13
    )[0]


def markov():
    for y in (-12., -.7, -.05, 0., .08, 1., 4.):
        assert abs(coordinate(q(y))-y) < 1e-12
    f = lambda x: cos(1.5*x)+exp(-x*x)
    for g in (.21, 1., 3.9):
        for y in (-1., -.4, 0., .2):
            for s, t in ((.1, .2), (.1, 2.), (.4, .7), (1.2, .6)):
                direct = kernel(y, s+t, g, f)
                split = kernel(y, s, g, lambda x: kernel(x, t, g, f))
                assert abs(direct-split) < 2e-12
        # Hidden translation, integrated over the *initial* choice of d.
        for c in (-.2, -.7, -2.):
            t = 1.2
            project = lambda d: min(c+t, 0.) + max(c+t-d, 0.)
            end = max(c+t, 0.)
            law = lambda d: g*exp(-g*d)*f(project(d))
            hidden = quad(law, 0., end)[0] + quad(law, end, np.inf)[0]
            assert abs(hidden-kernel(c, t, g, f)) < 2e-11
        # At departure + a the readout is a. A fresh process starting
        # from 0 has vanishing mass in the shrinking window [a-h,a].
        a = .8
        for h in (.1, .001, .000001):
            mass = quad(lambda x: g*exp(-g*(a-x)), a-h, a)[0]
            assert abs(mass+expm1(-g*h)) < 2e-14 and 0 < mass < g*h
        assert mass < 4e-6
        # Compare bounded continuous readout tanh(y) on the two sides.
        read = np.tanh
        right = kernel(1e-9, a, g, read)
        assert abs(right-read(a)) < 1e-8
        assert right > kernel(0., a, g, read)+.01 > .01
        assert abs(kernel(-1e-9, a, g, read)-kernel(0., a, g, read)) < 2e-9
    # Fixed positive waits and nontrivial endpoint mixtures fail H2.
    for survival in (lambda t: float(t <= 1.), lambda t: .4):
        assert abs(survival(1.2)-survival(.6)**2) > .2
    print("H1-H5/H7: 48 semigroup and 9 projected-law checks passed; departure mismatch detected")


def layer(L, delay):
    """Fit W by quadrature. Independently evolve x=q/epsilon in time s/W."""
    W = delay+2/L

    def speed(x, b):
        r = abs(x)
        if r <= .5:
            return b
        ratio = r*(1-log(r)/L)**2
        if r >= 1:
            return ratio
        u = 2*r-1
        chi = expit(1/(1-u)-1/u)
        return b*(1-chi)+ratio*chi

    def crossing(b):
        shoulder = quad(lambda x: 1/speed(x, b), .5, 1.,
                        epsabs=1e-11, epsrel=2e-12)[0]
        return (1/b+2*shoulder)/L**2

    b = brentq(lambda b: crossing(b)-W, .25/(W*L*L), 1., xtol=1e-16)
    assert abs(crossing(b)-W) < 1e-10
    sol = solve_ivp(lambda t, x: [-W*L*L*speed(x[0], b)], (0., 1.), [1.],
                    method="DOP853", dense_output=True, rtol=2e-12, atol=1e-13)
    assert sol.success and abs(sol.y[0, -1]+1) < 3e-7
    return W, sol.sol


def regularization():
    ratios = []
    for L in (5, 9, 13, 17):
        eps, ell = exp(-L), 1/L
        t = .5
        for delay in (2., float(L)):
            W, sol = layer(L, delay)
            inside, outside = eps*sol(t/W)[0], q(t+ell)
            gap = abs(inside-outside)
            assert abs(inside) <= eps and gap >= abs(outside)-eps and gap > .13
            if delay == 2.:
                ratios.append(gap/(2*eps))
        W, sol = layer(L, 0.)
        # Every sampled time fraction is a new initial state inside the
        # layer. Compare both in-layer and post-exit evolution.
        for f in np.linspace(0., 1., 13):
            y0 = coordinate(eps*sol(f)[0])
            for dt in (0., .01, .1, .3, .6, 2., 20.):
                x = eps*sol(f+dt/W)[0] if dt < W*(1-f) else q(ell+dt-W*(1-f))
                assert abs(x-q(y0+dt)) <= 2*eps+2*ell*4*exp(-2)
    assert np.all(np.diff(ratios) > 0) and ratios[-1] > 1e6
    print("H6: 12 smooth crossings passed; delay 2 amplification at t=.5:",
          ", ".join(f"{ratio:.3g}" for ratio in ratios))


def tails():
    # A smooth choice b0(q)=exp(1/q) for q<0, flat at the origin.
    def b0(x):
        return exp(1/x) if x < 0 else 0.

    def w(s, delay, sign):
        if s <= delay:
            return 0.
        return sign*quad(lambda t: b0(q(t-delay)), delay, s, epsabs=1e-13)[0]**2

    duration = 1/log(2.)
    records = []
    for delay in (.3, 2.6):
        row = []
        for sign in (+1, -1):
            s = delay+duration
            val = w(s, delay, sign)
            h = 1e-5
            deriv = (w(s+h, delay, sign)-w(s-h, delay, sign))/(2*h)
            assert w(delay, delay, sign) == 0 and val*sign > 0
            assert abs(q(s-delay)+.5) < 1e-14
            assert abs(deriv-2*b0(-.5)*sign*sqrt(abs(val))) < 2e-10
            row.append(val)
        records.append(row)
    assert np.allclose(records[0], records[1], atol=1e-13, rtol=0.)
    independent, correlated = np.full((2, 2), .25), np.eye(2)/2
    for axis in (0, 1):
        assert np.array_equal(independent.sum(axis), correlated.sum(axis))
    assert [p.max(axis=0).sum() for p in (independent, correlated)] == [.5, 1.]
    # Exponential waiting picks a scale. Compare its dyadic bin masses.
    cut = np.exp2(np.arange(-40., 11.))
    bins = -np.diff(np.exp(-cut))
    assert abs(sum(bins)-1.) < 2e-12 and np.ptp(bins) > .2
    # In the absorbing alternative q=0, b0=0 forever, no sign is read.
    assert b0(q(0.)) == 0.
    print("H8-H11: equal suffix sets and marginals, optimal accuracies 0.5 vs 1; scale dependence passed")


if __name__ == "__main__":
    markov()
    regularization()
    tails()
