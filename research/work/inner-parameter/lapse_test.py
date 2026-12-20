"""Numerical checks for lapse.md. Use python -B -W error lapse_test.py.

The uniqueness, maximality and convergence statements use the proofs.
These finite samples check signs, normalizations and representative limits.
"""
from math import cos, exp, hypot, inf, log, sin

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import exp1


THETA = 0.7


def integrate(f, a, b, points=None):
    return quad(f, a, b, epsabs=1e-13, epsrel=1e-12, points=points)[0]


def F(x):
    return x * log(x)**2 if x else 0.


def constraint(z, kind):
    """A3. Use the conjugate factor when r+q nearly cancels."""
    q, p, y, w = z
    r = hypot(q, p)
    if kind == "r":
        v = r
    else:
        v = (r + q)/2 if q >= 0 else p*p/(2*(r-q))
    J = (y*y + w*w - 1)/2
    return -p * F(v) + q*q * J


def phase(t):
    """Exact integral of exp(-2/x) on (0,t)."""
    return t * exp(-2/t) - 2 * exp1(2/t) if t > 0 else 0.


def state(s, D):
    if s < 0:
        q, angle = exp(1/s), THETA - phase(-s)
    elif s > D:
        q, angle = -exp(-1/(s-D)), THETA + phase(s-D)
    else:
        q, angle = 0., THETA
    return np.array([q, 0., cos(angle), -sin(angle)])


def derivative(f, x, h):
    return (f(x-2*h) - 8*f(x-h) + 8*f(x+h) - f(x+2*h)) / (12*h)


def check_equations():
    # Evaluate the variational equations from the actual constraint, with a
    # nonlinear parameter change. At v=0 use the proven critical derivative.
    def s(t):
        return t + .4 * sin(t)

    def N(t):
        return 1 + .4 * cos(t)

    assert abs(integrate(N, -3., 4.) - (s(4.) - s(-3.))) < 1e-12
    for kind, D in [("u", inf), ("r", inf), ("r", 0.), ("r", 2.)]:
        grid = [-3., -1., -.5, -.25, -.1, 0., .1, .5, 1., 2., 2.1, 2.5, 4.]
        for sample in grid:
            t = brentq(lambda x: s(x) - sample, sample-.5, sample+.5)
            z = state(s(t), D)
            assert abs(constraint(z, kind)) < 1e-14
            dz = derivative(lambda x: state(s(x), D), t, 2e-5)
            if z[0] == 0.:
                grad = np.zeros(4)
            else:
                # Differentiate in each independent canonical direction.
                grad = np.array([
                    derivative(lambda x: constraint(z+x*e, kind), 0.,
                               min(1e-5, abs(z[0])*.001) if j < 2 else 1e-5)
                    for j, e in enumerate(np.eye(4))
                ])
            rhs = N(t) * np.array([grad[1], -grad[0], grad[3], -grad[2]])
            assert np.max(abs(rhs - dz)) < 1e-8
    # Only the r law permits a negative outgoing branch.
    assert derivative(lambda p: constraint((-.5, p, 1., 0.), "r"), 0., 1e-6) < -.2
    assert abs(derivative(lambda p: constraint((-.5, p, 1., 0.), "u"), 0., 1e-6)) < 1e-8
    print("A1-A5: 52 reparametrized Hamiltonian checks and two outgoing signs passed.")


def check_hidden_measure():
    # A6. Keep q,p,Y,P fixed as functions of lambda, change N on (0,1).
    def bump(t):
        return exp(-1/(t*(1-t))) if 0 < t < 1 else 0.

    area = integrate(bump, 0., 1.)
    for D in (.8, 1., 2., 7.):
        def N(t):
            return 1 + (D-1)*bump(t)/area

        assert min(1., N(.5)) > 0
        assert abs(integrate(N, 0., 1.) - D) < 1e-12
        for t in np.linspace(-1., 2., 31):
            s = integrate(N, 0., float(t), [1.] if t > 1 else None)
            assert np.max(abs(state(s, D) - state(t, 1.))) < 2e-12

    # A7-A8. Unit, odd, oscillator, flux and weighted flux test functions.
    L, b = 1.2, exp(-1/1.2)
    for D in (0., .2, 2., 7.):
        def total(h):
            return integrate(lambda s: h(*state(s, D)), -L, D+L, sorted({0., D}))

        assert abs(total(lambda q,p,y,w: 1.) - 2*L - D) < 1e-11
        assert abs(total(lambda q,p,y,w: q)) < 1e-11
        assert abs(total(lambda q,p,y,w: q*q) - 2*phase(L)) < 1e-11
        assert abs(total(lambda q,p,y,w: F(abs(q))) - 2*b) < 1e-11
        assert abs(total(lambda q,p,y,w: q*q*F(abs(q))) - 2*b**3/3) < 1e-11
        y0 = integrate(lambda s: state(s, 0.)[2], -L, L, [0.])
        assert abs(total(lambda q,p,y,w: y) - y0 - D*cos(THETA)) < 1e-11
        # An internal counter with derivative q^2 Y equals the loss of P.
        end = state(D+L, D)
        assert abs(total(lambda q,p,y,w: q*q*y) - state(-L, D)[3] + end[3]) < 1e-11
        assert np.max(abs(end - state(L, 0.))) < 1e-12
    print("A6-A8: four smooth lapses and 28 occupation and counter integrals passed.")


def cutoff(x):
    if x <= .5:
        return 0.
    if x >= 1.:
        return 1.
    a, b = exp(-1/(x-.5)), exp(-1/(1-x))
    return a/(a+b)


def check_smoothing():
    # A9. x=|q|/epsilon and A=log(a/epsilon) keep quadrature well scaled.
    for k in range(9, 19):
        epsilon, ell = exp(-k), 1/k

        def speed(x, A):
            if x <= .5:
                return exp(A)
            c = cutoff(x)
            return (1-c)*exp(A) + c*x*(k-log(x))**2

        def crossing(A):
            return exp(-A) + 2*integrate(lambda x: 1/speed(x, A), .5, 1.)

        upper = log(F(epsilon)/epsilon)
        assert crossing(upper) <= 2*epsilon/F(epsilon/2) < 2*ell
        for D in (0., 2., inf):
            # Infinite residence is approximated by a duration growing as k.
            target = 2*ell + (D if D < inf else k)
            A = brentq(lambda a: crossing(a) - target, -10., upper, xtol=1e-14)
            assert abs(crossing(A)-target) < 1e-10
            spin = 2*epsilon**2*integrate(lambda x: x*x/speed(x, A), 0., 1., [.5])
            assert 0 < spin <= epsilon**2*target

            # Independent forward dynamics, from +epsilon to -epsilon.
            def reached(t, x):
                return x[0] + 1.

            reached.terminal = True
            reached.direction = -1
            sol = solve_ivp(lambda t,x: [-speed(abs(x[0]), A)],
                            (0., target+1.), [1.], method="DOP853", events=reached,
                            rtol=1e-11, atol=1e-13)
            assert sol.status == 1
            assert abs(sol.t_events[0][0] - target) < 1e-7
    print("A9: 30 smoothed crossings, quadrature residual < 1e-10, ODE residual < 1e-7.")


if __name__ == "__main__":
    check_equations()
    check_hidden_measure()
    check_smoothing()
