"""Cross-checks of B1-B8.  Run with python -B -W error verdict.py."""
from fractions import Fraction as F
from math import exp, expm1, factorial, log, log1p, sqrt

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.special import exp1
from scipy.stats import poisson


def close(x, y, tol=3e-11):
    assert_allclose(x, y, rtol=tol, atol=1e-14)


def beta_bound(d, L):
    return quad(lambda x: d*x**(d-1)*exp(L*(x-1)), 0, 1, epsabs=1e-14)[0]


def exact_example():
    # All comparisons use rational interval bounds, including exp(-10).
    def series(d, sign):
        v = total = F(1)
        for k in range(1, 181):
            v *= F(sign*10, d+k)
            total += v
        nxt = v*F(10, d+181)
        if sign == -1:  # decreasing alternating tail
            return total-nxt, total
        return total, total+nxt/(1-F(10, d+182))

    target = F(19, 20)
    assert series(189, -1)[1] < target < series(190, -1)[0]
    assert 1/series(198, 1)[0] < target < 1/series(199, 1)[1]
    for d in (189, 190):
        close(float(series(d, -1)[0]), beta_bound(d, 10))

    # At the intercept h*A = p_n + slope*(A-Q_n), Q_n/p_n is the positive series.
    slope = 1-F(10, 199)
    pmf_scale = F(10**199, factorial(199))
    lo, hi = series(199, 1)
    lower = series(0, -1)[0]*pmf_scale*(1-slope*hi)/(target-slope)
    upper = series(0, -1)[1]*pmf_scale*(1-slope*lo)/(target-slope)
    assert F(12749826, 10**7) < lower*10**178 < upper*10**178 < F(12749827, 10**7)
    p = poisson.pmf([198, 199], 10)
    q = poisson.sf([197, 198], 10)
    margin = p-.95*q
    mix = margin[1]/(margin[1]-margin[0])
    assert 0 < mix < 1
    close((mix*q[0]+(1-mix)*q[1])/float(lower), 1, 3e-9)
    print(f"B2/B4: A* in (1.2749826, 1.2749827)e-178, d_min=190, mix_198={mix:.7g}")


def first_report(K, initial, L):
    """K is the substochastic kernel before a first report."""
    d = len(K)
    exit_prob = 1-K.sum(axis=1)
    row = initial.copy()
    cumulative = 0.
    a = []
    for j in range(1, 121):
        mass = row @ exit_prob
        a.append(mass)
        cumulative += mass
        assert j*mass <= d*cumulative+1e-13
        row = row @ K
    n = np.arange(1, len(a)+1)
    pmf, tail = poisson.pmf(n, L), poisson.sf(n-1, L)
    assert poisson.sf(n[-1], L) < 1e-32
    A, S = tail @ a, pmf @ a
    assert S <= max(pmf)+1e-14
    assert S <= np.interp(A, tail[::-1], pmf[::-1])+1e-14
    # Independently propagate mass in continuous exposure. Add two terminal
    # states, first report with no later event, and at least one later event.
    Q = np.zeros((d+2, d+2))
    Q[:d, :d] = K-np.eye(d)
    Q[:d, d] = exit_prob
    Q[d, d:] = [-1, 1]
    reported = np.r_[initial, 0., 0.] @ expm(Q*L)
    close([S, A], [reported[d], reported[d:].sum()])
    assert S/A <= beta_bound(d, L)+1e-12
    return A, S


def kernels():
    rng = np.random.default_rng(8632)
    for d in (1, 2, 5, 9):
        for L in (.1, 1., 4.2, 10., 16.):
            K = rng.dirichlet(np.ones(d+1), size=d)
            first_report(K[:, :-1], rng.dirichlet(np.ones(d)), L)
            # Equilibrium selected in the blank sector.
            W = rng.uniform(.01, 2, size=(d+1, d+1))
            W += W.T.copy()
            pi = W.sum(axis=1)
            K = W/pi[:, None]
            A, S = first_report(K[:-1, :-1], pi[:-1]/sum(pi[:-1]), L)
            r = -log1p(-A)/L
            assert 0 < r <= 1+1e-10
            bound = quad(lambda x: r*exp(-r*x-(L-x)), 0, L)[0]
            assert S <= bound+1e-13 and S/A <= -expm1(-L)/L+1e-12
            A2, S2 = first_report(np.array([[1-r]]), np.ones(1), L)
            close([A2, S2], [A, bound])
    print("B1/B3/B5: 20 random, 20 reversible and 20 sharp two-state comparisons.")
    for d in (2, 4, 7):
        gap = []
        for u in (.1, .01, .001):
            off = np.diag(np.full(d, u), 1)
            K = off+off.T
            K += np.diag(1-K.sum(axis=1))
            close(K, K.T)
            A, S = first_report(K[:-1, :-1], np.eye(d)[0], 4.)
            gap.append(beta_bound(d, 4.)-S/A)
        assert 0 < gap[2] < gap[1] < gap[0]
    print("B3: rare symmetric walks approach the bound at three state counts.")


def cooling():
    L, E = 10., 1.
    J = quad(lambda z: -expm1(-L*z)/z, 0, 1)[0]
    close(J, np.euler_gamma+log(L)+exp1(L))
    for eta in (.05, .01, .001, .0001, 1e-6):
        M = 2*log(1/eta)
        a = eta*(1-sqrt(eta))/J
        delta = a/M
        m = -log1p(-log(2)/M)/delta
        close(exp(M*expm1(-delta*m)), .5)
        assert delta < 1
        for t in (0., 5., 100.):
            write = a/(1+t)**(1+delta)
            erase = a*exp(-E)/(1+t)**(1+delta+E)
            close(erase/write, exp(-E*(1+log1p(t))))

        # Integrate mistakes directly; subtracting an almost-unit success
        # probability is inaccurate. The unused tail is bounded by O(a exp(-60)).
        def incorrect(x):
            density = a*exp(-delta*x+M*expm1(-delta*x))
            rest = L*exp(-x)+a*exp(-E-(E+delta)*x)/(E+delta)
            return density*(-expm1(-rest))

        error = exp(-M)+quad(incorrect, 0, 60, epsabs=1e-15)[0]
        bound = exp(-M)+a*J+a*a*exp(-E)/((E+delta)*(E+2*delta))
        universal = log(2)/m*quad(lambda x: -expm1(-L*exp(-x))*exp(-x*log(2)/m),
                                    0, min(m, 60))[0]
        assert universal <= error <= bound <= eta
        ratio = m*eta/(log(2)*J)
        print(f"B6/B7: eta={eta:g}, error={error:.8g}, log median={m:.7g}, ratio={ratio:.6f}")
    assert 1 < ratio < 1.02


if __name__ == "__main__":
    exact_example()
    kernels()
    cooling()
