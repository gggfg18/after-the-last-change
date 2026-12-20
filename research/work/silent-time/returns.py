"""Independent checks for returns.md. Run with python -B -W error returns.py."""
from itertools import product
from math import ceil, exp, log, pi, sqrt

import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import expm
from scipy.stats import binom, norm


def same(Q, stationary, emissions, t):
    return np.sum((stationary[:, None] * emissions) * (expm(t * Q) @ emissions))


def roots_of_differences(values, order):
    # The first 2*order differences determine the recurrence.
    d = np.diff(values)
    A = np.array([d[i:i+order] for i in range(order)])
    coef = np.linalg.solve(A, d[order:2*order])
    for i in range(len(d)-order):
        assert_allclose(d[i:i+order] @ coef, d[i+order], atol=4e-13)
    return np.roots(np.r_[1.0, -coef[::-1]])


def finite_checks():
    rng = np.random.default_rng(431)
    for n in (3, 4, 7):
        for reversible in (True, False):
            for _ in range(6):
                flows = rng.uniform(.2, 1, (n, n))
                if reversible:
                    flows = flows + flows.T
                else:
                    # A positive circulant with no imposed symmetry.
                    flows = np.array([np.roll(flows[0], j) for j in range(n)])
                stationary = rng.uniform(1, 2, n)
                stationary /= stationary.sum()
                Q = flows / stationary[:, None] / n**2
                Q -= np.diag(Q.sum(axis=1))
                assert_allclose(stationary @ Q, 0, atol=2e-15)
                f = rng.dirichlet([2, 3], size=n)
                u, s = rng.uniform(.1, .8), rng.uniform(1, 2)
                c = lambda t: same(Q, stationary, f, t)
                assert c(0) > c(u)
                if reversible:
                    assert c(u) > c(s)
                diff = [c(k*u) - c(k*s) for k in range(2*n-2)]
                assert max(np.abs(diff)) > 1e-8
                for P in (expm(u*Q), expm(s*Q)):
                    delta = np.max(np.abs(P[:, None, :] - P[None, :, :]).sum(axis=2))/2
                    for k in range(1, 5):
                        beta = np.max(np.abs(np.linalg.matrix_power(P, k)-stationary).sum(axis=1))/2
                        assert beta <= delta**k + 2e-14
    print("B1/B2/B3/B5: 36 chains, stationary identities and contraction checked.")

    p, q = 1., .02
    P = np.roll(np.eye(3), 1, axis=1)
    Q = p*P + q*P.T - (p+q)*np.eye(3)
    f = np.array([[0., 1.], [1., 0.], [1., 0.]])
    omega = sqrt(3)*(p-q)/2
    c = lambda t: same(Q, np.full(3, 1/3), f, t)
    u, s = pi/(2*omega), 3*pi/(2*omega)
    assert_allclose(c(u), c(s), atol=2e-15)
    assert abs(c(2*u)-c(2*s)) > 1e-5
    t, w = .8, pi/omega  # at w the two complex roots coalesce
    a, b = [roots_of_differences([c(k*v) for k in range(1, 6)], r)
            for v, r in ((t, 2), (w, 1))]
    assert_allclose(log(abs(a[0]))/log(abs(b[0])), t/w, atol=2e-11)
    print(f"B3/B4: same adjacent pair, lag-two gap={abs(c(2*u)-c(2*s)):.9g}; "
          f"alias-safe ratio={t/w:.10f}.")

    # A genuinely non-diagonalizable generator with a visible nilpotent term.
    A, B = np.array(list(product((-1., 1.), repeat=2))).T
    Q = np.ones((4, 4))/4 - np.eye(4) + .7*np.outer(A, B)/4
    f = np.c_[1+.4*(A+B), 1-.4*(A+B)]/2
    for t in (.3, 1.4):
        values = [same(Q, np.full(4, .25), f, k*t) for k in range(1, 8)]
        times = np.arange(1, 8)*t
        assert_allclose(values, .5+.08*(2+.7*times)*np.exp(-times), atol=3e-15)
        r = roots_of_differences(values, 2)
        assert_allclose(r.prod(), exp(-2*t), atol=2e-12)
    print("B4: Jordan polynomial and repeated-root product checked.")


def equilibrium():
    # Rate 1/2 in both directions. Under either hypothesis the number of
    # changes is binomial; the smaller count favours the smaller gap.
    delta, b = log(2), 16.
    gaussian = norm.cdf((1-exp(-delta))*sqrt(b)/2)
    for t in (1., 2., 3., 4., 5.):
        n = ceil(b*exp(2*t))
        p, q = (1-exp(-t))/2, (1-exp(-(t+delta)))/2
        boundary = int(n * log((1-p)/(1-q)) / log(q*(1-p)/(p*(1-q))))
        success = (binom.cdf(boundary, n, p)+binom.sf(boundary, n, q))/2
        print(f"B6/B7: t={t:.0f}, N={n+1}, exact={success:.9f}, limit={gaussian:.9f}.")
    assert abs(success-gaussian) < 1e-5


def three_times():
    lam, mu, eta = 1., 2.5, .31
    A, B, X = np.array(list(product((-1., 1.), repeat=3))).T
    identity = np.eye(8)
    Q = lam*(np.ones((8, 8))/8-identity)+(mu-lam)/2*(identity[np.arange(8)^1]-identity)
    Q += eta/8*(np.outer(A, X)+np.outer(B, A*X)+np.outer(X, B))
    assert np.min(Q[~np.eye(8, dtype=bool)]) > 0
    assert_allclose(Q.sum(axis=0), 0, atol=1e-15)
    assert_allclose(Q.sum(axis=1), 0, atol=1e-15)
    for t in (.05, .4, 1., 2., 4., 6., 8., 9.):
        P = expm(t*Q)
        q, r = exp(-lam*t), exp(-mu*t)
        h = (q-r)/(mu-lam)
        g = (h-t*r)/(mu-lam)
        assert_allclose(P @ X, r*X+eta*h*A, atol=2e-15)
        assert_allclose(P.T @ X, r*X+eta*h*B+eta**2*g*A*X, atol=2e-15)
        triple = (X @ P) @ (X*(P @ X))/8
        assert_allclose(triple, eta**3*h*g, rtol=1e-8, atol=2e-19)
        # Include the subleading pair signal for the finite-time check.
        worst = 0.
        for word in product((-1, 1), repeat=7):
            pred = np.full(8, .125)
            for x in word:
                pred *= (X == x)
                pred = (pred/pred.sum()) @ P
            residual = (pred @ X-r*word[-1])/q**2
            target = (eta/(mu-lam))**3*word[-1]*word[-2]
            worst = max(worst, abs(residual-target))
        print(f"B8: t={t:4.2f}, triple/q^2={triple/q**2:.9g}, "
              f"worst scaled residual on 128 words={worst:.6g}.")
    assert worst < 5e-6


if __name__ == "__main__":
    finite_checks()
    equilibrium()
    three_times()
