"""Numerical checks for no-drift.md. Run python -B -W error no-drift.py."""

from math import exp, log, sqrt, tanh
import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import solve_ivp
from scipy.special import rel_entr, xlogy
from scipy.stats import poisson


def check(x, y, tol=3e-10):
    assert_allclose(x, y, atol=tol, rtol=tol)


def rate_function(delta):
    return float((xlogy(1+delta, 1+delta) + xlogy(1-delta, 1-delta)) / 2)


def binary_kl(p, q):
    return float(rel_entr(p, q) + rel_entr(1-p, 1-q))


def factors(p, k, score, lam):
    """All row i, column j entries are oriented from i to j."""
    flows = p[:, None] * k
    rev = flows.T / p[:, None]
    fwd_discount = 1 + np.tanh(lam * score)
    rev_discount = 1 - np.tanh(lam * score)
    mask = k > 0
    assert np.array_equal(mask, mask.T)
    ratio = np.divide(rev, k, where=mask, out=np.ones_like(k))
    fw = np.sqrt(ratio) * fwd_discount
    bw = rev_discount / np.sqrt(ratio)
    h = (np.sqrt(k) - np.sqrt(rev))**2
    check(fw[mask], bw.T[mask])
    check(k * (fw - 1) + rev * (bw - 1), -h)
    i, j = np.where(np.triu(mask, 1))
    a, b = flows[i, j], flows[j, i]
    sigma = np.sum((a-b) * np.log(a/b))
    correction = np.sum((np.sqrt(a) - np.sqrt(b))**2)
    check(p @ h.sum(axis=1), 2 * correction)
    r = sigma/2 - correction
    assert -1.e-12 <= r <= sigma/2 + 1.e-12
    tilted = k * fw
    np.fill_diagonal(tilted, -k.sum(axis=1) + h.sum(axis=1)/2)
    return tilted, sigma, r


def check_norm_identity():
    rng = np.random.default_rng(34901)
    examples = 0
    for n in range(2, 10):
        for _ in range(50):
            p = rng.dirichlet(np.full(n, 1.3))
            k = rng.uniform(0.02, 4., size=(n, n))
            np.fill_diagonal(k, 0)
            score = np.triu(rng.uniform(-1, 1, size=k.shape), 1)
            score -= score.T.copy()
            lam = rng.uniform(-4, 4)
            weights = rng.normal(size=n)
            w = p * weights
            tilted, _, _ = factors(p, k, score, lam)
            dp = p @ k - p * k.sum(axis=1)
            dw = w @ tilted
            lhs = np.dot(dw, weights) - np.dot(dp, weights**2)/2
            flow = p[:, None] * k
            rhs = -np.sum(np.sqrt(flow * flow.T) * (weights[:, None] - weights)**2)/2
            check(lhs, rhs)
            examples += 1
    print(f"Weighted norm identity and both multipliers: {examples} tests passed")


def check_inhomogeneous():
    """Direct Feynman-Kac integration. Two choices sharply suppress a pair's occupancy."""
    def trial(scale, lam):
        def rhs(t, y):
            p, w = y[:4], y[4:8]
            k = np.array([
                [0, 1.3, 0.4, 0.1],
                [2.1+np.sin(t), 0, 0.3, 0.2],
                [0.7*scale, 1.2*scale, 0, 2.3+np.cos(t)],
                [0.2*scale, 0.8*scale, 0.6, 0]])
            score = np.zeros_like(k)
            score[0, 1] = np.cos(t)
            score[1, 0] = -np.cos(t)
            q, sigma, r = factors(p, k, score, lam)
            return np.r_[p @ k - p * k.sum(axis=1), w @ q, sigma, r]
        p0 = np.array([scale, scale, 2, 3]) / (5 + 2*scale)
        sol = solve_ivp(rhs, (0., 3.5), np.r_[p0, p0, 0., 0.], method="DOP853",
                        atol=2.e-15, rtol=1.e-11, t_eval=np.linspace(0, 3.5, 65))
        assert sol.success
        p, w = sol.y[:4], sol.y[4:8]
        assert np.min(p) > 0 and np.min(w) > 0
        check(p.sum(axis=0), 1.)
        norm_squared = np.sum(w*w/p, axis=0)
        assert np.max(np.diff(norm_squared)) < 2.e-10
        assert np.max(w.sum(axis=0)) <= 1 + 2.e-10
        sigma, r = sol.y[-2:, -1]
        if lam == 0.:
            assert w[:, -1].sum() + 1.e-10 >= exp(-r)
        return w[:, -1].sum(), sigma, r, np.min(p[0]+p[1])

    for scale in (1.0, 1.e-4, 1.e-8):
        trials = np.array([trial(scale, l) for l in (-2., 0., 0.75, 2.)])
        check(trials[:, 1], trials[0, 1])
        check(trials[:, 2], trials[0, 2])
        print(f"Time-dependent pair, min endpoint mass = {trials[0,3]:.3g}, "
              f"Sigma = {trials[0,1]:.8f}, R = {trials[0,2]:.8f}, "
              f"max terminal moment = {trials[:,0].max():.10f}")


def check_ring():
    """Biased 3-cycle: the two directional counts are independent Poisson variables."""
    m = np.arange(110)
    plus = m[:, None]
    minus = m[None, :]
    n, s = plus + minus, plus - minus
    tests = 0
    for a, b, t in ((1., 1., 4.), (1.1, 0.8, 6.), (3.4, 0.35, 3.)):
        prob = np.outer(poisson.pmf(m, t*a), poisson.pmf(m, t*b))
        y = s*log(a/b)/2 - t * (sqrt(a)-sqrt(b))**2
        weighted = prob * np.exp(-y)
        sym = poisson.pmf(m, t*sqrt(a*b))
        check(weighted, np.outer(sym, sym), 1.e-13)
        check(prob.sum(), 1.)
        check(weighted.sum(), 1.)
        r = t * ((a-b)*log(a/b)/2 - (sqrt(a)-sqrt(b))**2)
        check(np.sum(prob*y), r)
        for lam in (-1.7, -0.1, 0., 0.65, 2.):
            moment = weighted * np.exp(lam*s - n*np.log(np.cosh(lam)))
            check(moment.sum(), 1.)
            check((moment*plus).sum(), t*sqrt(a*b)*(1+tanh(lam)))
        for delta in (0.2, 0.63, 1.):
            for minimum in (1, 5, 12, 24):
                for signed in (s, -s, np.abs(s)):
                    event = (n >= minimum) & (signed >= delta*n)
                    p, q = prob[event].sum(), weighted[event].sum()
                    mult = 1 if signed is s else (2 if signed.min() == 0 else 1)
                    q0 = min(1., mult*exp(-minimum*rate_function(delta)))
                    assert q <= q0 + 1.e-13
                    assert binary_kl(p, q) <= r + 1.e-12
                    if p > q0:
                        assert binary_kl(p, q0) <= r + 1.e-12
                    tests += 1
        print(f"Ring rates ({a:g}, {b:g}) over T={t:g}: R = {r:.9f}, E[Z] = 1")
    print(f"Ring tail and binary entropy comparisons: {tests} tests passed")


if __name__ == '__main__':
    check_norm_identity()
    check_inhomogeneous()
    check_ring()
    print("All checks passed.")

