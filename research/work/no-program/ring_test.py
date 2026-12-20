"""Two domain walls on a ring. Run as python -B -W error ring_test.py.

The downward/upward *total* rates in the interior are 2/3 and 1/3.
The only initial randomness needed for the full TV identity is uniform
translation. The recurrence test uses a new origin at width one. No
microscopic trajectory is sampled and no fitted time parameter is used.
"""
from math import ceil, exp, floor, log, sqrt
import numpy as np
from scipy.linalg import expm, solve
from scipy.special import ndtr


P, Q = 2/3, 1/3
R, V = Q/P, P-Q


def same(x, y, tol=3.e-12):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


def tv(x, y):
    return float(.5*np.abs(x-y).sum())


def equilibrium(n):
    weights = np.exp2(-np.arange(n-1, dtype=float))
    return weights/weights.sum()


def width_generator(n):
    g = np.diag(np.full(n-2, P), -1) + np.diag(np.full(n-2, Q), 1)
    return g - np.diag(g.sum(axis=1))


def spin_check(n):
    # Enumerate actual spin words with two changes including the closing bond.
    words = [b for b in range(1 << n)
             if sum(((b >> j) ^ (b >> ((j+1) % n))) & 1
                    for j in range(n)) == 2]
    size = n*(n-1)
    assert len(words) == size
    index = {b:i for i,b in enumerate(words)}
    k = np.array([b.bit_count() for b in words])
    collect = np.eye(n-1)[k-1]
    scatter = collect.T/n
    same(scatter @ collect, np.eye(n-1))
    gen = np.zeros((size, size))
    for i,b in enumerate(words):
        for j in range(n):
            if ((b >> ((j-1) % n)) ^ (b >> ((j+1) % n))) & 1:
                rate = (.5*P if b & (1 << j) else .5*Q)
                gen[i, index[b ^ (1 << j)]] += rate
                gen[i, i] -= rate
    g = width_generator(n)
    same(gen @ collect, collect @ g)
    same(scatter @ gen, g @ scatter)
    pi = equilibrium(n)
    stationary = pi @ scatter
    flux = stationary[:, None]*gen
    same(flux, flux.T)
    same(stationary @ gen, 0.)
    total = float(-np.trace(flux))
    same(total, 2*Q*(1-R**(n-2))/(1-R**(n-1)))
    # Compare the two distinct matrix exponentials, including at the TV window.
    for t in (0., .3, n, n/V, 2*n/V):
        full = scatter[-1] @ expm(t*gen)
        width = expm(t*g)[-1]
        same(full, width @ scatter)
        same(tv(full, stationary), tv(width, pi))
        same(evolved(n, [t])[0], width)
    # Without averaging over the initial position, this reduction fails.
    one = np.eye(size)[np.flatnonzero(k == n-1)[0]]
    assert tv(one, stationary) > tv(one @ collect, pi)
    return total


def poisson_window(t):
    # Uniformization rate one. Sum the Poisson law around the mode to avoid
    # e^(-t) underflow. Each discarded tail is bounded by a Chernoff estimate.
    if t == 0.:
        return 0, np.ones(1)
    mode = floor(t)
    radius = ceil(12*sqrt(t)+64)
    lo, hi = max(0, mode-radius), mode+radius
    for j in (lo-1, hi+1):
        if j >= 0:
            log_bound = -t if j == 0 else -t+j+j*log(t/j)
            assert log_bound < -45
    pmf = np.ones(hi-lo+1)
    pmf[:mode-lo] = np.cumprod(np.arange(mode, lo, -1)/t)[::-1]
    pmf[mode-lo+1:] = np.cumprod(t/np.arange(mode+1, hi+1))
    return lo, pmf/pmf.sum()


def evolved(n, dates):
    plans = [(lo, weights, np.zeros(n-1))
             for lo, weights in map(poisson_window, dates)]
    v = np.zeros(n-1)
    v[-1] = 1.
    w = np.empty_like(v)
    for j in range(max(lo+len(weights) for lo, weights, _ in plans)):
        for lo, weights, acc in plans:
            if 0 <= j-lo < len(weights):
                acc += weights[j-lo]*v
        # One attempted update. Outward attempts at endpoints leave k unchanged.
        w[:-1] = P*v[1:]
        w[-1] = 0.
        w[1:] += Q*v[:-1]
        w[0] += P*v[0]
        w[-1] += Q*v[-1]
        v, w = w, v
    result = np.stack([acc for _, _, acc in plans])
    same(result.sum(axis=1), 1., 1.e-11)
    assert result.min() >= 0.
    return result


def cutoff():
    z = np.array([-2., -1., 0., 1., 2.])
    target = ndtr(-z)
    print("TV from uniform position, k0=N-1, z=-2,-1,0,1,2")
    print("Phi(-z)", " ".join("%.6f" % x for x in target))
    errs = []
    for n in (96, 384, 1536, 6144):
        dates = n/V+z*sqrt(n*(P+Q)/V**3)
        pi = equilibrium(n)
        rows = evolved(n, dates)
        profile = np.array([tv(row, pi) for row in rows])
        assert np.all(np.diff(profile) < 0.)
        err = max(abs(profile-target))
        errs.append(err)
        frac = float(rows[2] @ np.arange(1, n)/n)
        print("N=%4d" % n, " ".join("%.6f" % x for x in profile),
              "max error %.6f, mean k/N at z=0 %.6f" % (err, frac))
    assert np.all(np.diff(errs) < 0.) and errs[-1] < .04


def mean_exact(m):
    # The expected first hit of m from 1. Verify each of the backward
    # equations after multiplying by 3. Work with integers even at m=512.
    d = 0
    mean = 0
    for i in range(1, m):
        prev, d = d, 3*(2**i-1)
        assert d - 2*prev == 3
        mean += d
    assert mean == 6*(2**(m-1)-1) - 3*(m-1)
    return mean


def transform(m, s):
    # Independent passage increments i -> i+1. d=1-E exp(-s tau).
    # Recursing for d rather than 1-d preserves exponentially small s.
    d = acc = 0.
    for _ in range(1, m):
        d = (s+P*d)/(Q+s+P*d)
        acc += np.log1p(-d)
    return exp(acc)


def recurrence():
    for m in (3, 5, 9, 13, 17):
        # Keep the diagonal for jumps to m. The killed semigroup is
        # substochastic and is not a reflecting walk at m-1.
        g = width_generator(m+1)[:-1, :-1]
        unit = np.ones(m-1)
        mu = mean_exact(m)
        same(solve(-g, unit)[0], mu, 2.e-10)
        for z in (.25, 1., 3.):
            s = z/mu
            same(transform(m, s), solve(s*np.eye(m-1)-g, -g @ unit)[0],
                 2.e-10)
        surv = float(expm(mu*g)[0].sum())
        print("m=%2d E1(tau)=%d survival at mean %.8f" % (m, mu, surv))
    assert abs(surv-exp(-1.)) < .001
    for m in (8, 16, 24, 48, 128, 512):
        mu = mean_exact(m)
        err = max(abs(transform(m, z/mu) - 1/(1+z)) for z in (.25, 1., 3.))
        print("m=%3d max Exp(1) transform discrepancy %.3g" % (m, err))
    assert err < 1.e-12


if __name__ == "__main__":
    for n in (4, 5, 6, 8, 10):
        rate = spin_check(n)
        print("N=%d full spin generator and TV checked, jump rate %.8f" %
              (n, rate))
    cutoff()
    recurrence()
