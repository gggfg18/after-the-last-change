"""Cross-check jumps.md. Run with python -B -W error jumps.py (NumPy, SciPy)."""

from itertools import product
from math import log, pi as PI

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.stats import poisson


def check(actual, expected, tol=2e-10):
    assert_allclose(actual, expected, rtol=tol, atol=tol)


def generator(rates):
    q = rates.astype(float).copy()
    np.fill_diagonal(q, 0.0)
    np.fill_diagonal(q, -q.sum(axis=1))
    return q


def observables(p, q):
    i, j = np.where(np.triu(q, 1) > 0)
    a, b = p[i] * q[i, j], p[j] * q[j, i]
    activity = a + b
    current = a - b
    # d is defined to be zero if both endpoint probabilities are zero.
    d = np.divide(abs(current), activity, out=np.zeros_like(a), where=activity > 0)
    return activity, current, d


def sigma(p, q):
    i, j = np.where(np.triu(q, 1) > 0)
    a, b = p[i] * q[i, j], p[j] * q[j, i]
    return (a - b) @ np.log(a / b)


def spectral(q, pi):
    root = np.sqrt(pi)
    h = -root[:, None] * q / root[None, :]
    check(h, h.T)
    rates, columns = np.linalg.eigh(h)
    check(rates[0], 0)
    v = columns[:, 1:] / root[:, None]
    return rates[1:], v


def endpoint_tv(p, pi, transition):
    # Joint endpoint law minus its transpose.
    joint = p[:, None] * transition
    direct = abs(joint - joint.T).sum() / 2
    r = p / pi
    check(direct, np.sum(pi[:, None] * transition * abs(r[:, None] - r)) / 2)
    return direct


def gini(p, pi):
    return abs(np.outer(p, pi) - np.outer(pi, p)).sum() / 2


def coefficients(p, pi, v):
    r = p / pi
    levels = np.unique(np.r_[0.0, r])
    a = np.zeros(v.shape[1])
    for lo, hi in zip(levels[:-1], levels[1:]):
        u = (r > lo).astype(float)
        a += (hi - lo) * ((pi * u) @ v) ** 2
    return a


def check_paths(p, pi, q, step=0.18, intervals=4):
    # Enumerate uniformly sampled movies with observed endpoints.
    n = len(pi)
    transition = expm(q * step)
    tv = 0.0
    peak_bias = 0.0
    for path in product(range(n), repeat=intervals + 1):
        x = np.asarray(path)
        forwards = p[x[0]] * np.prod(transition[x[:-1], x[1:]])
        backwards = p[x[-1]] * np.prod(transition[x[1:], x[:-1]])
        reference = pi[x[0]] * np.prod(transition[x[:-1], x[1:]])
        check(forwards, reference * p[x[0]] / pi[x[0]])
        check(backwards, reference * p[x[-1]] / pi[x[-1]])
        if forwards + backwards > 0:
            peak_bias = max(peak_bias, abs(forwards - backwards) / (forwards + backwards))
        tv += abs(forwards - backwards) / 2
    check(tv, endpoint_tv(p, pi, expm(q * step * intervals)))
    r = p / pi
    check(peak_bias, (r.max()-r.min())/(r.max()+r.min()))
    return tv


def check_mixture(p, pi, q):
    # The auxiliary pure birth process is only a decomposition of p(t).
    n = len(p)
    beta = spectral(q, pi)[0][::-1]
    birth = generator(np.diag(beta, 1))
    matrix = np.eye(n)
    mus = [p]
    for b in beta:
        matrix = matrix @ (np.eye(n) + q / b)
        assert matrix.min() >= -5e-11
        check(matrix.sum(axis=1), 1)
        mus.append(p @ matrix)
    check(matrix, np.tile(pi, (n, 1)))
    mus = np.asarray(mus)
    check(mus @ q, birth @ mus)
    check(expm(birth * 0.4)[0] @ mus, p @ expm(q * 0.4))
    assert abs(np.diff(mus, axis=0)).sum() / 2 <= n - 1 + 1e-10


def check_reversible():
    rng = np.random.default_rng(17013)
    cases = 0
    for n in range(2, 9):
        for trial in range(8):
            pi = rng.uniform(0.3, 2.0, n)
            pi /= pi.sum()
            p0 = rng.uniform(0.03, 1.5, n)
            p0 /= p0.sum()
            base = rng.uniform(0.05, 0.6, (n, n))
            c = (base + base.T) / (2 * n**2)
            if trial == 0:  # Repeated nonzero eigenvalues.
                c = np.outer(pi, pi)
            q = generator(c / pi[:, None])
            rates, v = spectral(q, pi)
            check_mixture(p0, pi, q)
            if n == 3 and trial == 2:
                tv = check_paths(p0, pi, q)
                check(check_paths(pi, pi, q), 0)
                check_paths(np.eye(n)[0], pi, q)
                print(f"Enumerated {n**5} movies per start: TV = {tv:.9f}, equilibrium TV = 0")
            for s in (0, 0.25, 0.9):
                p = p0 @ expm(s * q)
                r = p / pi
                deriv = p @ q
                a, j, d = observables(p, q)
                i_abs = abs(j).sum()
                entropy = sigma(p, q)
                check(entropy, -deriv @ np.log(r))
                check(entropy, 2 * a @ (d * np.arctanh(d)))
                assert 2 * a @ (d**2) <= entropy + 1e-11
                for h in (0.1, 0.4, 0.7):
                    assert a[d >= h].sum() * h * log((1+h)/(1-h)) <= entropy + 1e-11
                check(a @ d, i_abs)
                coeff = coefficients(p, pi, v)
                check(coeff.sum(), gini(p, pi))
                check(coeff @ rates, i_abs)
                for length in (0.05, 0.4, 2.0):
                    direct = endpoint_tv(p, pi, expm(q * length))
                    check(direct, -coeff @ np.expm1(-rates * length))
                chi2 = np.sum((p0 - pi)**2 / pi)
                assert gini(p, pi) <= np.exp(-rates[0] * s) * np.sqrt(chi2 / 2) + 1e-11
                peak = (r.max()-r.min())/(r.max()+r.min())
                assert d.max() <= peak + 1e-11
                assert peak <= np.exp(-rates[0] * s) * np.sqrt(chi2 / pi.min()) + 1e-11
                w = np.sign(r[:, None] - r) @ pi
                ii, jj = np.where(np.triu(q, 1) > 0)
                m = np.min(pi[ii] + pi[jj])
                assert -w @ deriv >= m * i_abs - 1e-11
                assert i_abs <= (n-1) * abs(deriv).sum() / 2 + 1e-11
                cases += 1
    print(f"Reversible generators: {cases} snapshots, endpoint spectra and both current bounds OK")


def check_segment():
    for n in range(2, 9):
        pi = np.ones(n) / n
        q = generator(np.eye(n, k=1) + np.eye(n, k=-1))
        rates, v = spectral(q, pi)
        check_mixture(np.eye(n)[0], pi, q)

        def integrand(t):
            p = expm(q * t)[0]
            delta = p[:-1] - p[1:]
            assert delta.min() >= -1e-11
            return np.sum(abs(delta))

        # The endpoint law after 30 inverse gaps is exponentially close to equilibrium.
        end = 30 / rates[0]
        total, err = quad(integrand, 0, end, epsabs=1e-10, epsrel=1e-10)
        assert err < 1e-8
        check(total, (n-1)/2, 2e-9)
        check(gini(np.eye(n)[0], pi) * n/2, total, 2e-9)
        check(np.sum(coefficients(np.eye(n)[0], pi, v)), 1-1/n)
    print("Uniform line n = 2..8: integrated absolute current equals (n-1)/2")


def check_two_states():
    rate, eps = 1.7, 0.1
    h = 1-2*eps
    q = generator(rate * np.array([[0, 1], [1, 0]]))
    pi = np.array([0.5, 0.5])
    cutoff = -log(h) / (2 * rate)

    def direction(t):
        return observables(expm(q*t)[0], q)[2][0]

    check(direction(cutoff), h)
    mean, _ = quad(lambda t: rate * (direction(t) >= h), 0, 1.0, points=[cutoff])
    check(mean, -0.5 * log(h))
    assert mean < log(2) / (h * log((1-eps)/eps))
    entropy, _ = quad(lambda t: sigma(expm(q*t)[0], q), 0, 12/rate, epsabs=1e-11)
    check(entropy, log(2), 1e-9)
    for s in (0.0, 0.2, 1.0):
        for length in (0.05, 0.45, 4.0):
            p = expm(q*s)[0]
            expected = np.exp(-2*rate*s) * (-np.expm1(-2*rate*length)) / 2
            check(endpoint_tv(p, pi, expm(q*length)), expected)
    print(f"Two states: entropy = {entropy:.9f}, E[N_eps] = {mean:.9f} (eps = {eps})")


def check_register():
    size = 8
    for mean in (0.3, 4.8, 100.0, 10000.0):
        # Include all modes and enough of each tail for the modal window.
        k = np.arange(int(mean) + 10 * size + int(15*np.sqrt(mean)) + 1)
        mass = poisson.pmf(k, mean)
        check(mass.sum(), 1, 1e-9)
        best = np.sort(mass)[-size:].sum()
        modular = sum(np.max(mass[r::size]) for r in range(size))
        consecutive = np.max(np.convolve(mass, np.ones(size), mode='valid'))
        check(best, modular)
        check(best, consecutive)
        print(f"8-symbol register, Poisson mean {mean:7.1f}: optimum = {best:.9f}")
    check(best * np.sqrt(2*PI*mean) / size, 1, 0.001)


def check_ring():
    q = generator(np.array([[0, 4, 1], [1, 0, 4], [4, 1, 0]]))
    pi = np.ones(3)/3
    check(pi @ q, 0)
    a, _, d = observables(pi, q)
    check(a.sum(), 5)
    check(d, 0.6)
    check(sigma(pi, q), 3*log(4))
    print("Stationary driven ring: activity 5, direction bias 0.6, entropy rate 3 log(4)")


if __name__ == "__main__":
    check_two_states()
    check_ring()
    check_reversible()
    check_segment()
    check_register()
    print("All numerical checks passed.")

