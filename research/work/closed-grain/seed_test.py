"""CF59-62: finite counts and limits on a prescribed reaction parameter.

All waiting times are in the dimensionless coordinate kappa * xi.
These tests do not substitute a stochastic source in Einstein's equations.
"""
from math import exp, log, pi, sqrt

import numpy as np
from numpy.testing import assert_allclose as close
from scipy.linalg import expm, solve
from scipy.special import gamma


def count_generator(n):
    k = np.arange(n + 1, dtype=float)
    # Multiply integer factors first. This keeps mirror rates bit-identical,
    # avoiding a spurious tiny eigenvalue split in triangular exponentiation.
    rates = k * (n - k) / n
    return np.diag(rates[:-1], k=1) - np.diag(rates)


def check_finite():
    # Direct finite generator vs sums of waiting times. Include both boundaries.
    for n in (2, 3, 5, 8, 13, 23, 40):
        Q = count_generator(n)
        x = np.arange(n + 1, dtype=float) / n
        close(Q @ x, x * (1 - x), atol=2e-14)
        assert not np.any(Q[[0, -1]])
        assert np.linalg.matrix_rank(Q) == n - 1
        A = -Q[1:n, 1:n]
        ones = np.ones(n - 1)
        mean = solve(A, ones)
        second = solve(A, 2 * mean)
        b = 1.0 / np.arange(1, n)
        H = b.sum()
        close(mean[0], 2 * H, rtol=2e-13)
        close(second[0] - mean[0] ** 2, 2 * (b @ b) + 4 * H / n, rtol=2e-12)
        perm = np.roll(np.arange(n + 1), 2)
        indices = np.ix_(perm, perm)
        for theta in (0.0, 0.2, 1.0, 2.5, log(n), 2 * log(n), 60.0):
            P = expm(theta * Q)
            # Break triangular ordering for a second matrix-exponential path.
            close(P[indices], expm(theta * Q[indices]), atol=2e-12, rtol=0)
            close(P.sum(axis=1), 1, atol=2e-12, rtol=0)
            close(P[[0, -1]], np.eye(n + 1)[[0, -1]], atol=2e-13)
            assert P.min() >= -2e-14
            assert P[1, n] <= (-np.expm1(-theta)) ** (n - 1) + 2e-12
            if theta == 60.0:
                assert P[1:n, 1:n].sum(axis=1).max() < 1e-12
    print("CF59-60: generator, drift, absorbing states, hitting moments and finite-horizon bound checked.")


def characteristic(w, shift):
    # Independent Exp(1)'s with signed real weights, minus a deterministic shift.
    return np.exp(-0.5 * np.log1p(w * w).sum() + 1j * (np.arctan(w).sum() - shift))


def check_limits():
    # G = EulerGamma + sum (E_k - 1) / k, in distribution.
    # Sharing the E_k's rather than using independent copies changes the
    # product by at most sum |u/k| |u/(n-k)|, by telescoping and covariance.
    for n in (128, 2048, 32768, 131072):
        k = np.arange(1, n, dtype=float)
        a, b = 1.0 / k, 1.0 / (n - k)
        H = a.sum()
        close(a @ b, 2 * H / n, rtol=3e-14)
        max_end = 0.0
        for u in (-2.0, -0.35, 0.0, 0.25, 0.75, 1.0, 1.5):
            total = characteristic(u * (a + b), 2 * u * log(n))
            single = characteristic(u * a, u * log(n))
            phi = gamma(1.0 - 1j * u)
            # The omitted centered tail has variance at most 1/(n-1).
            one_bound = abs(u * (H - log(n) - np.euler_gamma)) + u * u / (2 * (n - 1))
            coupled_bound = 2 * H * u * u / n
            assert abs(single - phi) <= one_bound + 1e-12
            assert abs(total - single ** 2) <= coupled_bound + 1e-12
            assert abs(total - phi ** 2) <= 2 * one_bound + coupled_bound + 1e-12
            max_end = max(max_end, abs(total - phi ** 2))

        # Stop on entering floor(nx), hence the last included index is floor(nx)-1.
        # Compare each centered prefix with the SAME infinite G using its L2 error.
        xs = (0.18, 0.5, 0.81)
        weights, shifts, errors = [], [], []
        for x in xs:
            j = int(n * x)
            w = np.where(k < j, a + b, 0.0)
            shift = log(n) + log(x / (1.0 - x))
            bias = w.sum() - shift - np.euler_gamma
            var = np.sum(b[:j-1] ** 2) + pi**2 / 6 - np.sum(a[:j-1] ** 2)
            errors.append(sqrt(bias**2 + var))
            weights.append(w)
            shifts.append(shift)
        max_joint = 0.0
        for u in ((1.0, -1.0, 0.0), (0.0, 1.0, -1.0), (0.4, 0.5, -0.2), (1.1, -1.4, 0.9)):
            measured = characteristic(np.dot(u, weights), np.dot(u, shifts))
            target = gamma(1.0 - 1j * sum(u))
            err = abs(measured - target)
            assert err <= np.dot(np.abs(u), errors) + 1e-12
            max_joint = max(max_joint, err)
        print(f"N={n:6d}  endpoint CF error={max_end:.8f}  joint CF error={max_joint:.8f}  max L2 bound={max(errors):.8f}")


def check_inversion():
    # Seeded independent check of the inversion at finite N using the exact matrix law.
    n, size = 32, 8192
    rng = np.random.default_rng(819)
    Q = count_generator(n)
    arrivals = np.cumsum(rng.exponential(size=(size, n - 1)) / (-Q.diagonal()[1:n]), axis=1)
    # DKW bound for four comparisons, union failure probability <= 1e-9.
    tol = sqrt(log(8e9) / (2 * size))
    largest = 0.0
    for t in (-2.0, -0.5, 1.0, 3.0):
        elapsed = log(n) + t
        counts = 1 + (arrivals <= elapsed).sum(axis=1)
        empirical = np.bincount(counts, minlength=n+1).cumsum() / size
        exact = expm(elapsed * Q)[1].cumsum()
        largest = max(largest, np.max(abs(empirical - exact)))
        # The limiting fraction exceeds x iff G <= t - logit(x).
        for x in (0.2, 0.5, 0.8):
            close(exp(-exp(-(t - log(x / (1-x))))), exp(-exp(-t) * x / (1-x)))
    assert largest <= tol
    print(f"CF61-62: seeded time inversion max finite-CDF error={largest:.8f}  simultaneous DKW bound={tol:.8f}")


if __name__ == "__main__":
    check_finite()
    check_limits()
    check_inversion()
