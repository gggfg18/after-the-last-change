"""Finite numerical checks for photons.md. Run with python -B -W error photons.py.

Dimensionless units hbar = k_B = 1. No network, randomness or file writes.
The truncations here check constants, not convergence of infinite series.
"""
from math import ceil, exp, log, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.stats import binom, nbinom, norm


def check_counting():
    """(4)-(5): evaluate both representations of the miss probability."""
    rows = 0
    largest_ratio = 0.0
    for gain in (1.0, 1.25, 3.0, 10.0):
        for eta in (0.2, 0.7, 1.0):
            for lam in (1.0, 1.1, 2.0, 4.0, 9.0):
                M = ceil(12 * lam * gain / eta)
                m = ceil(lam * gain)
                r = 1 / gain
                # X >= m implies Y >= X >= m, so only X=0,...,m-1 matter.
                x = np.arange(m)
                weight = binom.pmf(x, M, eta / gain)
                miss = weight @ binom.sf(x, m, r)
                # Y = X + failures before X+1 successes.
                miss2 = weight @ nbinom.cdf(m - 1 - x, x + 1, r)
                np.testing.assert_allclose(miss, miss2, rtol=2e-12, atol=1e-250)
                false = (1 - r) ** m
                assert false <= exp(-lam) * (1 + 1e-12)
                assert miss <= exp(-1.5 * lam) + exp(-(6 * log(2) - 2) * lam)
                assert M * eta / gain <= 12 * lam + 1 + 1e-12
                largest_ratio = max(largest_ratio, false * exp(lam), miss * exp(lam) / 2)
                rows += 1
    # Pick an actual sequence of usable modes from e_j = 2^-j.
    cumulative = 0.0
    eps = 0.03
    j = 0
    eta, gain = 0.6, 1.8
    nmax = 100
    mistakes = 0.0
    for n in range(1, nmax + 1):
        lam = log(2 * n * (n + 1) / eps)
        j += 1
        while (12 * lam + 1) * 2.0 ** (-j) * gain / eta > 2.0 ** (-n):
            j += 1
        cumulative += ceil(12 * lam * gain / eta) * 2.0 ** (-j)
        mistakes += 2 * exp(-lam)
    assert cumulative < 1
    np.testing.assert_allclose(mistakes, eps * nmax / (nmax + 1), rtol=1e-13)
    print(f"A  count laws: {rows} cases, max error/bound={largest_ratio:.6g}")
    print(f"A  prefix={nmax}, last mode={j}, hard energy/budget={cumulative:.9f}, "
          f"union bound={mistakes:.9f}")


def check_thermal():
    """(6): use expm1 and negative exponentials over the low-frequency range."""
    x = np.logspace(-12, 2, 300)
    occupation = np.exp(-x) / (-np.expm1(-x))
    for eta in (0.001, 0.3, 0.9, 1.0):
        cost = x * (1 + (1 - eta) * occupation) / eta
        lo = np.maximum(x, 1 - eta) / eta
        hi = (x + (1 - eta)) / eta
        assert np.all(lo <= cost * (1 + 1e-13))
        assert np.all(cost <= hi * (1 + 1e-13))
    print(f"A  thermal bounds: {4 * x.size} evaluations, all passed")


def relative_weight(t, a, b, temp):
    """(9) in an overflow-safe form, including the vacuum limit."""
    if temp == 0:
        return 2 * pi * (t - a) * (b - t) / (b - a)
    w = 2 * pi * temp
    return (-np.expm1(-w * (t - a)) * -np.expm1(-w * (b - t))
            / (-np.expm1(-w * (b - a)) * temp))


def g_transform_sq(z):
    # |integral_0^1 sin(2 pi u) exp(i z u) du|^2.
    # The two shifted sinc terms have equal phase factors, even at z = 2*pi.
    v = z / (2 * pi)
    return 0.25 * (np.sinc(v + 1) - np.sinc(v - 1)) ** 2


def thermal_variance(temp, periods=160):
    """(8) for unit duration. Return truncated integral and explicit tail bound."""
    def integrand(z):
        spectrum = z if temp == 0 else z / np.tanh(z / (2 * temp))
        return spectrum * g_transform_sq(z) / (2 * pi)

    edges = 2 * pi * np.arange(periods + 1)
    partial = sum(quad(integrand, lo, hi, epsabs=1e-12, epsrel=1e-12)[0]
                  for lo, hi in zip(edges[:-1], edges[1:]))
    # For z >= z0, |g_hat|^2 <= 16*pi^2 / ((1-(2*pi/z0)^2)^2 * z^4).
    # Also z*coth(z/(2*T)) <= z+2*T.
    z0 = edges[-1]
    tail = (8 * pi / (1 - (2 * pi / z0) ** 2) ** 2
            * (0.5 / z0**2 + 2 * temp / (3 * z0**3)))
    return partial, tail


def check_current():
    """(7)-(12): sign readout, relative entropy and variance in a window L=1."""
    deriv = lambda u: -2 * pi * np.sin(2 * pi * u)
    signal = quad(lambda u: (np.cos(2*pi*u) - 1) * 2*pi*np.cos(2*pi*u), 0, 1)[0]
    energy = quad(lambda u: 0.5 * deriv(u)**2, 0, 1)[0]
    np.testing.assert_allclose([signal, energy], [pi, pi**2], rtol=1e-13)
    print("B  L=1, hbar=k_B=1, target error p=0.01")
    print("   T           V(partial)     tail <=       lower E      trial E <=    upper E")
    for temp in (0, 0.01, 0.5, 1, 10, 100):
        variance, tail = thermal_variance(temp)
        assert variance + tail <= (pi + temp) / 2
        ceiling = 2 * pi if temp == 0 else min(2 * pi, 1 / temp)
        for a in (0.0, -1.0, -50.0):
            ts = np.linspace(0, 1, 201)
            w = relative_weight(ts, a, 1, temp)
            assert np.all(w >= 0)
            assert np.all(w <= 2 * pi * (1 - ts) + 1e-12)
            assert np.max(w) <= ceiling + 1e-12
            # Relative entropy of the two opposite unit-amplitude displacements.
            rel = quad(lambda u: relative_weight(u, a, 1, temp) * 2 * deriv(u)**2,
                       0, 1, epsabs=1e-11, epsrel=1e-11)[0]
            assert rel <= 4 * ceiling * energy + 1e-11
            # Even the full real-valued Gaussian readout cannot exceed the
            # relative entropy on the interval; the truncated variance is smaller.
            assert 2 * signal**2 / variance <= rel + 1e-10
            for p in (0.2, 1e-2, 1e-6):
                z = norm.isf(p)
                amp = z * sqrt(variance + tail) / signal
                trial = energy * amp**2
                lower = (1 - 2*p) * log((1 - p) / p) / (4 * ceiling)
                upper = 0.5 * z**2 * (pi + temp)
                assert lower <= trial <= upper <= log(1 / p) * (pi + temp)
                assert norm.sf(amp * signal / sqrt(variance + tail)) <= p + 1e-14
                if a == 0 and p == 0.01:
                    print(f"{temp:6g}   {variance:16.9f}   {tail:10.3g}   "
                          f"{lower:12.6g}   {trial:12.6g}   {upper:12.6g}")


def check_deadlines():
    """(15)-(16) finite analogue. Include plateaux spanning several blocks."""
    k = np.arange(36)
    deadlines = [
        4.0**k * (k + 1.0)**2.5,
        4.0**(4 * (k // 4)) * (1.0 + k // 4)**3,
        2.0**(k // 5),
    ]
    for d in deadlines:
        D = 2.0**k * np.minimum.accumulate((d / 2.0**k)[::-1])[::-1]
        assert np.all(D[1:] >= 2 * D[:-1])
        assert np.all(np.cumsum(D / 2) <= d * (1 + 1e-13))
        for weight in (np.ones_like(k), k + 1.0):
            target = np.sum(weight * 4.0**k / d)
            scheme = np.sum(weight * 4.0**k / D)
            assert target <= scheme <= 2 * target * (1 + 1e-13)
    print(f"C  finite deadlines: {len(deadlines)} schedules x {len(k)} blocks, all passed")


def check_cooling_deadlines():
    """(17), in units t_*=1. Test both sudden jumps and long plateaux."""
    k = np.arange(32)
    d = 2.0 ** (12 * (k // 4)) * (1.0 + k // 4)**2
    power = (0.125, 0.5, 1.0, 3.0)
    for s in power:
        gamma = 1 / (1 + s)
        nu = 1 - 2**(-gamma)
        scale = 2.0**(gamma * k)
        D = scale * np.minimum.accumulate((d / scale)[::-1])[::-1]
        end = np.cumsum(nu * D)
        first = np.r_[0.0, end[:-1]] + nu * D * (1 + 2.0**(-k)) / 2
        assert np.all(end <= d * (1 + 1e-13))
        assert np.all(first >= nu * D / 2)
        assert np.all(first <= end * (1 + 1e-13))
        assert np.all((1 + first)**(-s) <= (2 / nu)**s * (1 + D)**(-s))
        for w in (np.ones_like(k), k + 1.0):
            vacuum = np.sum(w * 4.0**k / D)
            thermal = np.sum(w * 2.0**k * (1 + D)**(-s))
            assert vacuum <= np.sum(w * 4.0**k / d) / (1 - 2**(gamma - 2))
            assert thermal <= np.sum(w * 2.0**k * (1 + d)**(-s)) / (1 - 2**(s*gamma - 1))
        # Forward time change from t=0, including a long window with huge
        # derivative ratio. Test the two simultaneous bounds on the weight.
        def y(t):
            if s == 1:
                return np.log1p(t)
            return np.expm1((1 - s) * np.log1p(t)) / (1 - s)

        b = 100.0
        for t in np.linspace(0, b, 51):
            factor = relative_weight(y(t), 0, y(b), 1.0) * (1 + t)**s
            assert factor <= min((1 + b)**s, 2 * pi * (b - t)) + 1e-8
    print(f"C  cooling: {len(power)} exponents x {len(k)} blocks, all passed")


if __name__ == "__main__":
    check_counting()
    check_thermal()
    check_current()
    check_deadlines()
    check_cooling_deadlines()
    print("All finite numerical checks passed.")

