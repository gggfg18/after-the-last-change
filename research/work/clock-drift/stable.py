"""Finite checks for V4 and V6. The endpoint results are proved in stable.md."""

from math import exp, log, log1p, sqrt

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


def integrate(rhs, a, b, initial, step=0.06, **kwargs):
    result = solve_ivp(rhs, (a, b), initial, method="DOP853", dense_output=True,
                       max_step=step, rtol=2e-12, atol=2e-14, **kwargs)
    assert result.success, result.message
    return result


def check_two_fields():
    # Coordinates here precede the shift of the common origin to the last zero.
    m0, scale, a, b, b1 = 1.6, 11, 6, 9, 10
    mass1, mass2 = 1, 0.5
    fast = (m0 + sqrt(m0**2 - 4 * mass2)) / 2
    slow = (scale - sqrt(scale**2 - 4 * mass1)) / 2
    assert 2 * sqrt(mass2) < m0 < 2 * sqrt(mass1)
    assert fast > slow and 4 * (2 * scale - m0) / (a * exp(2)) < m0**2

    def background(t, n, pulse):
        m, v = m0, 0.
        if t > 0:
            m += (2 * scale - m0) * exp(-a / t)
            v = (m - m0) * a / t**2
        if t > n:
            u = t - n
            p = exp(1 - 1 / u)
            v = v / (1 - p) + m * p / u**2 / (1 - p)**2
            m /= 1 - p
        u = (t - b1 - 0.02) / 0.5
        if 0 < u < 1:
            bump = exp(4 - 1 / (u * (1 - u)))
            m += pulse * bump
            v += 2 * pulse * bump * (1 - 2 * u) / (u * (1 - u))**2
        return m, v

    def backwards(n, pulse, end, low):
        def rhs(t, data):
            m, _ = background(t, n, pulse)
            r = data[0]
            return [m * r - mass1 - r**2, r]
        return integrate(rhs, end, low, [0, 0], step=0.018).sol

    reference = backwards(np.inf, 0, 22, b)
    assert 0 < reference(b)[0] < slow

    def zero(_, data):
        return data[0]
    zero.terminal = True

    def linear(mass):
        def rhs(t, vector):
            z, v = vector
            m, _ = background(t, np.inf, 0)
            return [v, m * v - mass * z]
        return rhs

    first = integrate(linear(mass1), b, -20, [1, reference(b)[0]], events=zero)
    origin = first.t_events[0][0]
    slope = first.y_events[0][0, 1]
    assert origin < 0 and slope > 0
    second = integrate(linear(mass2), origin, b1, [0, 1]).sol
    early = np.linspace(origin + 1e-4, b, 400)
    first_values = first.sol(early)[0] / slope
    assert np.min(first_values) > 0
    assert np.min(np.diff(second(early)[0] / first_values)) > 0
    assert second(b1)[1] / second(b1)[0] >= fast
    print("V4 last zero, slope, r(b):", origin, slope, reference(b)[0])

    # Continue the fast field with a Riccati variable and the logarithmic amplitude.
    def solve_fast(n, pulse, end):
        def rhs(t, data):
            m, _ = background(t, n, pulse)
            r = data[0]
            return [m * r - mass2 - r**2, r]
        return integrate(rhs, b1, end, [second(b1)[1] / second(b1)[0], 0], step=0.018).sol

    reference_fast = solve_fast(np.inf, 0, 20)
    def amplitudes(t, light, heavy):
        # Normalize by each common amplitude at b1.
        return np.array([heavy(t)[1] - heavy(b1)[1], light(t)[1]])

    def ratio(t, light, heavy):
        log_first, log_second = amplitudes(t, light, heavy)
        return log_second - log_first

    for n in (11.05, 11.2):
        end = n + 0.993
        def mismatch(pulse):
            return backwards(n, pulse, end, b1)(b1)[0] - reference(b1)[0]
        # The derivative is strictly negative in the one-dimensional shooting problem.
        assert mismatch(-0.001) > 0 > mismatch(0.001)
        pulse = brentq(mismatch, -0.001, 0.001, xtol=1e-14)
        tail = backwards(n, pulse, end, b1)
        assert abs(tail(b1)[0] - reference(b1)[0]) < 2e-12
        tail_fast = solve_fast(n, pulse, end)
        for t in np.linspace(b1, end, 501):
            m, v = background(t, n, pulse)
            assert m > scale and 0 < v < m**2
            assert -1e-12 < tail(t)[0] < slow and tail_fast(t)[0] > fast
        largest = 0.
        partner = b1
        for t in np.linspace(b1 + 0.001, n + 0.98, 65):
            target = ratio(t, tail_fast, tail)
            x = brentq(lambda u: ratio(u, reference_fast, reference) - target,
                       b1, 20, xtol=1e-13)
            assert x > partner
            partner = x
            gap = amplitudes(x, reference_fast, reference) - amplitudes(t, tail_fast, tail)
            largest = max(largest, abs(gap[0] - gap[1]))
        assert largest < 5e-10
        print("V4 N, pulse, largest matched log-ratio residual:", n, pulse, largest)


def check_integral():
    # M=L(1+t)(1+log(1+t))**beta. Check both sides and the beta=1 boundary.
    scale = 12
    for beta in (0., 0.5, 1., 1.5, 2.):
        def reciprocal(t):
            return 1 / (scale * (1 + t) * (1 + log1p(t))**beta)
        for end in (0.2, 4., 300., 1e4):
            exact = (log(1 + log1p(end)) if beta == 1 else
                     ((1 + log1p(end))**(1 - beta) - 1) / (1 - beta)) / scale
            numeric = quad(reciprocal, 0., end, epsabs=1e-12, epsrel=1e-12)[0]
            assert abs(numeric - exact) < 1e-11
            assert (1 + beta) / scale < 1
    print("V6 reciprocal integrals passed, including the logarithmic boundary")


def check_cut(n):
    # beta=2. Work with U=G/G', Z=z/G', W=z'/G' to avoid large amplitudes.
    scale = 12
    masses = np.array([0.5, 1.25, 2.])
    assert max(masses) / scale < 0.25

    def v(t):
        return 1 / (scale * (1 + t) * (1 + log1p(t))**2)

    def speed(t):
        return v(t) * (1 + 2 / (1 + log1p(t))) / (1 + t)

    def rhs(data, m):
        u, z, w = data[0], data[1:4], data[4:7]
        return np.r_[1 - m * u, w - m * z, -masses * z, m]

    start = integrate(lambda t, data: rhs(data, 1 / v(t)), 0, n,
                      np.r_[np.zeros(4), np.ones(3), 0]).y[:, -1].copy()
    start[-1] = 0.  # log G' relative to the common value at N
    vn = v(n)

    # x=(t-N)/v(N), u(x)=v_f(t)/v(N). Interpolate the derivatives smoothly.
    def speed_cut(x):
        s = (x - 0.025) / 0.2
        if s <= 0:
            weight = 0.
        elif s >= 1:
            weight = 1.
        else:
            weight = exp(-1 / s) / (exp(-1 / s) + exp(-1 / (1 - s)))
        return (1 - weight) * speed(n + vn * x) + weight / 2

    join = integrate(lambda x, _: [-speed_cut(x)], 0, 0.25, [1], step=0.001).sol
    end = 0.25 + 2 * join(0.25)[0]
    assert 1.75 <= end <= 2.25
    assert all(0 <= speed_cut(x) <= 1 for x in np.linspace(0, 0.25, 101))

    def vc(x):
        return vn * (join(x)[0] if x < 0.25 else (end - x) / 2)

    cut = integrate(lambda x, data: vn * rhs(data, 1 / vc(x)), 0, end - 1e-4,
                    start, step=0.008).sol
    full = integrate(lambda x, data: vn * rhs(data, 1 / v(n + x * vn)), 0, 30.,
                     start, step=0.08).sol

    def log_g(out):
        return out[-1] + log(out[0])

    tail_integral = 1 / (scale * (1 + log1p(n)))
    bound = 2 * max(masses) * (vn / scale + max(tail_integral, 2.25 * vn**2))
    gap = 0.
    last = 0.
    for x in np.linspace(0.01, end - 0.001, 80):
        out = cut(x)
        target = log_g(out)
        y = brentq(lambda r: log_g(full(r)) - target, 0, 30.)
        assert y > last
        last = y
        val1, val2 = full(y)[1:4] / full(y)[0], out[1:4] / out[0]
        assert min(val1) > 0.5 and min(val2) > 0.5
        gap = max(gap, np.max(np.abs(val1 / val2 - 1)))
    assert 0 < gap < bound
    print("V6 N, matched tail gap, analytic upper bound:", n, gap, bound)
    return bound


if __name__ == "__main__":
    check_two_fields()
    check_integral()
    limits = [check_cut(n) for n in (0.5, 2., 5.)]
    assert limits[0] > limits[1] > limits[2]
