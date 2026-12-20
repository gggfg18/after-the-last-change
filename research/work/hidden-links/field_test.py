"""Finite checks on the two marked conformal fields, with unit S^3 radius.

Run: python -B -W error work/hidden-links/field_test.py
Uses NumPy and SciPy. No network, input data, or file output.

The norm bound is checked separately from all spectral truncations. A finite
harmonic sum does NOT have the exact zero set of the smooth limiting kernel.
Reported kernel errors are divided by amplitude a, so a tiny a alone cannot
make a failed reconstruction pass. The energy compensator in n=1 is computed
for the truncated spectrum. No numerical zero is used to prove locality.
"""
from fractions import Fraction
from math import cos, exp, factorial, fsum, pi, sin, sqrt

import numpy as np
from scipy.fft import dst
from scipy.integrate import quad
from scipy.special import roots_legendre


ALPHA = pi / 2
AMP = 2.0 ** -24
N = 512
FREQ = np.arange(1, N + 1, dtype=float)
VOLUME = 2 * pi ** 2


def linear(*terms):
    result = {}
    for scale, shift, poly in terms:
        for k, v in poly.items():
            result[k + shift] = result.get(k + shift, 0) + scale * v
    return {k: v for k, v in result.items() if v}


def minus_derivative(poly):
    return {-1 + k: -k * v for k, v in poly.items() if k}


def even_next(p):
    # Even derivatives are sin(t) exp(-y) P(y), odd ones exp(-y) Q(y).
    # y=-sec(t), y'=-y^2 sin(t). The common AMP factor is omitted.
    r = linear((1, 0, p), (1, 0, minus_derivative(p)))
    q = linear((-1, -1, p), (1, 2, r), (-1, 0, r))
    return linear((1, 2, q), (1, 2, minus_derivative(q)))


def bound():
    p2 = even_next({0: 1})
    p4 = even_next(p2)
    assert p2 == {0: -1, 1: -1, 2: -1, 3: -2, 4: 1}
    assert p4 == dict(enumerate((1, 1, 1, 6, -21, -10, 34, -12, 1)))
    # Rational lower bound for e, then the separate maxima of y^k exp(-y)
    # for y>=1. Parseval and Cauchy-Schwarz give AMP*pi^3*bound/sqrt(3).
    elow = sum(Fraction(1, factorial(j)) for j in range(8))
    pmax = sum(abs(v) * max(1, k) ** k / elow ** max(1, k) for k, v in p4.items())
    assert pmax < 19000
    coarse = Fraction(22, 7) ** 3 * 19000 / (Fraction(17, 10) * 2 ** 24)
    assert coarse < Fraction(1, 32)
    assert Fraction(1, 32) + Fraction(26, 1024) < Fraction(1, 16)
    print("P4 rational upper bound %.3f; analytic sum bound %.7f < 1/32"
          % (float(pmax), pi ** 3 * 19000 * AMP / sqrt(3)))


def h0(t):
    # Unscaled shape. Avoid division by zero on the support boundary.
    c = np.cos(t)
    y = np.divide(-1., c, out=np.zeros_like(c), where=c < 0.)
    return np.where(c < 0., np.exp(-y), 0.)


def g0(t):
    return np.sin(t) * h0(t)


def gp0(t):
    c = cos(t)
    if c >= 0.:
        return 0.
    y = -1. / c
    return exp(-y) * (-1. / y + y * y - 1.)


def momentum_shape(t):
    c = cos(t)
    if c >= 0.:
        return 0.
    y = -1. / c
    # (1-Delta) h0 = -g0'' / sin(t), with limits at the poles.
    return exp(-y) * (1 + y + y ** 2 + 2 * y ** 3 - y ** 4)


def propagated(t, u):
    if t == 0.:
        return gp0(u)
    if t == pi:
        return -gp0(pi + u)
    return (g0(t + u) + g0(t - u)) / (2 * sin(t))


def harmonic(t):
    if t == 0.:
        return FREQ
    if t == pi:
        return FREQ * (-1.) ** (FREQ - 1.)
    return np.sin(FREQ * t) / sin(t)


def coefficients(grid):
    ts = np.arange(1, grid) * pi / grid
    # scipy DST-I (unnormalized) returns twice the sine sum.
    return (2 * pi ** 2 / grid) * dst(g0(ts), type=1)[:N]


def spectral_data():
    d = coefficients(8192)
    dst_err = max(abs(d - coefficients(4096)))
    assert dst_err < 3e-14
    quad_err = 0.
    for n in (1, 2, 3, 8, 15, 32, 63, 97, 128, 191, 254, 313, 497):
        val, _ = quad(lambda t: sin(t) * exp(1. / cos(t)) if cos(t) < 0. else 0.,
                      ALPHA, pi, weight='sin', wvar=n, epsabs=1.e-14, limit=200)
        quad_err = max(quad_err, abs(d[n - 1] - 4 * pi * val))
    assert quad_err < 2.e-12
    c = AMP * d
    cost = fsum(FREQ ** 3 * abs(c))
    slack = np.exp2(-FREQ) / 1024
    tail = fsum(FREQ ** 3 * slack)
    assert 5.30e-5 < cost < 5.33e-5 and abs(tail - 26 / 1024) < 1.e-15
    slack[0] += .25 - cost - tail
    b = abs(c) + slack
    # Diagonalize BEFORE adding the tiny positive slack. Computing b-|c|
    # directly would round it down to zero in high-frequency modes.
    plus = (abs(c) + c) + slack
    minus = (abs(c) - c) + slack
    assert np.all(plus > 0.) and np.all(minus > 0.)
    assert b[0] > 3/16 and fsum(FREQ[1:] ** 3 * b[1:]) < 1/16
    assert max(abs((plus + minus)/2 - b)) < 1.e-16
    assert max(abs((plus - minus)/2 - c)) < 1.e-16
    energy = fsum(FREQ ** 3 * (plus + minus))
    assert abs(energy - .5) < 1.e-14 and abs(fsum(FREQ ** 3 * b) - .25) < 1.e-14
    vacuum_weight = exp(-fsum(FREQ ** 2 * (np.log1p(plus) + np.log1p(minus))))
    assert exp(-energy) <= vacuum_weight <= 1.
    print("DST grid discrepancy %.3g; selected independent quadratures %.3g" % (dst_err, quad_err))
    print("sum n^3 |c| %.10g; b1 %.10g; total excitation %.12g; vacuum weight %.8g"
          % (cost, b[0], energy, vacuum_weight))
    return d, b, plus, minus


def kernels(d, b):
    rng = np.random.default_rng(43987)
    worst = np.zeros(4)
    bit_error = 0.
    bits = 0
    for t in np.r_[np.linspace(0., pi, 97), rng.uniform(0., pi, 132)]:
        ht = harmonic(t)
        coeff = d * ht / VOLUME
        u = rng.uniform(-4 * pi, 4 * pi)
        worst = np.maximum(worst, [
            abs(sum(coeff) - h0(t)),
            abs(coeff @ (FREQ ** 2) - momentum_shape(t)),
            abs(coeff @ np.cos(FREQ * u) - propagated(t, u)),
            abs(coeff @ np.cos(FREQ * (u+2*pi)) - propagated(t, u)),
        ])
        if t < .15:
            continue  # The full diagonal K is singular at coincidence.
        k = 1./(8*pi**2*(1.-cos(t))) + (b @ ht)/VOLUME
        a = AMP * h0(t)
        assert k > 1./(8*VOLUME) and k > a
        left, right = (np.linalg.qr(rng.normal(size=(2, 2)))[0] for _ in range(2))
        left[:, 0] *= rng.choice((-1., 1.))
        scale = rng.uniform(.25, 2.)
        K = scale * left @ np.array([[k, a], [a, k]]) @ right.T
        singular = np.linalg.svd(K, compute_uv=False)
        gap = (singular[0]**2 - singular[1]**2)/scale**2
        bit_error = max(bit_error, abs(gap - 4*abs(k*a)))
        # Only classify points with a margin. No claim that a fixed
        # precision test can distinguish all t just above ALPHA.
        if t <= ALPHA or t >= ALPHA + .20:
            assert (gap > 1.e-12) == (t > ALPHA)
            bits += 1
    assert np.all(worst < [2.e-10, 3.e-7, 2.e-10, 2.e-10]), worst
    assert bit_error < 1.e-13
    print("errors / a: field %.3g, momentum %.3g, propagation %.3g, periodicity %.3g"
          % tuple(worst))
    print("independent O(2) frames: %d classifications away from threshold, max gap error %.3g"
          % (bits, bit_error))


def weyl_check(b, plus, minus):
    rng = np.random.default_rng(3891)
    err = 0.
    for n in (1, 2, 17, 36, 160, N):
        i = n-1
        matrix = np.array([[.5+b[i], .5*(plus[i]-minus[i])],
                           [.5*(plus[i]-minus[i]), .5+b[i]]])
        for _ in range(9):
            f = sqrt(n) * rng.normal(size=2)
            g = rng.normal(size=2)/sqrt(n)
            var = f @ matrix @ f/n + n*(g @ matrix @ g)
            wf = exp(-var/2.)
            modes = np.array([[1., 1.], [1., -1.]])/sqrt(2.)
            # Trace against geometric number weights in the +/- modes.
            # <j|W|j> = e^{-x/2} L_j(x), x=(f^2/n+n*g^2)/2.
            ans = 1.
            for nu, u, v in zip((plus[i], minus[i]), modes@f, modes@g):
                x = .5*(u*u/n+n*v*v)
                q = nu/(1+nu)
                old, cur = 0., 1.
                total = 0.
                p = 1.-q
                for j in range(48):
                    total += p * cur
                    old, cur = cur, ((2*j+1-x)*cur - j*old)/(j+1)
                    p *= q
                ans *= exp(-x/2.)*total
            err = max(err, abs(wf-ans))
    assert err < 1.e-13
    print("54 Weyl characteristic functions, Gaussian vs number trace %.3g" % err)


def smear(d, b, t, u, width):
    # Two normalized, smooth radial caps and a smooth temporal pulse.
    # An isotropic cap acts on shell n by its sine transform divided by n.
    # The temporal Fourier transform is real since the pulse is even.
    x, w = roots_legendre(176)
    pulse = w * np.exp(-1./(1.-x*x))
    freq = np.outer(FREQ, width*x)
    time = np.cos(freq) @ pulse / sum(pulse)
    s = np.sin(width*x)
    cap = (np.sin(freq) @ (s*pulse)) / (FREQ*sum(pulse*s**2))
    w2 = (cap*time)**2
    self_var = fsum((.5+b)*FREQ*w2)/VOLUME
    cross = (d*harmonic(t)*np.cos(FREQ*u)) @ w2 / VOLUME
    # Scale both smears to variance one. With two species, W1/W0-1 is
    # exp(-a*cross/self_var)-1. expm1 avoids catastrophic cancellation.
    change = np.expm1(-AMP*cross/self_var)
    return cross, change


def tube_check(d, b):
    rng = np.random.default_rng(1394)
    worst = 0.
    cells = 0
    for R, T in [(ALPHA/2, 0.), (.04, ALPHA-.08), (.35, ALPHA-.70), (.1, .2)]:
        assert 2*R + T <= ALPHA
        for t, u in [(2*R, T), (0., T), (R, 0.)] + [
                (rng.uniform(0., 2*R), rng.uniform(-T, T)) for _ in range(90)]:
            scaled = (d*harmonic(t)) @ np.cos(FREQ*u)/VOLUME
            worst = max(worst, abs(scaled))
            cells += 1
    assert worst < 1.e-10
    print("2R+T <= alpha: %d samples, max residual / a %.3g" % (cells, worst))
    # Exact positive witnesses from the analytic formula, then smooth
    # smearings in the same tubes. chosen widths keep every t+u above
    # alpha and below pi; every |t-u| is below alpha.
    for R, T, t, u in [(.65, .95, 1.2, .86), (.35, 1.55, .60, 1.42),
                       (1.4, .45, 1.40, .38)]:
        width = .025
        assert 2*R+T > ALPHA and t + 2*width < 2*R and u + 2*width < T
        assert ALPHA < t+u-4*width and t+u+4*width < pi
        assert abs(t-u)+4*width < ALPHA
        point = propagated(t, u)
        cross, delta = smear(d, b, t, u, width)
        assert point > 0. and cross > 0. and delta < 0.
        print("R=%.2f T=%.2f: point / a %.6g, smeared / a %.6g, Weyl ratio minus 1 %.5g"
              % (R, T, point, cross, delta))
    assert h0(2.1) > .1  # Equal-time witness, R>1.05.


if __name__ == "__main__":
    bound()
    d, b, plus, minus = spectral_data()
    kernels(d, b)
    weyl_check(b, plus, minus)
    tube_check(d, b)
