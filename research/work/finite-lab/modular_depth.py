"""D1--D9. Finite algebra checks and numerical integral comparisons.

Run with python -B -W error modular_depth.py. No input files or output files.
The tests do not establish the infinite-algebra inclusion theorem.
"""
import math

import numpy as np
from numpy.linalg import norm
from scipy.integrate import quad


def modular_pairs():
    # Spectral pair (lambda, 1/lambda) with J interchanging complex conjugates.
    for l in np.linspace(-32, 32, 129):
        root = math.exp(l / 2)
        p = complex(math.cos(l), math.sin(0.8 * l))
        q = p + 0.01j
        a = np.array([p, root * p.conjugate()])
        b = np.array([q, q.conjugate() / root])
        diagonal = np.array([root, 1 / root])
        assert np.allclose(diagonal * a, a[::-1].conj())
        assert np.allclose(b / diagonal, b[::-1].conj())
        diff = norm(a - b)
        for v in (a, b):
            assert abs(math.tanh(l / 2)) * norm(v) <= diff + 1e-11
            for u in (0.001, 0.11, -0.2, 1.0, 5.8, 1e4):
                moved = np.exp([-1j * l * u, 1j * l * u]) * v
                assert norm(moved - v) <= 2 * math.hypot(1, u) * diff + 1e-11


def affine_and_harnack():
    def dilation(u):
        return np.diag([math.exp(math.tau * u), 1])

    def translation(x):
        return np.array([[1.0, x], [0.0, 1.0]])

    for s in (0.001, 0.5, 1.3, 6):
        for margin in (1e-35, 0.001, 0.2, 1, 7):
            x = math.expm1(math.tau * s)
            d = math.expm1(math.tau * margin)
            w = max(0, math.log(x / d)) / math.tau
            y = min(x, d)
            left = translation(x) @ dilation(s)
            right = dilation(w) @ translation(y) @ dilation(s - w)
            assert np.allclose(left, right, rtol=1e-12, atol=1e-14)
            k = 2 * math.hypot(1, s - w) + 2**0.25 + 2 * math.hypot(1, w)
            assert k <= 4 + 2**0.25 + 2 * s + 4 * w
            factor = math.sqrt(1 + y / d)
            radius = (factor - 1) / (factor + 1)
            assert math.isclose((1 + radius) / (1 - radius), factor)
            # Test on bounded analytic exp(-a sqrt(1+z/d)).
            for a in (1e-12, 0.1, 1.0):
                assert -math.expm1(-a * factor) <= -math.expm1(-a) * factor + 1e-15


def two_level():
    for s in (0.35, 1.25, 4.2):
        gap = math.pi / s
        p = 1 / (1 + math.exp(-gap))
        root = np.diag([math.sqrt(p), math.sqrt(1 - p)])
        u = np.diag([1, np.exp(1j * gap * s)])
        for angle in (0.003, 0.17, 0.78):
            c, z = math.cos(angle), math.sin(angle)
            a = np.outer([c, z], [c, z])
            effects = [a, np.eye(2) - a]
            states = [root @ a_i @ root for a_i in effects]
            assert np.allclose(sum(states), root @ root)
            e = sum(np.trace(b @ a_i) for b, a_i in zip(states, effects[::-1]))
            change = sum(norm(u.conj().T @ b @ u - b, 'nuc') for b in states) / 2
            assert math.isclose(e, 2 * (math.sqrt(p) - math.sqrt(1 - p))**2 * c*c*z*z)
            assert math.isclose(change, 4 * math.sqrt(p * (1 - p)) * abs(c * z))


def packet():
    # In u-space D_f has kernel 1/(4*pi*cosh(u/2)).
    # Compare a compact autocorrelation integral to the multiplier integral.
    xi, weights = np.polynomial.legendre.leggauss(16)
    previous = 0
    for n in (32, 128, 512):
        def kernel(t):
            arg = math.pi * t / n
            autocorr = (1 - t / n) * math.cos(arg) + math.sin(arg) / math.pi
            return autocorr / (math.tau * math.cosh(t / 2))

        z, _ = quad(kernel, 0, n, epsabs=1e-13, epsrel=1e-13)
        freq = np.arange(16 * n)[:, None] + (xi + 1) / 2
        g2 = math.pi * np.sinc((math.pi - freq) / math.tau)**2 / (math.pi + freq)**2
        other = np.sum((weights / 2) * g2 / np.cosh(math.pi * freq / n))
        assert abs(other - z) < 3e-13
        epsilon = 0.5 - 2 * z*z
        target = math.pi**4 / 2
        assert previous < n*n*epsilon < target
        previous = n*n*epsilon
        for s in (0.01, 0.4, 3.0):
            x = math.expm1(math.tau * s)
            margin = math.log1p(x * math.exp(-n)) / math.tau
            assert math.isclose(math.log(x / math.expm1(math.tau * margin)), n)
        print(f"D7 n={n}, n^2*epsilon={previous:.8f}, integral gap={abs(z-other):.2e}")
    assert target - previous < 0.6


def shifted_cone():
    for r, h in ((2.0, 0.03), (0.001, 1.0), (3.0, 2.4)):
        for u in np.linspace(0, 4 * h, 321):
            if u >= h:
                assert math.isclose(r + u, r + h + (u - h))
            else:
                assert math.isclose(r + u + (h - u), r + h)
                for source in (0, r / 2, r):
                    assert source + (h - u) <= r + h + 1e-14


if __name__ == "__main__":
    modular_pairs()
    affine_and_harnack()
    two_level()
    packet()
    shifted_cone()
    print("D: paired spectra, affine rescaling, two levels, thermal packets and cone radii passed.")
