"""Numerical cross-checks for optimal.md. The infinite-time claims are analytic."""

from fractions import Fraction as F
from math import atan, comb, cos, exp, log, log1p, pi, sin, sqrt

import numpy as np
from scipy.integrate import quad


def early_integral():
    for r in (0., 1e-6, 0.2, 1., pi, 4., 2 * pi, 17., 99.):
        integrated = quad(lambda s: 2 * (sin(0.5 * r * s) / s)**2,
                          0., 1., epsabs=1e-12, epsrel=1e-12)[0]
        assert integrated + 1e-15 >= 1 - cos(r)
    # Direct integration for a finite spectral measure, compared with a sum
    # over the two independent energies used in J1.
    energy = np.array([0., 0.3, 1.7, 5., 9.])
    weights = np.array([.12, .25, .21, .34, .08])
    for t0 in (0.2, 1., 3.):
        def integrand(t):
            centered = weights @ np.expm1(-1j * t * energy)
            return -(2 * centered.real + abs(centered)**2) / t**2
        integral = quad(integrand, 0., t0)[0]
        pairs = sum(p * q * (1 - cos((x - y) * t0)) / t0
                    for x, p in zip(energy, weights) for y, q in zip(energy, weights))
        assert integral >= pairs
        assert abs(pairs - (1 - abs(weights @ np.exp(-1j * t0 * energy))**2) / t0) < 1e-12
    print("J1: real-variable and finite spectral checks passed")


def quadratic_check():
    # A skewed finite spectrum ensures genuinely complex centered overlaps.
    # This tests finite experiments only. Discrete spectra eventually recur.
    n, p = 12, 0.32
    energy = np.repeat(0.8 * np.arange(n + 1), 2) + np.tile([0., pi], n + 1)
    weights = np.repeat([comb(n, k) * p**k * (1 - p)**(n - k) / 2
                         for k in range(n + 1)], 2)
    psi = np.sqrt(weights)
    e = weights @ energy
    sigma = sqrt(weights @ (energy - e)**2)

    def packet(t):
        return psi * np.exp(-1j * energy * t)

    def v(state):
        component = psi[:, None] * (psi @ state)[None, :]
        return state + component[:, ::-1] - component

    def evolve(state, wait):
        return v(np.exp(-1j * wait * energy[:, None]) * v(state))

    def overlap(t):
        phases = np.exp(-1j * (energy - e) * t)
        return weights @ phases, (-1j * (energy - e) * weights) @ phases

    def b(t):
        f, df = overlap(t)
        return 2 * sigma * abs(f) + 2 * abs(df)

    def c(t):
        f, df = overlap(t)
        return 4 * abs(f * df)

    def projection(theta):
        axis = np.array([cos(theta), sin(theta)])
        return np.outer(axis, axis)

    ground = np.array([1., 0.])
    excited = ground[::-1]
    initial = np.outer(psi, excited)
    assert np.linalg.norm(evolve(initial, 1.)[:, 1]) < 1e-12
    assert abs(np.vdot(v(initial), energy[:, None] * v(initial)) - e) < 1e-12

    dummy = np.eye(2)
    for time in (0., 1., 1.7, 2.6, 3.8):
        f, df = overlap(time)
        image = np.outer(packet(time), ground)
        # Check operator norms on both input basis states at once.
        cols = []
        for axis in dummy:
            state = np.outer(packet(time), axis)
            cols.append(v(energy[:, None] * v(state)) - energy[:, None] * state)
        cols = np.stack(cols, axis=-1)
        projected = np.einsum("i,ijk->jk", packet(time).conj(), cols)
        assert np.linalg.norm(cols.reshape(-1, 2), 2) <= b(time) + 1e-12
        assert np.linalg.norm(projected, 2) <= c(time) + 1e-12
        assert abs(np.linalg.norm(v(image) - image) - sqrt(2) * abs(f)) < 1e-12
        assert np.allclose(projected, 2 * (1j * f.conjugate() * df).real * (dummy[::-1] - dummy))

    def tree(start, delay):
        # Each path has four projective instruments. Its later waiting times
        # depend on previous labels. Keep the entire history in orthogonal slots.
        paths = []

        def branch(time, state, spin, tag, level):
            if level == 4:
                paths.append((time, state, spin))
                return
            wait = delay * (0.4 + (tag % 7) / 8)
            free = evolve(state, wait)
            theta = 0.31 * tag + 0.26 * level
            for label in (0, 1):
                op = projection(theta + label * pi / 2)
                branch(time + wait, free @ op.T, op @ spin, 2 * tag + label, level + 1)

        branch(start, evolve(initial, start), ground, 1, 0)
        end = max(t for t, _, _ in paths)
        actual = np.array([evolve(out, end - t) for t, out, _ in paths])
        ref = np.array([np.outer(packet(end), spin) for _, _, spin in paths])
        err = actual - ref
        radial = np.einsum("i,kij->kj", packet(end).conj(), err)
        probs = np.sum(abs(actual)**2, axis=(1, 2))
        ideal = np.sum(abs(ref)**2, axis=(1, 2))
        assert abs(sum(probs) - 1) < 1e-12 and abs(sum(ideal) - 1) < 1e-12
        return end, probs, ideal, np.linalg.norm(err), np.linalg.norm(radial)

    print("J2 start, duration, actual record TV, quadratic upper bound")
    for start in (1., 1.7, 2.3, 2.7, 3., 3.3):
        end, actual, ref, err, radial = tree(start, 0.09)
        _, zero, ref_zero, _, _ = tree(start, 0.)
        assert np.allclose(ref_zero, ref)
        points = [s for s in (1., 3., 5.) if start < s < end]
        f = abs(overlap(start)[0])
        a = sqrt(2) * f + quad(b, start, end, points=points)[0]
        correction = quad(c, start, end, points=points)[0]
        upper = a**2 + sqrt(2) * f**2 + correction
        tv = np.sum(abs(actual - zero)) / 2
        assert err <= a + 1e-11
        assert radial <= sqrt(2) * f**2 + correction + (a**2 - 2 * f**2) / 2 + 1e-11
        assert np.sum(abs(zero - ref)) / 2 <= f**2 + 1e-11
        assert np.sum(abs(actual - ref)) / 2 <= radial + err**2 / 2 + 1e-11
        assert tv <= upper + 1e-11
        print(start, end - start, tv, upper)


def spectrum_check():
    # Test the closed form against quadrature for the one-coordinate law.
    nodes, weights = np.polynomial.legendre.leggauss(160)
    for m in (3, 5, 10, 25):
        beta, ell, c = m**(-1 / 3), 3 * log(m), m**-3
        points = ell * (nodes + 1) / 2
        law = weights * ell / 2 * np.exp(-points) / (1 - c)
        first = law @ points
        assert abs(first - (1 - ell * c / (1 - c))) < 2e-13
        mean = pi / 2 + m * beta * first
        assert abs(law.sum() - 1) < 2e-13
        assert pi**2 / 4 + m * beta**2 * (law @ points**2 - first**2) < (4 * m * beta)**2
        for t in (0., 0.17, 1., 1.4, 3., 5.3):
            z = np.exp(-1j * beta * t * points)
            raw, slope = law @ z, law @ (-1j * beta * points * z)
            b = pi / 2
            shifted = np.exp(1j * (mean - b) * t)
            value = shifted * cos(b * t) * raw**m
            derivative = shifted * ((1j * (mean - b) * cos(b * t) - b * sin(b * t)) * raw**m
                                    + cos(b * t) * m * raw**(m - 1) * slope)
            factor = (1 - c * np.exp(-1j * beta * ell * t)) / (1 - c)
            exact = shifted * cos(b * t) * (factor / (1 + 1j * beta * t))**m
            envelope = (1 + beta**2 * t**2)**(-m / 2)
            assert abs(value - exact) < 2e-12
            assert abs(value) <= 2 * envelope
            assert abs(derivative) <= 8 * m * beta * envelope
            if t == 1.:
                assert abs(value) < 1e-13
    # Conservative inequalities for all m>=3, using pi<22/7 and sqrt(2)<3/2.
    assert 16 * F(22, 7) + 1 <= 52
    assert 52**2 + F(6, 9) + F(32, 3) * F(22, 7) < 4096
    assert exp(2 * 3 / (3**3 - 1)) < 2
    print("J3-J4: truncated law and constants passed")


def ratios():
    print("J5 m, w(1), E/I, pi E/I")
    previous = float("inf")
    for m in (10**6, 10**9, 10**12, 10**15, 10**18):
        beta = m**(-1 / 3)
        first = (m - 2) * log1p(beta**2) - log(4096 * m**2)
        energy = pi / 2 + m * beta * (1 - 3 * log(m) / (m**3 - 1))
        integral = first + 2 * (m - 2) * beta * (pi / 2 - atan(beta))
        # Independent quadrature after substituting beta*t=tan(theta).
        def integrand(theta):
            s = sin(theta)
            return (-log1p(-s**2) if theta < pi / 4 else -2 * log(cos(theta))) / s**2
        base = quad(integrand, atan(beta), pi / 2, epsabs=1e-10, epsrel=1e-10)[0]
        direct = (m - 2) * beta * base - log(4096 * m**2)
        assert abs(direct / integral - 1) < 2e-9
        assert first >= 1 and pi * energy >= integral + 1 - exp(-first)
        assert 1 < pi * energy / integral < previous
        previous = pi * energy / integral
        print(m, first, energy / integral, previous)
    assert previous - 1 < 1e-6


if __name__ == "__main__":
    early_integral()
    quadratic_check()
    spectrum_check()
    ratios()
