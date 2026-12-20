"""Numerical cross-checks for positive-volume.md, D2–D3, D7 and D11.

Use Python with NumPy and SciPy. These finite checks do not establish the theorems.
"""
from math import pi, sin, cos, tanh
import numpy as np
from scipy.integrate import quad
from scipy.special import loggamma, roots_legendre


def check_parseval():
    # In L²(dx), g=J_nu(exp x) has norm squared 1/(2 nu).
    # Compare this with the sum of the positive continuum and negative
    # eigenvector weights for a DIFFERENT self-adjoint boundary theta.
    terms = 1_000_000
    residuals = []
    for theta in (0.0, pi / 8, pi / 2):
        mu0 = 2 * theta / pi if theta else 2.0
        mu = mu0 + 2 * np.arange(terms, dtype=float)
        for nu in (0.3, 1.3, 4.5, 11.5):
            def continuous_weight(k):
                t = tanh(pi * k / 2)
                n2 = k / (t * cos(theta)**2 + sin(theta)**2 / t)
                return n2 / (k * k + nu * nu)**2

            # The same Wronskian as in D7 gives the negative-mode overlap
            # up to the normalization sqrt(2*mu) for each basis vector.
            weight = 4 * sin(pi * nu / 2 - theta)**2 / pi**2
            continuous, estimate = quad(continuous_weight, 0, np.inf,
                                        epsabs=2e-14, epsrel=1e-13)
            discrete = np.sum(2 * mu / (mu**2 - nu**2)**2)
            # For n>=terms, mu_n >= 2n > 2nu. Each omitted term
            # before the weight is <= 4/(9n³). Integrate this majorant.
            tail = weight * 2 / (9 * (terms - 1)**2)
            actual = weight * (continuous + discrete)
            error = abs(actual - 1 / (2 * nu))
            assert estimate < 1e-11 and tail < 1e-12
            assert error < 1e-11, (theta, nu, actual, error)
            residuals.append(error)
    print(f"D2/D3/D7 Parseval, {len(residuals)} pairs, {terms} negative terms, "
          f"max absolute residual {max(residuals):.2e}")


def outgoing_phase(theta, k):
    # Use the independently normalized small-z coefficients from D3.
    q = pi * k / 2
    c = np.cos(theta) / np.cosh(q) - 1j * np.sin(theta) / np.sinh(q)
    n = np.sqrt(k / (np.tanh(q) * np.cos(theta)**2
                     + np.sin(theta)**2 / np.tanh(q)))
    b = np.sqrt(2 * pi) * n * c * np.exp(
        -1j * k * np.log(2.0) - loggamma(1 + 1j * k)) / 2
    assert np.max(np.abs(np.abs(b) - 1)) < 1e-12
    return b**2


def spectral_windows(theta):
    # Integrate in k, not in the target uniform phase. The Jacobian
    # compensates for the two bands shifting towards zero as theta shrinks.
    nodes, weights = roots_legendre(96)
    half = pi / 16
    r = np.tan(theta)
    def inverse(alpha):
        return (2 / pi) * np.arctanh(r / np.tan(alpha / 4))
    frequencies, masses = [], []
    for center in (3 * pi / 4, 7 * pi / 4):
        left, right = inverse(center + half), inverse(center - half)
        assert 0 < left < right
        k = (left + right) / 2 + nodes * (right - left) / 2
        t = np.tanh(pi * k / 2)
        jacobian = 2 * pi * r * (1 - t**2) / (t**2 + r**2)
        part = weights * (right - left) / 2 * jacobian / (4 * half)
        assert abs(np.sum(part) - 0.5) < 1e-12
        frequencies.append(k)
        masses.append(part)
    return np.concatenate(frequencies), np.concatenate(masses)


def check_scattering():
    fixed_k, fixed_mass = spectral_windows(pi / 8)
    angles = np.array([pi / 8, pi / 32, pi / 128, pi / 512, pi / 8192])
    fixed_distances = []
    for theta in angles:
        k, mass = spectral_windows(theta)
        relative = outgoing_phase(theta, k).conj() * outgoing_phase(-theta, k)
        alpha = 4 * np.arctan(np.tan(theta) / np.tanh(pi * k / 2))
        assert np.max(np.abs(relative - np.exp(1j * alpha))) < 1e-12
        assert abs(np.sum(relative * mass)) < 1e-12
        fixed_relative = (outgoing_phase(theta, fixed_k).conj()
                          * outgoing_phase(-theta, fixed_k))
        overlap = abs(np.sum(fixed_mass * fixed_relative))
        fixed_distances.append(np.sqrt(max(0.0, 1 - overlap**2)))
    assert fixed_distances[-1] < 0.01 and fixed_distances[0] > 0.999
    print(f"D11 matched incident packets, {len(angles)} angle pairs, "
          "all retuned outgoing overlaps below 1e-12")
    print("D11 fixed incident packet, outgoing trace distances",
          ", ".join(f"{d:.6f}" for d in fixed_distances))


if __name__ == "__main__":
    check_parseval()
    check_scattering()
