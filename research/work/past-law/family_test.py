"""Numerical cross-checks for B1–B9. Run with python -B -W error family_test.py.

The estimates, all-orders extension criterion and maximality are proved in the text.
The tests only check finite samples and independent quadratures.
"""
from math import asin, exp, pi, sin, sqrt

import numpy as np
from scipy.integrate import quad, solve_ivp


def check_mother(q, cosmological_constant, sign):
    # q = P0^2/Lambda, x = L*s, y = a/A.  E and F integrate y^-1 and y^-3.
    lam = cosmological_constant
    L = sqrt(lam / 3)
    A = sqrt(6 / ((q + 2) * lam))
    p0 = sign * sqrt(q * lam)
    c = A**3 * p0
    assert abs(p0**2 - (6 / A**2 - 2 * lam)) < 2e-14 * lam
    assert abs(c**2 - (6 * A**4 - 2 * lam * A**6)) < 2e-14 * A**4

    def ode(x, z):
        y, v, _, _ = z
        return [v, y - q / y**5, 1 / y, 1 / y**3]

    # Recompute the elapsed integrals from the Friedmann first integral,
    # independent of the evolution equation, with 1/y = sin(theta).
    def arc(j, low=0.0):
        def integrand(theta):
            u = sin(theta)
            return u ** (j - 1) / sqrt(1 - q * (u**2 + u**4) / 2)
        return quad(integrand, low, pi / 2, epsabs=2e-12, epsrel=2e-12)[0]

    reflected = []
    for d in (-1, 1):
        grid = d * np.linspace(0.0, 6.0, 181)
        sol = solve_ivp(ode, [0, grid[-1]], [1, 0, 0, 0], t_eval=grid,
                        method="DOP853", atol=2e-14, rtol=2e-13)
        assert sol.success
        y, v, E, F = sol.y
        a, ap, H = A * y, A * L * v, L * v / y
        P = p0 / y**3
        np.testing.assert_allclose(P * a**3, c, atol=1e-10, rtol=2e-13)
        np.testing.assert_allclose(ap**2 + 1, (L * a)**2 + c**2 / (6 * a**4),
                                   atol=1e-11, rtol=2e-11)
        np.testing.assert_allclose((lam - P**2) / 3 - H**2, 1 / a**2 - P**2 / 2,
                                   atol=3e-11 * lam, rtol=2e-11)
        assert np.all(abs(H) <= L + 1e-10)
        assert np.all(y >= np.cosh(sqrt(1 - q) * grid) * (1 - 1e-11))
        assert np.all(y <= np.cosh(grid) * (1 + 1e-11))
        if q < 1:
            assert np.all(d * H[1:] > 0)
            assert arc(1) <= pi / (2 * sqrt(1 - q)) + 1e-11
            for vals, j in [(E, 1), (F, 3)]:
                np.testing.assert_allclose(d * vals[-1], arc(j, asin(1 / y[-1])),
                                           atol=3e-10, rtol=3e-11)
            if q > 0:
                assert np.all(sign * d * np.diff((p0 / L) * F) > 0)
        if q == 1:
            np.testing.assert_allclose(y, 1)
            np.testing.assert_allclose(H, 0)
        if q == 0:
            np.testing.assert_allclose(y, np.cosh(grid), rtol=2e-11)
        if q in (0, 1):
            np.testing.assert_allclose(P * H, 0)
        reflected.append(np.array([y, d * v, d * E, d * F]))
    np.testing.assert_allclose(*reflected, atol=1e-12, rtol=1e-12)
    return abs(c)


def check_collapse(q):
    # q>1. The regular branch contracts from y=1 to 0, y=sin(theta).
    def integrand(theta):
        y = sin(theta)
        return y**2 / sqrt(q * (1 + y**2) / 2 - y**4)
    duration = quad(integrand, 0, pi / 2, epsabs=2e-12, epsrel=2e-12)[0]
    assert 0 < duration < pi / (2 * sqrt(q - 1))


def check_graphs():
    z = np.linspace(-1, 1, 401)
    ts = np.geomspace(1e-1, 1e-5, 17)

    def h(t, z):
        return t**2 * ((z**2 - t)**2 - t**3)

    for t in ts:
        # Positive past, negative along a moving family despite positive
        # leading Taylor coefficient on every fixed vertical line.
        assert np.all(h(-t, z) > 0)
        np.testing.assert_allclose(h(t, sqrt(t)) / t**5, -1, rtol=1e-12)
        assert h(t, 0) > 0 and h(t, 1) > 0
        # Signed continuation with a flat negative part at z^2=t.
        base = t**2 * (z**2 - t)**2
        signed = base - exp(-1 / t)
        assert np.all(signed + 2 * exp(-0.5 / t) > 0)
    # Unsigned counterexample past on the unit S^3. The norm of dz is
    # sqrt(1-z^2). Use a >= A=1 to test the worst possible spacelike bound.
    for t in -ts:
        h0 = h(t, z)
        Sz = 4 * z**3 * t**3 / 3 - z * t**4
        Sy = Sz * np.sqrt(1 - z**2)
        assert np.max(abs(Sy)) < 1
        # Pull back -ds^2 + a^2 dy^2 in the gradient direction at a=1.
        g = np.empty((len(z), 2, 2))
        g[:, 0, 0] = -h0**2
        g[:, 1, 1] = 1 - Sy**2
        g[:, 0, 1] = g[:, 1, 0] = -h0 * Sy
        lapse = (-np.linalg.inv(g)[:, 0, 0])**(-0.5)
        np.testing.assert_allclose(lapse / h0, 1 / np.sqrt(1 - Sy**2), rtol=1e-13)


if __name__ == "__main__":
    cases = 0
    for lam in [0.2, 2.5, 17.0]:
        for sign in [-1, 1]:
            # At fixed Lambda, increasing q decreases A and increases |c|.
            q_grid = [0.0, 0.001, 0.1, 0.5, 0.999, 1.0]
            flux = [check_mother(q, lam, sign) for q in q_grid]
            assert np.all(np.diff(flux) > 0)
            cases += len(flux)
    print("B1-B2, B9: PASS", cases, "signed mother runs incl. both endpoints")
    for q in [1.001, 1.2, 2.0, 10.0, 100.0]:
        check_collapse(q)
    print("B9: PASS 5 collapse quadratures below cosine bound")
    check_graphs()
    print("B3, B6-B7: PASS tilted lapse, flat correction and moving negative part")
