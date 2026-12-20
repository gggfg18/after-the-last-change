"""Finite numerical checks for missing-segment.md, G3–G10.

Run with python -B -W error limit_test.py. These examples check formulas,
not the operator convergence, minimality or infinite-dimensional claims.
"""
from math import exp, log, pi
import numpy as np
from scipy.integrate import quad, quad_vec, solve_ivp
from scipy.optimize import brentq


def check_layer():
    # Fixed left source f=1 on [-2,-1] gives c_z without reference to epsilon.
    z = 0.36 + 0.31j
    beta = z.imag
    coefficient = (np.exp(2j * z) - np.exp(1j * z)) / z
    assert abs(coefficient) > 0.4

    for D in (0.0, 1.2, np.inf):
        # Formula for the norm lost by the weak limit, for this fixed f.
        limiting_loss = abs(coefficient)**2 * (1 - exp(-2 * beta * D)) / (2 * beta)
        gaps = []
        for k in (8, 16, 32, 64, 128):
            eps, ell = exp(-k), 1 / k
            delay = k if np.isinf(D) else D
            target = delay + 2 * ell

            # A9 smoothing, in t=-q/epsilon coordinates. For |t|<1/2
            # the speed is constant. Work in A=log(a/epsilon).
            def speed(t, A):
                u = abs(t)
                if u <= 0.5:
                    return exp(A)
                sharp = u * (k - log(u))**2
                if u >= 1:
                    return sharp
                p, r = exp(-1 / (u - 0.5)), exp(-1 / (1 - u))
                return (p * sharp + r * exp(A)) / (p + r)

            def crossing(A):
                tail = quad(lambda t: 1 / speed(t, A), 0.5, 1.0,
                            epsabs=2e-14, epsrel=1e-12)[0]
                return exp(-A) + 2 * tail

            A = brentq(lambda v: crossing(v) - target, -12, 2 * log(k),
                       xtol=1e-14)
            assert abs(crossing(A) - target) < 1e-10

            # In the transition layer there is no source. Propagate the
            # resolvent from the left boundary and integrate its squared
            # norm with the exact Jacobian ds/dt. Also integrate q^2/eps^2.
            def derivative(t, state):
                inv = 1 / speed(t, A)
                wave = state[0]
                return [1j * z * wave * inv, abs(wave)**2 * inv, t*t * inv, inv]

            initial = [coefficient * np.exp(-1j * z * ell), 0j, 0j, 0j]
            sol = solve_ivp(derivative, (-1.0, 1.0), initial, method="DOP853",
                            rtol=2e-12, atol=1e-14, max_step=0.04)
            assert sol.success
            wave, mass, weighted, duration = sol.y[:, -1]
            assert abs(duration - target) < 1e-8
            observed = wave / (coefficient * np.exp(1j * z * ell))
            assert abs(observed - np.exp(1j * z * delay)) < 1e-9
            expected = (abs(coefficient)**2 / (2 * beta)
                        * (exp(2 * beta * ell) - exp(-2 * beta * (ell + delay))))
            assert abs(mass - expected) < 1e-9
            gaps.append(abs(mass - limiting_loss))
            assert 0 < weighted.real < target
            assert 0 < 3 * eps**2 * weighted.real <= 3 * eps**2 * target
        assert np.all(np.diff(gaps) < 0)
        assert gaps[-1] < 0.009
        print(f"G3/G4/G7 D={D:g}, 5 smooth layers, limiting loss {limiting_loss:.6f}, "
              f"last layer deviation {gaps[-1]:.6f}")


def recover_gram(rates, D):
    # For the source 1 on [-1,0], the upper-half-plane resolvent on the
    # visible space has the following explicit responses at i*alpha.
    end = np.exp(-rates * D)
    c = -np.expm1(-rates) / rates
    def visible(x):
        if x <= 0:
            return -1j * np.expm1(-rates * (x + 1)) / rates
        return 1j * c * end * np.exp(-rates * x)

    def products(x):
        wave = visible(x)
        return np.outer(wave.conj(), wave)

    def integrate(func, left, right):
        return quad_vec(func, left, right, epsabs=1e-13, epsrel=1e-13)[0]

    # G6 divided differences determine the full inner products using
    # the compression and its adjoint. Remove the visible contribution.
    mean = integrate(visible, -1, 0)
    zz = 1j * rates
    full = ((mean.conj()[:, None] - mean[None, :])
            / (zz.conj()[:, None] - zz[None, :]))
    outside = integrate(products, -1, 0) + integrate(products, 0, np.inf)
    hidden = (full - outside) / np.outer(c, c)
    total = rates[:, None] + rates[None, :]
    gram = -np.expm1(-D * total) / total
    assert np.max(abs(hidden - gram)) < 2e-12
    if D == 0:
        assert np.max(abs(hidden)) < 2e-12
    else:
        assert np.linalg.eigvalsh(hidden)[0] > 1e-9
    return gram


def check_interpolation():
    # Exhibit a symmetric proper extension of S in G9. Let F be the
    # hidden coefficient column. Write the left and right boundary values
    # as h0 F + delta and hD F + tau delta. The hidden action is A F + b delta.
    # The defect indices (1,1) established in G9 give self-adjointness.
    rates = np.array([0.35, 1.3, 3.1, 8.0, 27.0])
    m = len(rates)
    recover_gram(rates, 0.0)
    for D in (0.8, 2.0, np.inf):
        gram = recover_gram(rates, D)
        h0, hD = np.ones(m), np.exp(-D * rates)
        A = np.diag(1j * rates)
        boundary = np.outer(h0, h0) - np.outer(hD, hD)
        assert np.max(abs(gram @ A - A.conj().T @ gram - 1j * boundary)) < 1e-13
        for phase in (0.0, 0.8, pi):
            tau = np.exp(1j * phase)
            b = np.linalg.solve(gram, 1j * (h0 - tau * hD))
            action = np.column_stack((A, b))
            embed = np.column_stack((np.eye(m), np.zeros(m)))
            left, right = np.r_[h0, 1], np.r_[hD, tau]
            # Check cancellation of the complete boundary form in (F,delta).
            internal = embed.T @ gram @ action
            external = np.outer(left.conj(), left) - np.outer(right.conj(), right)
            assert np.max(abs(internal - internal.conj().T - 1j * external)) < 2e-9

            def transfer(z):
                # The incident value is 1. The internal source is zero.
                coeff = np.linalg.solve(A - np.outer(b, h0) - z * np.eye(m), -b)
                return hD @ coeff + tau * (1 - h0 @ coeff)

            errors = [abs(transfer(1j * rate) - value)
                      for rate, value in zip(rates, hD)]
            assert max(errors) < 1e-8
            for real in (0.19, 1.2, 5.5):
                assert abs(abs(transfer(real)) - 1) < 1e-8
            # An additional interpolation point cannot also be matched.
            assert abs(transfer(43j) - exp(-43 * D)) > 1e-8
        print(f"G6/G9 D={D:g}, rank {m}, 3 extension phases, "
              "confirmed agreement at five samples and separation at a sixth")


def check_limits_and_generator():
    # G8: two joint approaches to the corner select opposite limits.
    d = np.array([16.0, 256.0, 4096.0])
    fast, slow = np.exp(-d * d**(-0.5)), np.exp(-d * d**(-2.0))
    assert fast[-1] < 1e-20 and slow[-1] > 0.999
    # G10: a real H^1_0 test envelope on the hidden interval, extended
    # by zero. Its expectation and kinetic norm are integrable there.
    for D in (0.4, 2.7):
        for k in (-31.0, 0.0, 18.0):
            def quantities(s):
                scale = np.sqrt(30 / D**5)
                envelope = scale * s * (D - s)
                gradient = scale * (D - 2 * s)
                phase = np.exp(1j * k * s)
                wave = phase * envelope
                image = phase * (k * envelope - 1j * gradient)
                return np.array([abs(wave)**2, wave.conjugate() * image,
                                 abs(image)**2])
            values = quad_vec(quantities, 0., D, epsabs=1e-12, epsrel=1e-13)[0]
            assert np.max(abs(values - [1, k, k**2 + 10 / D**2])) < 1e-10
    print("G8/G10 joint limits and 6 hidden-direction momentum tests passed")


if __name__ == "__main__":
    check_layer()
    check_interpolation()
    check_limits_and_generator()
