"""Numerical cross-checks for vacuum.md. Python 3 with NumPy, no files written.

Checks model identities. No discretization of the nonlinear Einstein equations.
"""
import math
import numpy as np


def derivative(values, h):
    """Centered five-point approximation on a periodic one-dimensional grid."""
    return (np.roll(values, 2) - 8 * np.roll(values, 1)
            + 8 * np.roll(values, -1) - np.roll(values, -2)) / (12 * h)


def check_perfect_fluids():
    # Differentiate the exact solution in physical time by complex step.
    A = 0.75
    t = np.linspace(0.0, 4.0, 81)
    worst = 0.0
    for m in range(1, 7):
        w = m / 3 - 1
        assert abs(w) <= 1

        def scale(s):
            return np.exp(s) * (1 - A * np.exp(-m * s) / 4)**(2 / m)

        a = scale(t)
        dt = 1e-20
        scale_complex = scale(t + 1j * dt)
        H = scale_complex.imag / (a * dt)
        mu = a**(-m)  # Normalize mu_0 to 1.
        mu_dot = (scale_complex**(-m)).imag / dt
        friedmann = np.max(np.abs(H**2 - 1 - A * mu))
        continuity = np.max(np.abs(mu_dot / mu + 3 * H * (1 + w)))
        worst = max(worst, friedmann, continuity)
        assert abs(scale(14.0)**(-m) * math.exp(m * 14) - 1) < 1e-6
    assert worst < 1e-12
    print(f"C2  m = 1,...,6, worst equation residual {worst:.3g}")


def check_cotton():
    # Orthonormal frame (dx,dy,f dz), with nonzero rotation coefficients
    # <nabla_3 e_1,e_3> = -<nabla_3 e_3,e_1> = a = f'/f.
    # For b=-k'/2, curl L has two entries yz=zy=b. Its curl is
    # diag(a*b,-a*b-b',b'). Contract with L, including the volume factor f.
    n = 2048
    h = 2 * math.pi / n
    x = h * np.arange(n)
    eta = 0.35
    f = 1 + eta * np.cos(x)
    k = eta * np.cos(x) / f
    a = derivative(f, h) / f
    b = -derivative(k, h) / 2
    bp = derivative(b, h)
    assert np.max(abs(b - eta * np.sin(x) / (2 * f**2))) < 5e-10
    curl_twice = np.array([a * b, -a * b - bp, bp])
    L = np.array([k, -k, k]) / 2
    assert np.max(abs(curl_twice.sum(axis=0))) < 1e-12
    assert np.max(abs(curl_twice)) > 0.1
    lhs = h * np.sum(f * np.sum(curl_twice * L, axis=0))
    rhs = h * np.sum(f * 2 * b**2)
    assert rhs > 0.1 and abs(lhs - rhs) / rhs < 1e-9
    print(f"C3  two Cotton integrals per transverse coordinate area "
          f"{lhs:.12f}, {rhs:.12f}")


def check_pulse():
    # Flat conformal limit only. Check translations against independent
    # Fourier-mode evolution of the wave with prescribed zero initial speed.
    n = 8192
    x = 2 * math.pi * np.arange(n) / n
    r = math.pi / 20

    def bump(y):
        z = (np.mod(y, 2 * math.pi) - 2 * r) / r
        out = np.zeros_like(z)
        inside = np.abs(z) < 1
        out[inside] = np.exp(1 - 1 / (1 - z[inside]**2))
        return out

    b_hat = np.fft.rfft(bump(x))
    freq = np.arange(len(b_hat))
    err = 0.0
    signal = []
    for rho in [2 * r, 1.7 * r, r / 4]:
        modes = np.fft.irfft(b_hat * np.cos(freq * rho), n=n)
        explicit = 0.5 * (bump(x + rho) + bump(x - rho))
        err = max(err, np.max(abs(modes - explicit)))
        signal.append(modes[0])
    assert err < 1e-9
    assert abs(signal[0] - 0.5) < 1e-9 and abs(signal[-1]) < 1e-9
    print(f"C4  flat limit at observer {signal[0]:.10f}, {signal[-1]:.3g}, "
          f"max discrepancy {err:.3g}, time gap {math.log(8):.8f}")


def check_radar():
    # Integrate the two legs separately by Gauss-Legendre quadrature.
    nodes, weights = np.polynomial.legendre.leggauss(24)

    def distance(s, t):
        p = ((t - s) * nodes + t + s) / 2
        return (t - s) * np.dot(weights, np.exp(-p)) / 2

    ell = 0.05
    delays = []
    for s0 in [0.0, 0.1]:
        reflected = -math.log(math.exp(-s0) - ell)
        delay = -math.log1p(-2 * ell * math.exp(s0))
        assert abs(distance(s0, reflected) - ell) < 1e-14
        assert abs(distance(reflected, s0 + delay) - ell) < 1e-14
        delays.append(delay)
    assert delays[1] > delays[0]
    print(f"C6  successive delays {delays[0]:.8f}, {delays[1]:.8f}")


if __name__ == "__main__":
    check_perfect_fluids()
    check_cotton()
    check_pulse()
    check_radar()
