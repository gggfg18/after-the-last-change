"""Numerical cross-checks for tube.md. Run with python -B -W error tube.py."""

from math import exp, pi, sqrt

import numpy as np
from scipy.integrate import quad, solve_bvp
from scipy.optimize import brentq
from scipy.special import roots_legendre


def close(actual, expected, rtol=2e-8, atol=1e-11):
    np.testing.assert_allclose(actual, expected, rtol=rtol, atol=atol)


def rule(n, lo, hi):
    nodes, weights = roots_legendre(n)
    return lo + (hi - lo) * (1 + nodes) / 2, (hi - lo) * weights / 2


def minimum(radius, l2, half, deriv):
    """All three arguments after radius are squared norms."""
    r = radius
    return (4 * pi / 3) * (r * l2 + sqrt(3) * r**2 * half + r**3 * deriv)


def ray_and_sphere():
    # Gaussian on a single ray. Integrate -f D^2 f in place of (Df)^2.
    a, width = -0.53, 1.25

    def curvature(t):
        x = t / width
        u = a * exp(-x*x)
        return -(1 + u) * u * (4*x*x - 2) / width**2

    raw = quad(curvature, -np.inf, np.inf, epsabs=1e-12)[0]
    close(raw, a*a * sqrt(pi/2) / width)
    mu, weights = rule(6, -1, 1)
    phi = np.arange(12) * (2*pi / 12)
    transverse = np.sqrt(1 - mu[:, None]**2)
    v = np.array([1.7, -0.32, 0.6, 2.1])
    dw = (v[0] + transverse * (v[1]*np.cos(phi) + v[2]*np.sin(phi))
          + mu[:, None] * v[3])
    average = weights @ (dw**2).mean(axis=1) / 2
    close(average, v[0]**2 + v[1:] @ v[1:] / 3)
    print(f"Ray integral {raw:.10f}    angular mean {average:.10f}")


def radial_check():
    # p=r*v solves p''=3*omega^2*p. Set a distant Dirichlet condition
    # rather than inserting the predicted logarithmic derivative.
    errors = []
    for r0, omega in ((0.7, 0.17), (1.0, -1.0), (2.3, 3.0)):
        end = r0 + 18 / (sqrt(3)*abs(omega))
        mesh = np.linspace(r0, end, 90)

        def ode(r, y):
            return np.vstack((y[1], 3*omega**2 * y[0]))

        def bc(left, right):
            return np.array([left[0] - r0, right[0]])

        result = solve_bvp(ode, bc, mesh, np.zeros((2, len(mesh))),
                           tol=2e-9, max_nodes=10000)
        if not result.success:
            raise RuntimeError(result.message)

        def density(r):
            p, dp = result.sol(r)
            return (dp - p/r)**2 + 3*omega**2 * p**2

        numerical = quad(density, r0, end, epsabs=1e-10, epsrel=1e-9)[0]
        exact = r0 + sqrt(3)*abs(omega)*r0**2
        close(numerical, exact)
        errors.append(abs(numerical / exact - 1))
        zero_mode = quad(lambda r: (r0/r)**2, r0, np.inf)[0]
        close(zero_mode, r0)
    print(f"Radial boundary-value check    max relative error {max(errors):.2e}")


def cauchy_check():
    # Independent physical-space quadrature with a noncompact, rapidly
    # integrable test profile w=A*a^2/(t^2+a^2). Its Poisson extension is
    # explicit. This verifies constants, not the compact support argument.
    theta, wt = rule(120, -pi/2, pi/2)
    y, wr = rule(150, 0, 1)
    errors = []
    for r0, a, amp in ((0.21, 1.2, -0.7), (1.4, 0.4, 0.41), (3.2, 2.1, 0.9)):
        r = (r0 + (a/sqrt(3)) * y/(1-y))[:, None]
        b = a + sqrt(3) * (r-r0)
        t = b*np.tan(theta)
        factor = amp*a*r0/r
        u = factor*b/(t*t + b*b)
        dt = -2*t*u/(t*t + b*b)
        dr = -u/r + sqrt(3)*factor*(t*t - b*b)/(t*t + b*b)**2
        dt_dtheta = b/np.cos(theta)**2
        dr_dy = (a/sqrt(3))/(1-y)**2
        radial = (4*pi*r**2 * (dt**2 + dr**2/3) * dt_dtheta) @ wt
        exterior = (wr * dr_dy) @ radial
        interior = (4*pi*r0**3/3) * quad(
            lambda s: (-2*s*amp*a*a/(a*a+s*s)**2)**2, -np.inf, np.inf)[0]
        expected = minimum(r0, amp**2*pi*a/2, amp**2*pi/4, amp**2*pi/(4*a))
        measured = exterior + interior
        close(measured, expected)
        errors.append(abs(measured / expected - 1))
    print(f"Physical-space quadrature    max relative error {max(errors):.2e}")


def bump_check():
    # For a genuinely compact smooth pulse compare the real-space
    # Gagliardo expression (including both tails) with the Fourier integral.
    s, weights = rule(620, -1, 1)
    w = np.exp(1 - 1/(1-s**2))
    wp = -2*s*w/(1-s**2)**2
    dx = s[:, None] - s[None, :]
    np.fill_diagonal(dx, 1)
    slopes = (w[:, None] - w[None, :]) / dx
    np.fill_diagonal(slopes, wp)
    tails = 4 * (weights @ (w**2/(1-s**2)))
    half = (weights @ slopes**2 @ weights + tails) / (2*pi)
    norms = np.array([weights @ w**2, half, weights @ wp**2])
    omega, freq_weights = rule(720, 0, 500)
    transform = np.cos(omega[:, None]*s) @ (weights*w)
    spectral = np.array([freq_weights @ (omega**j * transform**2) / pi
                         for j in range(3)])
    close(spectral, norms, rtol=1e-7)
    print("Compact pulse    squared L2, H1/2 seminorm, derivative",
          " ".join(f"{x:.9f}" for x in norms))
    return weights, w, norms


def scale_check(weights, w, norms):
    for r in (0.1, 1.0, 2.7):
        inv = quad(lambda k: 1/(1 + sqrt(3)*r*k + (r*k)**2), 0, np.inf)[0]/pi
        close(inv, 1/(3*r))
        close((4*pi*r/3)/inv, 4*pi*r*r)
        if minimum(r, *norms) < 4*pi*r*r:
            raise AssertionError("Peak bound failed")
    r = 1e-7
    close(minimum(r, *norms)/r, 4*pi*norms[0]/3, rtol=1e-6)
    print(f"Small R    E/R {minimum(r, *norms)/r:.9f}    limit {4*pi*norms[0]/3:.9f}")

    # Fixed integrated offset delta over [-L,L] using b*w(t/L).
    delta, r = 0.5, 0.7
    for length in (10.0, 1000.0, 1e5):
        def offset(b):
            return length * (weights @ (-b*w/(1 + b*w)))

        amp = brentq(lambda b: offset(b) - delta, -0.9, 0, xtol=1e-17)
        close(offset(amp), delta)
        cost = minimum(r, *(norms * amp**2 * np.array([length, 1, 1/length])))
        bound = 4*pi*r*r * (delta/(2*length + delta))**2
        if not cost >= bound:
            raise AssertionError("Offset bound failed")
        print(f"L {length:8g}    offset {offset(amp):.8f}    E {cost:.8e}")
    limit = (4*pi/3)*r*norms[0]*(delta/(weights @ w))**2
    close(length*cost, limit, rtol=4e-5)


def kernel_check():
    # Work with d(y)=1-k(y) directly. Subtraction from a rounded k(y)
    # would lose the cusp when y is smaller than machine precision.
    logs, wy = rule(310, -70, 0)
    y = np.exp(logs)
    logz, wz = rule(210, -52, 0)
    z = np.exp(logz)
    denom = y[:, None]**2 + sqrt(3)*y[:, None]*z + z**2
    near = (2*np.sin(z/2)**2 / denom) @ (wz*z)
    # Integral on [1,infinity): analytic nonoscillating part minus
    # an independently evaluated oscillating tail.
    tail = 2*np.arctan(y/(2 + sqrt(3)*y))/y
    oscillating = np.array([
        quad(lambda t: 1/(t*t + sqrt(3)*s*t + s*s), 1, np.inf,
             weight="cos", wvar=1, epsabs=2e-11)[0] for s in y
    ])
    cusp = (3/pi) * (near + tail - oscillating)
    close(cusp[0], 1.5, rtol=1e-8)
    d = cusp * y
    if not (np.min(d) > 0 and np.max(cusp) < 1.50000001):
        raise AssertionError("Kernel cusp bounds failed")
    # Test the explicit trial branch U=(1-epsilon)*k on [-1,1].
    # This is not a numerical proof of optimality over other profiles.
    eps = np.exp(-np.array([20., 34.]))
    offsets = np.array([2 * wy @ (y * (1/(e + (1-e)*d) - 1)) for e in eps])
    log_gap = -np.log(eps*(2-eps))
    slope = (log_gap[1]-log_gap[0]) / (offsets[1]-offsets[0])
    close(slope, 0.75, rtol=1e-5)
    print(f"Kernel cusp {cusp[0]:.9f}    trial log-gap slope {slope:.9f}")


if __name__ == "__main__":
    ray_and_sphere()
    radial_check()
    cauchy_check()
    scale_check(*bump_check())
    kernel_check()
    print("All checks passed.")
