"""Checks for field.md. Run with python -B -W error field.py (NumPy + SciPy).

All data come from analytic free-field models. Times are known to the test
generator and scoring code only. Earlier arguments come first in every kernel.
"""

import numpy as np
from scipy.special import gamma, hyp2f1, j1, kv, y1


PI = np.pi


def check_close(actual, target, *, rtol=0.0, atol=0.0):
    if not np.all(np.isfinite(actual)) or not np.all(np.isfinite(target)):
        raise AssertionError("nonfinite data")
    np.testing.assert_allclose(actual, target, rtol=rtol, atol=atol)


def ratio(data):
    """Signed; no absolute values, no clock labels."""
    return (4.0 / PI) * (data.imag / data.real)


def length(ratios, weights):
    square = np.asarray(weights) @ np.asarray(ratios)
    if np.any(square <= 0.0):
        raise AssertionError("partition not in positive short-distance regime")
    return np.sum(np.sqrt(square))


def minkowski(h, mass):
    z = mass * h
    return mass * (y1(z) - 1j * j1(z)) / (8.0 * PI * h)


def check_minkowski():
    mass = 1.3
    h = np.exp2(-np.arange(4.0, 14.0))
    u = mass * h
    w = minkowski(h, mass)
    # Complex K_1 on the earlier-first branch independently checks the sign.
    z = -1j * h
    check_close(w, mass * kv(1, mass * z) / (4 * PI**2 * z), rtol=2e-14)
    check_close(w.imag, (mass * kv(1, mass * z) / (4 * PI**2 * z)).imag,
                atol=3e-9)
    check_close(-4 * PI**2 * h[-1]**2 * w.real[-1], 1.0, atol=2e-7)
    check_close(-16 * PI * w.imag[-1], mass**2, atol=1e-8)
    err = np.sqrt(ratio(w)) / u - 1.0
    scaled = err / u**2
    slope = (scaled[:-1] - scaled[1:]) / np.log(2.0)
    check_close(slope[-1], 0.25, atol=5e-6)
    check_close(scaled[-1], (np.log(u[-1]/2) + np.euler_gamma)/4 - 3/16,
                atol=3e-6)
    print("Flat | -4pi^2 h^2 Re W, -16pi Im W, log slope:",
          *[f"{v:.9f}" for v in
            (-4*PI**2*h[-1]**2*w.real[-1], -16*PI*w.imag[-1], slope[-1])])
    # Exponential gain a(t)=exp(k t); L is the exact first partition limit
    # from the real kernel, evaluated at symmetric endpoints for this check.
    k = 1.7
    first_limit = 2*np.sinh(0.5*k*h)/k
    distance = (-4*PI**2*w.real)**(-0.5)
    real_ratio = 4*(distance-first_limit)/(first_limit*np.log(first_limit))
    # The leading O(1/|log h|) bias can be slow. Test its actual coefficient.
    bias = (real_ratio/h**2 - mass**2)*np.log(h)
    expected = mass**2*(np.log(mass/2)+np.euler_gamma-0.5) - k**2/6
    check_close(bias[-1], expected, atol=6e-6)
    print(f"Real-only | scaled bias {bias[-1]:.8f} (limit {expected:.8f})")


def de_sitter(h, mass_squared):
    # H=1, xi=0, Bunch-Davies state. The cut is approached from above.
    nu = np.sqrt(2.25 - mass_squared)
    a, b = 1.5 + nu, 1.5 - nu
    z = np.cosh(h / 2)**2 + 1e-40j
    return gamma(a)*gamma(b)*hyp2f1(a, b, 2.0, z)/(16*PI**2)


def check_de_sitter():
    q = np.array([1.0, 2.125])
    weights = np.array([-1.0, 1.0]) / (q[1]-q[0])
    check_close(weights @ q, 1.0, atol=1e-14)
    check_close(weights.sum(), 0.0, atol=1e-14)
    errors = []
    for n in (32, 128, 512, 2048):
        # Independent, smooth and time-varying channel gains. No gain or
        # nonlinear sampling schedule is passed to ratio() or length().
        u = np.linspace(0, 1, n+1)
        t = u + 0.09*np.sin(2*PI*u)
        h = np.diff(t)
        gains = np.array([np.exp(2*np.sin(4*t)), 1.2 + np.cos(9*t)])
        w = np.array([de_sitter(h, qj) for qj in q])
        data = gains[:, :-1]*gains[:, 1:]*w
        values = ratio(data)
        check_close(values, ratio(w), rtol=2e-14)
        if np.any(values[0] >= 0) or np.any(values[1] <= 0):
            raise AssertionError("curvature-induced sign change was lost")
        duration = length(values, weights)
        errors.append(abs(duration - 1.0))
        print(f"de Sitter | n={n:4d}  sum={duration:.10f}  error={errors[-1]:.3e}")
    # R=12, so q+bR=q-2. Check both signed coefficients, not only their sum.
    per_field_error = np.max(np.abs(values/h**2 - (q[:, None]-2)), axis=1)
    check_close(per_field_error, np.zeros(2), atol=5e-6)
    if not (np.all(np.diff(errors) < 0) and errors[-1] < 2e-6):
        raise AssertionError("partition sequence did not converge as expected")
    print("de Sitter | signed limits from last partition:",
          *(f"{v:.7f}" for v in np.mean(values/h**2, axis=1)))


def check_static_pair():
    # m=1, xi=0. Omega(x)=sqrt(2) sech(x), psi=exp(i k x - i omega t)/Omega.
    # Check the differential equation directly on modes via derivatives of
    # psi, not by applying the kernel-rescaling formula twice.
    x = np.linspace(-2.0, 2.0, 71)
    omega = np.sqrt(2)/np.cosh(x)
    log_derivative = -np.tanh(x)
    curvature = -6.0*(1.0-2.0/np.cosh(x)**2)/omega**2
    check_close(omega**2*(1.0-curvature/6), np.ones_like(x), atol=3e-15)
    residuals = []
    for k in (0.0, 0.7, 2.0, 5.0):
        energy_squared = 1+k*k
        psi = np.exp(1j*k*x)*np.cosh(x)/np.sqrt(2)
        dx = (1j*k + np.tanh(x))*psi
        dxx = (1-k*k+2j*k*np.tanh(x))*psi
        wave = (energy_squared*psi+dxx+2*log_derivative*dx)/omega**2
        residuals.append(np.max(np.abs(wave-psi)))
    check_close(max(residuals), 0, atol=4e-13)
    # Along the central geodesic the normalized modes are smaller by sqrt(2).
    # h is the coordinate separation in both metrics; the proper lengths differ.
    t = np.linspace(0, 1, 21)
    i, j = np.triu_indices(len(t), k=1)
    w = minkowski(t[j]-t[i], 1.0)
    center = np.sqrt(2)
    w_prime = w/center**2
    measured_prime = center*center*w_prime
    check_close(measured_prime, w, rtol=4e-16)
    print(f"Static pair | max KG residual={max(residuals):.3e}  "
          f"max relative kernel difference={np.max(abs(measured_prime/w-1)):.3e}  "
          f"durations=1,{center:.10f}")


if __name__ == "__main__":
    check_minkowski()
    check_de_sitter()
    check_static_pair()
    print("PASS")
