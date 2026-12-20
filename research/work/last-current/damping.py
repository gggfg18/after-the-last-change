"""Independent finite checks for B1-B8. NumPy only. No files written.

Finite-dimensional energy identities, a time-varying Galerkin analogue,
one-mode limits, quadrature on narrow pulses and an exact torus solution.
The analytic estimates and the causal path construction are in damping.md.
"""
import numpy as np


def near(x, y, tol=2e-11):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


def rk4(rhs, t, y, h):
    k1 = rhs(t, y)
    k2 = rhs(t + h / 2, y + h * k1 / 2)
    k3 = rhs(t + h / 2, y + h * k2 / 2)
    k4 = rhs(t + h, y + h * k3)
    return y + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6


# B1-B2. Electric coordinates include two gradient directions and a
# harmonic direction. Only coexact magnetic coordinates enter the ODE.
rng = np.random.default_rng(270318)
curl = np.diag([-5., -2., 2., 3., 0., 0., 0.])
n, k = len(curl), 4
C = curl[:, :k]
K = np.linalg.pinv(curl)[:, :k]
P = C @ K.T
near(P @ P, P)
near(K @ C.T, P)
near(C.T @ K, np.eye(k))
flux = np.eye(n)[:, -1]
near(curl @ flux, 0)
div = np.eye(n)[k:-1]
near(div @ C, 0)
basis, _ = np.linalg.qr(rng.normal(size=(n, n)))
lam = 1 / np.linalg.norm(K, 2)
I = np.eye(n + k)
Z = np.zeros((k, k))
cross = np.block([[np.zeros((n, n)), K], [K.T, Z]])
near(np.linalg.norm(cross, 2), 1 / lam)


def coeff(t, low, high):
    values = low + (high - low) * (1 + np.cos(t + np.arange(n))) / 2
    return (basis * values) @ basis.T


def generator(A):
    return np.block([[-A, C], [-C.T, Z]])


# B3-B5. Check quadratic form inequalities for all states in each sample.
count = 0
for m, M in [(0.01, 0.08), (0.35, 2.), (0.01, 80.), (5., 75.)]:
    delta = min(lam / 2, m / 4, lam**2 / M)
    L = I - delta * cross
    assert np.linalg.eigvalsh(L).min() >= .5 - 1e-13
    assert np.linalg.eigvalsh(L).max() <= 1.5 + 1e-13
    for s in np.linspace(0., 2 * np.pi, 37, endpoint=False):
        A = coeff(s, m, M)
        G = generator(A)
        near((G + G.T)[:n, :n], -2 * A)
        near((G + G.T)[n:], 0.)
        assert np.linalg.norm(P @ A - A @ P) > 1e-5
        near(div @ G[:n], np.hstack([-div @ A, np.zeros((2, k))]))
        near((cross @ G + G.T @ cross) / 2,
             np.block([[-P, -A @ K / 2], [-K.T @ A / 2, np.eye(k)]]))
        assert np.linalg.eigvalsh(L @ G + G.T @ L + delta * I).max() < 1e-11
        limit = 1 / (1 / m + 2 * M / lam**2 + np.sqrt(2.) / lam)
        assert np.linalg.svd(G, compute_uv=False).min() >= limit
        count += 1

m, M = 1., 3.
delta = min(lam / 2, m / 4, lam**2 / M)


def coupled(t, y):
    A = coeff(t, m, M)
    return np.r_[generator(A) @ y[:-1], y[:n] @ A @ y[:n]]


y = np.zeros(n + k + 1)
y[n] = 1.  # Pure magnetic initial state, instant loss is zero.
near(coupled(0., y)[-1], 0.)
h = .002
for i in range(3000):
    y = rk4(coupled, i * h, y, h)
    t = (i + 1) * h
    ratio = y[:-1] @ y[:-1]
    near(ratio + 2 * y[-1], 1., 5e-10)
    assert np.exp(-2 * M * t) <= ratio <= 3 * np.exp(-2 * delta * t / 3)
assert 0. < ratio < 0.02
print("B1-B5: %d noncommuting matrix checks, W(6)/W(0)=%.8g" % (count, ratio))


# B6. Fast growth a=8 exp(t), omega=1 gives |z-1| <= 1/8 on all windows.
def high_rhs(t, y):
    e, z, _ = y
    return np.array([z - 8 * np.exp(t) * e, -e, abs(e)])


y = np.array([0., 1., 0.])
h = .0005
for i in range(10000):
    y = rk4(high_rhs, i * h, y, h)
    assert y[2] < .125 and y[1] > .875
assert y[0] < .001
print("B6: high conductivity, e(5)=%.8g, z(5)=%.8g" % (y[0], y[1]))


# B7. Integrate in angle, scaling each pulse to [-1,1] before quadrature.
# Here omega=1. Bounds refer only to the pulse part of a, with the full
# angular speed in the denominator. The exponential floor is integrable.
x, weights = np.polynomial.legendre.leggauss(96)
psi = np.where(abs(x) < .9, np.exp(1 - 1 / np.maximum(1e-15, 1 - (x / .9)**2)), 0.)
total = loss = 0.
for n0 in range(3, 2003):
    width = 1. / np.log(n0)
    off = x * width
    peak = psi / (4 * n0)
    a = peak + np.exp(-n0 * np.pi - off) / 4
    jac = 1 / (1 - a * np.cos(off) * np.sin(off))
    step = width * (weights @ (jac * peak))
    dissipated = width * (weights @ (jac * peak * np.sin(off)**2))
    assert .8 * width * (weights @ peak) <= step <= 1.34 * width * (weights @ peak)
    assert 0 < dissipated <= step * width**2
    total += step
    loss += dissipated
assert total > 10 * loss
print("B7: 2000 pulses, integrated peaks=%.7g, weighted loss=%.7g" % (total, loss))


# B8. Fixed interior phase of p, p' in the allowed range. Independent
# Fourier differentiation of E and a E verifies Gauss and continuity.
grid = 2 * np.pi * np.arange(8192) / 8192
freq = np.fft.fftfreq(len(grid), 1 / len(grid))


def derivative(f):
    return np.fft.ifft(1j * freq * np.fft.fft(f)).real


p, dp, u = .03, -.13, .29
rms = []
for j in range(9):
    kx = 2**j * grid
    E = np.exp(-u - p * np.sin(kx)) / 2**j
    a = 1 + dp * np.sin(kx)
    r = -2**j * p * np.cos(kx) * E
    dr = -2**j * dp * np.cos(kx) * E - a * r
    near(derivative(E), r)
    near(derivative(a * E), -dr)
    near(r.mean(), 0.)
    rms.append(np.sqrt(np.mean(r**2)))
near(rms, np.full(len(rms), rms[0]))
assert rms[0] > .01
print("B8: torus, 9 scales, unchanged charge RMS=%.8g" % rms[0])
