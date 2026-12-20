"""Finite checks for E–H. Run with python -B -W error fock.py (NumPy).
Quadrature and single-mode tests do not prove operator norm bounds.
"""
from math import exp, factorial, log, pi, sqrt
import numpy as np

z, w = np.polynomial.legendre.leggauss(128)


def integrate(f, a, b):
    return (b - a) / 2 * np.dot(w, f(a + (b - a) * (1 + z) / 2))


# E2: trace distance of a single coherent mode, then an equal +/- mixture.
def distances(t):
    v = exp(-t*t/2) * np.array([t**j / sqrt(factorial(j)) for j in range(16)])
    diff = np.outer(v, v)
    diff[0, 0] -= 1
    mixed = diff * ((np.indices(diff.shape).sum(axis=0) % 2) == 0)
    return np.array([sum(abs(np.linalg.eigvalsh(a))) / 2 for a in (diff, mixed)])


ratio = distances(.02) / distances(.01)
assert np.allclose(ratio, [2, 4], rtol=.001)
b0 = integrate(lambda k: k / np.expm1(k), 0, 48) / (2*pi**2)
assert abs(b0 - 1/12) < 1e-12
print("E  coherent and symmetric ratios, unit-temperature b(0,0)", ratio, b0)

# F1: radial moments r=1, N=2, with the constant mass-shell factor absorbed.
k = 1.5 + z/2
M = np.array([k**j for j in range(1, 5)])
target = np.array([0, -1j, 0, 0])
weights = np.linalg.lstsq(M, target, rcond=None)[0]
assert np.max(abs(M @ weights - target)) < 1e-11
errors = [abs(weights @ (k * np.exp(1j*h*k)) / h - 1) for h in (.1, .05)]
assert 7.9 < errors[0] / errors[1] < 8.1
# F3: scalar spectral form of the tensor bound.
u, v = np.meshgrid(1+z, 1+z)
gap = (u*v + (2-u)*(2-v))/2 - np.sqrt(u*(2-u)*v*(2-v))
assert gap.min() > -1e-14
print("F  cubic remainder ratio, least tensor gap", errors[0]/errors[1], gap.min())

# G2: exact Pareto tail and second moment below the truncation, q=3 and 4.
for q in (3, 4):
    L, c = 12., .5
    U = L + log(c*sqrt(L))
    p = exp(-q*U)
    assert abs(integrate(lambda t: q*np.exp(-q*t), 0, U) + p - 1) < 1e-12
    truncated = integrate(lambda t: q*np.exp((2-q)*t), 0, U)
    assert abs(truncated - q*(1-exp((2-q)*U))/(q-2)) < 1e-12

# G3–G4: normalized sine moments, and one nonzero truncated moment (sigma=1).
def moment(j, end):
    return integrate(lambda y: np.exp(-y*y/2)*np.sin(2*pi*(y+j)), -10, end)


full = max(abs(moment(j, 10)) for j in range(9))
cut = moment(8, log(.25*8))
assert full < 1e-11 and abs(cut) > .01
print("G  Pareto checks passed, full and truncated sine integrals", full, cut)

# H3: model radial spectral density k on (0,1), integrated in log momentum.
for beta in (1., 2., 3.):
    L = 18.
    x = exp(-L)
    integral = integrate(lambda t: np.exp((beta-2)*t), 0, L)
    c = x**(beta/2)/(2*sqrt(integral))
    norm2 = integrate(lambda t: c*c*np.exp((2*beta-2)*t), 0, L)
    energy = integrate(lambda t: c*c*np.exp((beta-2)*t), 0, L)
    scale = [sqrt(x), x*sqrt(L), x][int(beta)-1]
    assert norm2 <= .25 and abs(energy/x**beta - .25) < 1e-12
    assert abs(2*c*integral/scale - 1) < 1e-7
    print("H  beta, norm squared, rescaled overlap", beta, norm2, 2*c*integral/scale)
