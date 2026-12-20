"""Independent numerical checks of selected identities in G and J.

No finite sample establishes regularity, uniqueness or a limiting statement.
"""
from math import exp, log, log1p, sin, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq


def amp(v, y):
    return exp(y * v + .3 * sin(v))


def integral(u, y=None):
    """Scalar integral before G7's substitution, scaled by its common factor."""
    def normalized(r):
        a = 1. if y is None else amp(u * r, y)
        return exp(-(r**-2 - 1) / u**2) * a / u**2
    return quad(normalized, 0., 1., points=[1. - u**2],
                epsabs=1.e-13, epsrel=1.e-13)[0]


def K(u, y=None):
    def transformed(z):
        c = 1. + u*u*z
        a = 1. if y is None else amp(u / sqrt(c), y)
        return .5 * exp(-z) * a / c**1.5
    return quad(transformed, 0., np.inf, epsabs=1.e-13, epsrel=1.e-13)[0]


def conjugacy_error(u, y):
    def equation(x):
        v = u * (1. + u*u*x)
        return (3. * log1p(u*u*x) + (2.*x + u*u*x*x) / (1. + u*u*x)**2
                + log(K(v)) - log(K(u, y)))
    root = brentq(equation, -1.5, 1.5, xtol=1.e-14)
    tau = u * (1. + u*u*root)
    # Compare both original integrals independently, in logarithmic units.
    return abs(3. * log(tau/u) + (u**-2 - tau**-2)
               + log(integral(tau)) - log(integral(u, y)))


pairs = [(u, y) for u in [*np.linspace(-.4, -.05, 10), *np.linspace(.05, .4, 10)]
         for y in np.linspace(-1., 1., 5)]
sub_err = max(abs(K(u, y) - integral(u, y)) for u, y in pairs)
root_err = max(conjugacy_error(u, y) for u, y in pairs)
assert sub_err < 5.e-12 and root_err < 5.e-11
print("G7 | transformed integrals and conjugacy at", len(pairs),
      "points, maximum errors %.3g and %.3g" % (sub_err, root_err))


def F(q):
    if q <= 0.:
        return 0.
    p = exp(-1./q)
    if q <= 1.:
        return p
    if q >= 2.:
        return p + q - 1.
    a, b = exp(-1./(q - 1.)), exp(-1./(2. - q))
    return p + (q - 1.) * a / (a + b)


def T(q, h):
    if q == 0.:
        return 0.
    if q <= 1. and 1. / q + h >= 1.:
        return q / (1. + h*q)
    target = F(q) * exp(-h)
    if target <= exp(-1.):
        return -1. / log(target)
    return brentq(lambda x: F(x) - target, 1., target + 2., xtol=1.e-14)


rng = np.random.default_rng(339)
for q in np.r_[0., 1.e-6, .05, 1., 2., rng.uniform(.01, 5., 251)]:
    h, g = rng.uniform(-2., 2., 2)
    rho = exp(rng.uniform(-2., 2.))
    b = rng.uniform(-3., 3.)
    V = rho * F(q)
    source = b * F(q)
    q2, rho2, b2 = T(q, h), rho * exp(h), b * exp(h)
    assert abs(V - rho2*F(q2)) < 5.e-12
    assert abs(rho2*source - b2*V) < 5.e-12
    assert abs(T(q2, g) - T(q, h + g)) < 5.e-12
    assert abs(T(q2, -h) - q) < 5.e-12
print("J1-2 | 256 density rescalings, compositions and inverses")

# On X0, the vanishing quotient b0 can be checked without subtractive loss.
for u, _ in pairs:
    n = exp(-1./u**2)
    s = u**3*n*integral(u)
    # Test the factorization using a smooth model with a(0)=1, a'(0)=0.
    # Its quadratic coefficient agrees with DG36. No Friedmann ODE assumed.
    delta = s*s/8.
    # (1 - (1+d)^(-6))/d = sum_{k=1}^6 (1+d)^(-k).
    L = sum((1.+delta)**(-k) for k in range(1, 7)) / 8.
    scaled = 1.5 * u**6 * n * K(u)**2 * L
    # Compare using independently evaluated scaled integral, retaining tiny n.
    direct = 1.5 * (u**3 * integral(u))**2 * n * L
    assert scaled > 0. and abs(scaled/direct - 1.) < 1.e-11
    assert abs(T(u*u, .75) / (u*u) - 1./(1.+.75*u*u)) < 2.e-15
print("J4-5 | 100 quotient factorizations and smooth square-root transitions")

# d tau wedge J on a tilted pullback. The coefficient of alpha wedge Sigma_I
# is the determinant obtained by replacing row I of e by alpha.
for j in range(240):
    t = 0. if j % 3 == 0 else (-1.)**j * rng.uniform(.05, 2.)
    tau_t = exp(rng.uniform(-1., 1.))
    d_tau = np.r_[tau_t, rng.normal(size=3)]
    n = exp(-1./t**2) if t else 0.
    a = 1. + t*t/8.
    mat = np.diag([1., a, a, a])
    mat[0] = n * d_tau
    c = sqrt(1.5)
    aux = np.r_[c/a**3, rng.normal(size=3) if t == 0. else np.zeros(3)]
    coeff = 0.
    for i in range(4):
        repl = mat.copy()
        repl[i] = d_tau
        coeff += aux[i] * np.linalg.det(repl)
    assert abs(coeff - c*tau_t) < 1.e-12
    assert abs(coeff / (c*tau_t) - 1.) < 1.e-12
print("J8-9 | 240 inverse density constraints, including 80 rank-three points")
