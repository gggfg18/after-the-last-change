"""Finite checks of I3-I8. Radial estimates are samples, not proofs of extension."""
from math import comb, cos, exp, factorial, pi, sin, sqrt

import numpy as np
from numpy.polynomial import Polynomial as Poly
from scipy.integrate import quad
from scipy.special import zeta


def integral(f, a=0., b=1.):
    return quad(f, a, b, epsabs=2e-11, epsrel=2e-11, limit=160)[0]


def slope():
    # u = 1/a = sin(theta) in the E4 first integral.
    B = integral(lambda t: 2 / sqrt(3 - sin(t)**2 - sin(t)**4), 0., pi / 2)
    assert pi / sqrt(3) < B < pi
    lam = .03
    total = lam * pi**2 / 6
    for k in (2, 4, 6):
        l = k // 2
        # h=1-y4. The exact maximum of l*h^(l-1)*sqrt(h*(2-h)).
        h = 2 - 1 / l
        peak = l * h**(l - 1) * sqrt(h * (2 - h))
        angles = np.linspace(0., pi, 50001)
        observed = np.max(l * (1 - np.cos(angles))**(l - 1) * np.sin(angles))
        assert abs(observed - peak) < 1.e-7
        assert total * 2**l < B and total * peak < 1
    print("I3 B=%.8f max sampled k=6 height=%.6f slope=%.6f" %
          (B, total * 2**l, total * observed))


def bump(x):
    return exp(-1 / (x * (1 - x))) if 0 < x < 1 else 0.


AREA = integral(bump)
D = Poly([0, 1, -1])
# rho^(l) = rho P_l / D^(2l), D=x(1-x).
P = [Poly([1])]
for degree in range(6):
    P.append(D**2 * P[-1].deriv() + D.deriv() * (1 - 2 * degree * D) * P[-1])


def rho(order, x):
    w = bump(x)
    return w / AREA * P[order](x) / (x * (1 - x))**(2 * order) if w else 0.


def radial(k, j, phase=.41):
    # At v=0, t=-log r. Check r^(l-k) d^l[U-Mb]/dr^l using D0=r*d/dr.
    # Expand b/r^k via the convergent Catalan series of 1/(1+sqrt(1-r^2)).
    r = exp(-2 * j - phase)
    cat = Poly([comb(2*n, n) / (n+1) / 2 / 4**n for n in range(14)])
    coeffs = (cat**(k // 2)).coef
    bd = [sum(c * r**(2*n) * (k + 2*n)**i for n, c in enumerate(coeffs))
          for i in range(k+1)]
    assert abs(bd[0] - (1 + sqrt(1 - r*r))**(-k//2)) < 1.e-14
    d = .03 / (j + 1)**2
    wd = [-.03 * zeta(2, j+2) - d * integral(lambda x: rho(0, x), phase, 1.)]
    wd += [(-1)**i * d * rho(i-1, phase) for i in range(1, k+1)]
    residual = [sum(comb(i, a) * bd[a] * wd[i-a] for a in range(i+1))
                for i in range(k+1)]
    poly = Poly([1])
    scaled = []
    for i in range(k+1):
        scaled.append(abs(np.dot(poly.coef, residual[:i+1])))
        poly *= Poly([-i, 1])
    return max(scaled)


def smoothness():
    for k in (2, 4, 6):
        errors = [radial(k, j) for j in (2, 8, 32, 80)]
        assert all(a > b for a, b in zip(errors, errors[1:]))
        print("I4 k=%d scaled radial jets" % k, *(f"{v:.4e}" for v in errors))
    # At a transverse north-pole crossing y4=1-x^2, b=x^k exactly.
    # The flat replacement exp(-1/x^2) absorbs each tested loss x^(-l).
    for loss in range(13):
        values = [-1 / x**2 - loss*np.log(x) for x in (.2, .1, .05)]
        assert values[0] > values[1] > values[2]


def taylor():
    # A transverse path (x sqrt(2-x^2),0,0,1-x^2) and uneven subintervals.
    # In u=(x-x_next)/w, R_j / (-d_j x_j^k) = g(u)*integral_0^u rho,
    # g(u)=(1-ratio+ratio*u)^k. Evaluate the integral Taylor remainder directly.
    worst = 0.
    for k, m in ((2, 2), (2, 3), (4, 4)):
        for ratio in (.013, .24, .88):
            g = Poly([1-ratio, ratio])**k
            derivs = [g.deriv(i) for i in range(k+1)]

            def remainder(u):
                high = sum(comb(m+1, i) * derivs[i](u) * rho(m-i, u)
                           for i in range(k+1))
                return (1-u)**m * high / factorial(m)

            val = integral(remainder)
            worst = max(worst, abs(val - 1))
        # Validate the telescoping bound before and after a change of length unit.
        alpha = k / (m+1)
        for length in (.02, 1., 13.):
            xx = length * np.cumprod([1.] + [.99, .17, .75, .41]*35)
            weights = (xx[:-1]-xx[1:]) / xx[:-1]**alpha
            assert sum(weights) <= (xx[0]**(1-alpha)-xx[-1]**(1-alpha))/(1-alpha)
    assert worst < 2.e-8
    print("I5-I7 transverse Taylor remainder max error %.3e" % worst)


def stretch():
    # Taylor lower obstruction for d_j=j^-2 and m=2; F6 positive comparison.
    values = [sum(np.arange(1., n+1)**(-2/3)) for n in (64, 512, 4096)]
    assert values[2] > 2*values[1] > 4*values[0]
    # d_j=j^-6, w_j=j^-3/2, m=2. Highest rescaled derivative decays as j^-3/2.
    j = np.array([4., 16., 64., 256.])
    widths = j**(-1.5)
    gains = j**(-6) / widths**3
    assert np.allclose(gains, j**(-1.5))
    assert abs(integral(lambda x: rho(0, x)) - 1) < 1.e-11
    print("I8 j^-2 cube-root partial sums", *(f"{v:.4f}" for v in values),
          "j^-6 last scaled gain %.4e" % gains[-1])


if __name__ == "__main__":
    slope()
    smoothness()
    taylor()
    stretch()
