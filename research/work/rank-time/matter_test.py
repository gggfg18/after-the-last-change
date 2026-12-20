"""D chapter. Symbolic exterior algebra and an independent two-current ODE check."""
from fractions import Fraction
from itertools import permutations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

IND = range(4)
SIGN = (-1, 1, 1, 1)


class Poly:
    """A sparse polynomial over the rationals. Keys are ordered variable names."""
    def __init__(self, value):
        if isinstance(value, dict):
            self.data = {k: v for k, v in value.items() if v}
        elif isinstance(value, str):
            self.data = {(value,): 1}
        elif isinstance(value, Poly):
            self.data = value.data
        else:
            self.data = {(): value} if value else {}

    def __eq__(self, other):
        return self.data == Poly(other).data

    def __add__(self, other):
        d = self.data.copy()
        for k, val in Poly(other).data.items():
            d[k] = d.get(k, 0) + val
        return Poly(d)

    __radd__ = __add__

    def __mul__(self, other):
        d = {}
        for l, a in self.data.items():
            for r, b in Poly(other).data.items():
                k = tuple(sorted(l + r))
                d[k] = d.get(k, 0) + a * b
        return Poly(d)

    __rmul__ = __mul__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, other):
        return self + (-other)


def orientation(p):
    return Fraction((-1)**sum(i > j for m, i in enumerate(p) for j in p[m+1:]))


def add(*forms):
    out = {}
    for form in forms:
        for mon, coeff in form.items():
            out[mon] = out.get(mon, 0) + coeff
    return {mon: c for mon, c in out.items() if c != 0}


def times(k, form):
    return add({mon: k * c for mon, c in form.items()})


def wedge(*forms):
    ans = {(): 1}
    for form in forms:
        out = {}
        for a, c in ans.items():
            for b, d in form.items():
                if not set(a).isdisjoint(b):
                    continue
                sign = (-1)**sum(i > j for i in a for j in b)
                mon = tuple(sorted(a + b))
                out[mon] = out.get(mon, 0) + sign * c * d
        ans = add(out)
    return ans


def check_forms():
    dx = [{(i,): 1} for i in IND]
    e = [{}, *dx[1:]]
    vol = wedge(*dx)
    space = wedge(*e[1:])
    n = [Poly(k) for k in ("n1", "n2", "n3")]
    u = [Poly(k) for k in ("dn1", "dn2", "dn3")]
    q = n[0] * n[1] + n[1] * n[2] + n[2] * n[0]
    conn = {(i, j): {} for i in IND for j in IND}
    deriv = conn.copy()
    for i, j, k in [(1, 2, 3), (2, 3, 1), (3, 1, 2)]:
        for left, right, sign in [(j, k, 1), (k, j, -1)]:
            conn[left, right] = times(sign * n[i - 1], e[i])
            deriv[left, right] = times(sign * u[i - 1], wedge(dx[0], e[i]))
    torsion = [add(*(times(SIGN[j], wedge(conn[i, j], e[j])) for j in IND))
               for i in IND]
    curv = {(i, j): add(deriv[i, j], *(
        times(SIGN[k], wedge(conn[i, k], conn[k, j])) for k in IND))
        for i in IND for j in IND}
    for i, j in permutations(IND, 2):
        assert wedge(e[i], torsion[j]) == wedge(e[j], torsion[i])
    c = add(*(times(SIGN[i], wedge(e[i], torsion[i])) for i in IND))
    assert c == times(-2 * sum(n), space)
    ny = add(*(times(SIGN[i], wedge(torsion[i], torsion[i])) for i in IND),
             *(times(-SIGN[i] * SIGN[j], wedge(e[i], e[j], curv[i, j]))
               for i in IND for j in IND))
    assert ny == times(-2 * sum(u), vol)
    pi = [Poly(k) for k in ("p", "a1", "a2", "a3")]
    grad = [Poly(k) for k in ("f1", "f2", "f3")]
    dphi = add(*(times(grad[i - 1], e[i]) for i in range(1, 4)))
    for i in IND:
        eps = [(j, k, l, orientation((i, j, k, l)))
               for j, k, l in permutations(set(IND) - {i})]
        ei = add(*(times(s / 6, wedge(e[j], e[k], e[l])) for j, k, l, s in eps))
        assert ei == (space if i == 0 else {})
        geo = add(*(times(s / 2, wedge(e[j], curv[k, l])) for j, k, l, s in eps))
        assert geo == (times(-q, space) if i == 0 else {})
        grad_source = add(*(times((s / 2) * pi[l], wedge(e[j], e[k], dphi))
                            for j, k, l, s in eps))
        coeff = sum(a * b for a, b in zip(pi[1:], grad)) if i == 0 else -pi[0] * grad[i - 1]
        assert grad_source == times(coeff, space)
    cov = add(*(times(SIGN[i] * pi[i], e[i]) for i in IND))
    response = add(*(times(SIGN[j] * SIGN[k] * pi[j], wedge(cov, curv[j, k], e[k]))
                     for j in IND for k in IND))
    expected = sum(v * v * (sum(u) - d) for v, d in zip(pi[1:], u))
    assert response == times(expected, vol)
    print("D1-D5 exact forms: sources, torsion, curvature, Nieh-Yan, response OK")


KAPPA, GAMMA, BETA, AMP = 1.2, .8, .5, .5
ZERO = np.zeros(3)
ISO = AMP * np.ones(3) / 3
AXIS = AMP * np.array([1., 0., 0.])
READ = .8 * np.array([0., 0., 1.])
WRITE = [ZERO, ISO, AXIS, ZERO]


def integrate(vertices, v, start=(0., 0.)):
    # Parameter along each straight field-space segment, independent of its speed.
    for n0, n1 in zip(vertices, vertices[1:]):
        step = n1 - n0

        def equation(t, sol):
            n = n0 + t * step
            q = n[0] * n[1] + n[1] * n[2] + n[2] * n[0]
            z = 2 * q / KAPPA
            p, y = sol
            return [-2 * GAMMA * z * np.sum(step),
                    BETA * (z + p**2 + y**2) * (np.sum(step) - v**2 @ step)]

        out = solve_ivp(equation, (0., 1.), start, method="DOP853",
                        rtol=2e-12, atol=2e-14)
        assert out.success
        start = out.y[:, -1]
    return start


def check_currents():
    def v(theta):
        return np.array([np.cos(theta), np.sin(theta), 0.])

    def residual(theta):
        return integrate(WRITE, v(theta))[1]

    lo, hi = residual(0.), residual(np.pi / 2)
    assert lo < 0 < hi
    theta = brentq(residual, 0., np.pi / 2, xtol=1e-14)
    direction = v(theta)
    p, y = integrate(WRITE, direction)
    assert abs(p + 4 * GAMMA * AMP**3 / (9 * KAPPA)) < 2e-13
    assert abs(y) < 2e-13
    print("D6-D7 y endpoints %+.7f %+.7f, theta %.8f, p %.8f, |y|=%.3e" %
          (lo, hi, theta, p, abs(y)))
    saved = integrate([ZERO, READ], direction, (p, y))
    expected = abs(p) * np.tan(BETA * abs(p) * READ[-1])
    assert abs(saved[1] - expected) < 2e-13 and saved[1] > 0
    assert np.linalg.norm(integrate([ZERO, READ], direction)) == 0.
    along = np.array([0., 0., 1.])
    kept = integrate([READ, ZERO], along, saved)
    assert np.linalg.norm(kept - saved) < 2e-13
    state = integrate([ZERO, READ], along, kept)
    state = integrate([READ, ZERO], direction, state)
    state = integrate(WRITE[::-1], direction, state)
    assert np.linalg.norm(state) < 2e-12
    print("D8-D9 y saved %.9f, blank 0, reversal residual %.3e" %
          (saved[1], np.linalg.norm(state)))


if __name__ == "__main__":
    check_forms()
    check_currents()
