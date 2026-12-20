"""Finite checks for E2--5. Not a test of all limits or all reparametrizations.

E4 is evaluated with rational ratios and independently checked numerical inverses.
E3 uses exact rational arithmetic on a finite trace of a compatible family.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import exp, erfc, sqrt, pi

from scipy.integrate import quad
from scipy.optimize import brentq


def f(t):
    if t <= 0:
        return 0.0
    return t*exp(-1/(t*t)) - sqrt(pi)*erfc(1/t)


def check_reversal():
    # f(values[i]) / f(1), in the order alpha, beta, synchronized alpha and beta.
    a = Q(1, 16)
    levels = a, 2*a, 4*a, a/2
    assert 8*a < 1
    assert (levels[1] - levels[0])*(levels[3] - levels[2]) < 0
    values = []
    for r in levels:
        target = float(r) * f(1.)
        t = brentq(lambda x: f(x)-target, 0., 1., xtol=1e-14)
        independent = quad(lambda x: exp(-1/(x*x)), 0., t, epsabs=1e-14)[0]
        assert abs(independent-target) < 1e-13
        values.append(t)
    alpha, beta, u, v = values
    assert 0 < v < alpha < beta < u < 1
    # Shrink the E4 points towards the pole along axis 2 and axis 1.
    for j in range(2, 26):
        x = Q(1, 2**j)
        h1 = x*x
        for h2, i, k in [(h1/4, 0, 2), (4*h1, 1, 3)]:
            assert h1*levels[i] == h2*levels[k] > 0
            assert abs(f(values[i]) - float(h2/h1)*f(values[k])) < 1e-13
    # The mean labels and their half differences violate the slope bound.
    t0, t1 = (alpha+u)/2, (beta+v)/2
    z0, z1 = (alpha-u)/2, (beta-v)/2
    assert abs(z1-z0) > abs(t1-t0)
    print('E4: 48 rational height pairs, reversed limits (%.6f, %.6f), (%.6f, %.6f)'
          % (alpha, u, beta, v))


def check_extension():
    # A unit great-circle arc, y the arclength. Two plateau ends 1 +/- c(y).
    # The positive sides use f(t-b_i(y)) with a common f. Their paired
    # labels t_1,t_2 then have mean tau>=1 and half difference c(y).
    points = [Q(i, 8) for i in range(9)]
    times = [Q(i, 8) for i in range(17)]

    def c(y):
        return (y-Q(1, 2))/2

    data = [(t, y, 0 if t == 0 else c(y)) for t, y in product(times, points)
            if t == 0 or t >= 1]
    pairs = [(abs(y-x), abs(z-u)-abs(t-v)) for (t, y, z), (v, x, u) in combinations(data, 2)]

    def w0(r):
        return max([Q(0)] + [d for rho, d in pairs if rho <= r])

    assert w0(0) == 0
    grid = [Q(0), Q(1, 16), Q(1, 8), Q(1, 4), Q(1, 2), Q(1)]
    vals = [Q(0)] + [w0(min(2*r, 1)) for r in grid[1:]]

    def w(r):
        for i, (a, b) in enumerate(zip(grid, grid[1:])):
            if a <= r <= b:
                return vals[i]+(r-a)*(vals[i+1]-vals[i])/(b-a)
        raise ValueError(r)

    cost = {d: w(d) for d in points}
    assert all(cost[d] >= w0(d) for d in points)
    assert all(d <= cost[rho] for rho, d in pairs)

    def extend(t, y):
        return min(z+abs(t-v)+cost[abs(y-x)] for v, x, z in data)

    z = {(t, y): extend(t, y) for t, y in product(times, points)}
    assert all(z[t, y] == u for t, y, u in data)
    for y in points:
        b1, b2 = 1+c(y), 1-c(y)
        labels = []
        for t in times:
            t1, t2 = t+z[t, y], t-z[t, y]
            assert t1+t2 == 2*t
            if t <= 1:
                assert 0 <= t1 <= b1 and 0 <= t2 <= b2
            else:
                assert t1-b1 == t2-b2 == t-1
            labels.append((t1, t2))
        assert all(p <= r and q <= s for (p, q), (r, s) in combinations(labels, 2))
        assert all(abs(z[t, y]-z[v, y]) <= v-t for t, v in combinations(times, 2))
    print('E3: %d paired data, %d rational interpolation sites, slope and order verified'
          % (len(data), len(z)))


if __name__ == '__main__':
    check_reversal()
    check_extension()
