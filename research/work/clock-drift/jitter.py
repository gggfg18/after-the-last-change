"""J. Exact arithmetic for proof margins, then an independent ODE calculation."""

from fractions import Fraction as F
from math import atanh, sqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, root


def check_proof():
    d, e, eta, rho = map(F, (".03", ".0045", ".0000002", ".0128"))
    a, b, x, y = map(F, (".65", ".79", ".37", ".82"))
    sqrt2_lo, sqrt2_hi = F("1.414"), F("1.415")
    assert sqrt2_lo**2 < 2 < sqrt2_hi**2
    assert e * d**3 < eta and 4 * e / sqrt2_lo < rho
    # Better upper bound than 1.415, needed to see C < .8.
    assert F("1.4143")**2 > 2 and F("1.4143") * F("1.13") / 2 < F(".8")
    assert F(".13") / 3 > F("1.018") * F(".8") * d
    assert F(".983") / F("1.002") - F("2.8") * d**2 * F("1.02") > F(".977")
    assert F("1.018") + F("2.8") * d**2 * F("1.02") < F("1.023")

    # H = log t + log n, n = b + 1/b, b = a_+**2.
    bmax = F("1.093")
    nmax = bmax + 1 / bmax
    assert F("1.42")**2 > nmax
    assert 2 * nmax + 4 < F("8.1")
    assert 2 * 2 * F("1.42") * (bmax - 1 / bmax) < F("1.1")
    assert 2 * bmax + 2 * F("1.4") + (F("1.4") * d)**2 < 5
    assert d * (4 * bmax * F("1.42") + 2 * F("1.4") * d * 5) + 10 + F("2.8") < 14
    assert d**2 * F("9.5") < F(".01")
    assert d**2 * F("13.1") < F(".013")
    assert d**3 * (F("1.1") + 14 / (F(".549") * d)) < F(".025")
    assert 1 / (1 - (eta / F(".28"))**2) < F("1.000001")
    half = F(".55")
    for t in (x, half):
        assert F(".98") * t**3 * (a - t) > rho * F("1.013001")
    assert F("1.02") * (b - half) - F(".977") * half < -F(".16")
    assert rho * (2 * half / (half**2 - eta**2)**2 + F(".025")) < F(".16")
    for s in (a, b):
        assert F(".02") * (F(1, 3) - s / 2 + s**3 / 3) < F(".0022")
    assert a / 2 - F(1, 3) + F(".0022") < 0
    t = F(".28")
    assert F("1.000001") / t + F(".01") < 1 / t + F(".011")
    assert b * (1 - t**2) / 2 - (1 - t**3) / 3 - F(".0022") > rho * (1 / t - 1 + F(".011"))
    assert F(".98") * y**3 * (y - b) > rho * F("1.013001")
    assert rho * F("1.013001") / (F(".98") * a**3) < F(".05")

    # Bounds for the weights and the sign comparison.
    assert 2 * sqrt2_lo * F(".75") * F(".89") / F("1.12") - F("5.6") * d > F("1.4")
    assert 2 * F("1.42") + F("5.6") * d < F("3.1")
    ratio = 1 - F("3.1") * d
    assert ratio == F(".907") and a**2 - x**2 > F(".285")
    for alpha in (F(".285"), y**2):
        assert alpha * (1 - alpha) * ratio * F("1.4") * (1 - x**2) / 4 > F(".05")
    assert y**2 / (y**2 + ratio * (1 - y**2)) < F(".695")
    assert 8 * (1 + eta) / ((1 - x**2) * ratio) < 11
    assert 11 * e * d**2 < F(".0001")
    assert F("1.04") * (b * x**4 / 20 - x**5 / 30) < F(".00054")
    assert F("1.04") * y**2 * F(".05")**3 / 6 < F(".00002")
    assert (F(".04") / 20)**2 * (F(2, 63) + (b - F(2, 3))**2) < F(".00045")**2
    assert F(".96") * a**5 / 60 - F(".00002") > F(".00054")
    assert F(".96") * b**4 / 12 < F(".70") / 20
    assert F(".96") * b**5 / 60 - F(".00002") > (
        F(".30") * F(".00054") + F(".70") * (b / 20 - F(1, 30) + F(".00045")))
    assert 1 / F(".649") + F("9.5") * d**2 < 2
    assert F(".89") * (1 - y**2) / 6 - 8 * e * d > F(".04")
    assert F(".8") * F("1.02") * b**3 / 6 < F(".07")

    # Rational brackets for z, u, v and the root b_0 in J5.
    zl, zh = F(".35639395"), F(".35639397")
    assert (4 - zl**2)**2 > 15 > (4 - zh**2)**2
    ul = 4 * (1 + zl + zl**2) / (3 * (1 + zh))
    uh = 4 * (1 + zh + zh**2) / (3 * (1 + zl))
    vl, vh = 4 * zl**2 / (1 + zh), 4 * zh**2 / (1 + zl)
    cl, ch = 3 - 2 * uh, 3 - 2 * ul
    bl, bh = F(".790149"), F(".790151")
    assert cl > 0 and -ul + 3 * vh * F(".80")**2 < 0
    assert 1 - uh * bl + vl * bl**3 - ch * bl**4 > 0
    assert 1 - ul * bh + vh * bh**3 - cl * bh**4 < 0
    assert F("1.023") * ch * bh**4 / 3 < 2 * e / F(".8")
    print("J3-J5 rational bounds passed")


def check_polynomial():
    z = sqrt(4 - sqrt(15))
    u = 4 * (1 + z + z**2) / (3 * (1 + z))
    v = 4 * z**2 / (1 + z)
    c = 3 - 2 * u
    b = brentq(lambda t: 1 - u * t + v * t**3 - c * t**4, 0.79, 0.80, xtol=1e-15)
    x = z * b
    p = c * b**4
    for t, sign in ((x, 1), (b, -1), (1, 1)):
        assert abs(t**4 - u * b * t**3 + v * b**3 * t - sign * p) < 1e-14
        if t != 1:
            assert abs(4 * t**3 - 3 * u * b * t**2 + v * b**3) < 1e-14
    lam = (1 - b**2) / (1 - x**2)
    assert abs((lam * x**3 + 1 - lam - b**3) / (lam / x + 1 / b + 1 - lam) - p) < 1e-14
    critical = sqrt(2) * p / 12
    print("J5 x, y, P, epsilon leading coefficient:", x, b, p, critical)
    return critical


def profiles(d, variables):
    """Original field equation, with Z=(y(D*x)/D-x)/D**2 to retain precision."""
    scaled_m, _, _, scaled_eps = variables
    eps = scaled_eps * d**4
    length = d - eps
    m, eta = 0.5 + length * scaled_m, eps / length

    def rhs(x, state):
        b, z1, v1, z2, v2 = state
        return (2 * length * b * sqrt(b + 1 / b),
                v1, m / b * (x + length**2 * z1),
                v2, 0.5 * b * (x + length**2 * z2))

    sol = solve_ivp(rhs, (0, 1 + eta), [1, 0, 0, 0, 0], method="DOP853",
                    rtol=1e-13, atol=1e-16, max_step=0.025, dense_output=True)
    assert sol.success, sol.message

    def field(x, first):
        b, z1, v1, z2, v2 = sol.sol(x)
        z, v = (z1, v1) if first else (z2, v2)
        value = np.log1p(length**2 * z / x)
        slope = length**2 * (v - z / x) / (x + length**2 * z)
        return value, slope, b

    def band(x, upper):
        # Compare the values of log n via a factored difference.
        shift = eta if upper else -eta
        f1, v1, b1 = field(x + shift, True)
        f2, v2, b2 = field(x - shift, False)
        n1, n2 = b1 + 1 / b1, b2 + 1 / b2
        dh = 2 * np.arctanh(shift / x) + np.log1p((b1 - b2) * (1 - 1 / (b1 * b2)) / n2)
        derivative = (-2 * shift / (x**2 - shift**2)
                      + 2 * length * ((b1 - 1 / b1) / np.sqrt(n1) - (b2 - 1 / b2) / np.sqrt(n2)))
        return (f1 - f2 + dh) / d**3, (v1 - v2 + derivative) / d**3

    return band


def check_window(d, amplitude):
    twice_log_width = 4 * atanh(amplitude * d**3) / d**3

    def residual(variables):
        _, x, y, _ = variables
        band = profiles(d, variables)
        ux, vx = band(x, True)
        ly, vy = band(y, False)
        ud, _ = band(1, True)
        return np.array([vx, vy, ux - ud, ly - ud - twice_log_width])

    guess = [1.65, 0.28, 0.79, 0.00384] if amplitude == 0 else [1.58, 0.20, 0.74, 0.002]
    result = root(residual, guess, options={"eps": 1e-10, "xtol": 1e-10})
    assert np.max(np.abs(residual(result.x))) < 5e-9, result.message
    scaled_m, x, y, scaled_eps = result.x
    assert 0 < x < 0.37 and 0.65 < y < 0.82 and 0 < scaled_eps < 0.0045
    assert 0.5 < 0.5 + scaled_m * (d - scaled_eps * d**4) < 0.63
    band = profiles(d, result.x)
    grid = np.linspace(0.0001, 1, 10001)
    assert band(grid, True)[0].min() >= band(1, True)[0] - 5e-9
    assert band(grid, False)[0].max() <= band(y, False)[0] + 5e-9
    print(d, amplitude, x, y, scaled_eps, scaled_eps * d**4)
    return scaled_eps


if __name__ == "__main__":
    check_proof()
    leading = check_polynomial()
    print("d, delta/d^3, X/D, Y/D, epsilon*/d^4, epsilon*")
    for window in (0.03, 0.02, 0.01, 0.005):
        value = check_window(window, 0)
        assert abs(value / leading - 1) < 2 * window
        assert 0 < check_window(window, 0.004) < value
    print("J finite-window numerical examples passed")
