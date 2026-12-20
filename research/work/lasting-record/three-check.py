"""I4. Exact checks of the bounds, followed by numerical examples."""

from fractions import Fraction as F
from math import sqrt, tanh

from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def verify_bounds():
    """Use rational enclosures only, including for the square roots and exp."""
    end = F(".03")
    root_lo = F("1.414")
    assert root_lo**2 < 2
    bmax = F("1.093")
    assert F("1.045") ** 2 < bmax
    zlo, zhi = F(".9988"), F("1.0012")
    assert (zlo / zhi) ** 2 / bmax > F(".89")
    assert (zhi / zlo) ** 2 * bmax < F("1.12")
    assert 4 * zhi / (3 * zlo) < F("1.4")
    assert F(".56") / F(".89") < F(".63")
    assert F(".13") / F("1.13") < F(".116")
    assert F(".63") - F(".5") < F(".2")
    assert F(".5") / bmax - F(".5") * bmax > -F(".2")

    mean_hi = (bmax + 1 / bmax) / 2
    half_range = (bmax - 1 / bmax) / 2
    assert 1 - F(".116") * half_range > F(".989")
    assert mean_hi < F("1.005")
    assert F("1.005") ** 2 * mean_hi < F("1.009") ** 2
    # exp(x) <= 1/(1-x) for 0 <= x < 1.
    exponent = F("2.8") * end**2 / 2
    assert 0 < exponent < 1 and 1 / (1 - exponent) < F("1.002")
    correction = F("2.8") * end * F(".2") / (2 * root_lo)
    assert correction < F(".006")
    assert F(".989") - correction > F(".983")
    assert (F("1.009") + correction) * F("1.002") < F("1.018")
    assert F(".983") / F("1.002") > F(".98")
    assert F("1.018") < F("1.02")

    def absolute_integral(s):
        return F(1, 3) - s / 2 + s**3 / 3

    assert max(absolute_integral(F(0)), absolute_integral(F(1))) == F(1, 3)
    center = F(2, 3)
    first_radius = 2 * F(".02") / 3
    assert F(".653") <= center - first_radius
    assert center + first_radius <= F(".68")
    assert max(absolute_integral(s) for s in (F(".653"), F(".68"))) < F(".10")
    assert 2 * F(".02") * F(".10") == F(".004")
    assert F(".66") < center - F(".004") < center + F(".004") < F(".68")

    # The positive and negative signs in the two Riccati equations.
    hh = 2 * (F("1.4") * end) ** 2
    for sign in (-1, 1):
        assert F(".989") + min(0, sign * hh) > F(".985")
        assert F("1.005") + max(0, sign * hh) < F("1.01")
    assert F(".985") * F(".98") > F(".96")
    assert F("1.002") * F("1.01") * F("1.02") < F("1.04")
    assert F(1, 4) - 2 * F(1, 5) + F(1, 6) == F(1, 60)
    assert F(1, 4) - F(1, 5) == F(1, 20)
    assert F(1, 5) - F(1, 6) == center / 20
    lower = F(".96") * F(".66") ** 5 / 60
    upper = (F(".004") + F(".04") * F(".68")) / 20
    assert lower > F(".0019") > upper == F(".00156")
    print("I4 rational checks passed. J(T) lower and J(d) upper after scaling:",
          float(lower), float(upper))


def paired_curves(d, sign):
    """Integrate at x=t/d, with H=h/d and U=f/d**2, directly from x=0."""
    def solve(m):
        def rhs(x, state):
            b, h1, h2, _, _ = state
            db = 2 * d * b * sqrt(b + 1 / b)
            if x == 0:
                return (db, m / 3, 0.5 / 3, 0, 0)
            return (db,
                    m / b + sign * d**2 * h1**2 - 2 * h1 / x,
                    0.5 * b + sign * d**2 * h2**2 - 2 * h2 / x,
                    h1, h2)

        solution = solve_ivp(rhs, (0.0, 1.0), (1.0, 0.0, 0.0, 0.0, 0.0),
                             method="DOP853", rtol=1e-13, atol=1e-16,
                             max_step=0.02, dense_output=True)
        assert solution.success, solution.message
        return solution.sol

    def endpoint(m):
        _, _, _, u1, u2 = solve(m)(1)
        return u1 - u2

    m = brentq(endpoint, 0.5, 0.63, xtol=1e-15)
    curve = solve(m)

    def derivative(x):
        _, h1, h2, _, _ = curve(x)
        return d * (h1 - h2)

    def g(x):
        _, _, _, u1, u2 = curve(x)
        return d**2 * (u1 - u2)

    s = brentq(derivative, 0.1, 1.0, xtol=1e-14)
    assert abs(s - 2 / 3) < 0.004
    assert abs(g(1)) < 1e-14 * d**2
    assert derivative(0.5) > 0 > derivative(0.8)
    return m, s, g


def examples():
    print("d, T/d, sign + peak/d, delta_-, delta_+, j(T)/(C D d^5)")
    for d in (0.03, 0.02, 0.01, 0.005):
        mm, sm, gm = paired_curves(d, -1)
        mp, sp, gp = paired_curves(d, 1)
        c = sqrt(2) * (mm + 0.5) / 2
        scale = (mm + mp + 1) / 3
        margin = (gp(sm) - gm(sm)) / (c * scale * d**5)
        assert margin > 0.0019 - 0.00156
        assert gp(sp) + 2e-14 * d**2 >= gp(sm) > gm(sm) > 0
        print(d, sm, sp, tanh(gm(sm) / 4), tanh(gp(sp) / 4), margin)
    print("I4 Riccati examples passed")


if __name__ == "__main__":
    verify_bounds()
    examples()
