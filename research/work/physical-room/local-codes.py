"""C2--C7. Independent numerical checks, Python 3.9+, no third-party packages.

Run python -B local-codes.py. The optional --energy is 2 R E / (hbar c).
Only the certificate uses exact outward inequalities. Other checks use floats.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from math import ceil, cos, exp, fsum, isqrt, log, pi, sin, sqrt
from random import Random


def angle(p, r):
    return max(0.0, sqrt(p * (1.0 - r)) - sqrt((1.0 - p) * r)) ** 2


def log_weight(y, m):
    """Upper bound L_m, not log K itself."""
    if y <= 0 or m < 1 or int(m) != m:
        raise ValueError("y > 0 and positive integer m required")
    a = y / m
    d1 = 2 / (3 * pi) * (y**2 + y**3 / 2)
    d2 = 2 / (3 * pi) * min(y**4 / 3, y**3 / 2)
    x = sqrt(d1 * (3*a + 2 + sqrt(3)*a))
    z = sqrt(d2 * (6*a + 7) * (1 + sqrt(3)*a))
    j1 = m**1.5 * exp(3*a) * (x + z)
    j2 = 2*d1 + 7*d2
    return 4*sqrt(2)*j1 + 16*j2


def sqrt_upper(u, denominator=10**12):
    """Ceiling to the next rational grid point, including perfect squares."""
    u = Q(u)
    squared = u * denominator**2
    lo = isqrt(squared.numerator // squared.denominator)
    result = Q(lo + 1, denominator)
    assert result**2 >= u
    return result


def exp_upper(u):
    """exp(u) <= sum u^n = 1/(1-u) on 0 <= u < 1."""
    assert Q(0) <= u < Q(1)
    return 1 / (1 - u)


def certificate():
    # C4, pi > 3, m=1. Every expression on the right is monotone.
    y = Q(1, 100)
    d1 = Q(2, 9) * (y**2 + y**3 / 2)
    d2 = Q(2, 9) * y**4 / 3
    x = sqrt_upper(d1 * (3*y + 2 + sqrt_upper(3)*y))
    z = sqrt_upper(d2 * (6*y + 7) * (1 + sqrt_upper(3)*y))
    j1 = exp_upper(3*y) * (x + z)
    j2 = 2*d1 + 7*d2
    upper_l = 4*sqrt_upper(2)*j1 + 16*j2
    upper_k = exp_upper(upper_l)
    p, r = Q(9, 10), Q(1, 10)
    # Here 1-r=p and 1-p=r, so G(p,r)=(p-r)^2 exactly.
    lower_g = (p-r)**2
    assert lower_g == Q(16, 25)
    assert upper_k < Q(11, 10)
    assert upper_k / lower_g < Q(55, 32) < 2
    print("C4 exact certificate   exp(L) < 11/10, M < 55/32 < 2")
    print(f"  outward upper bound on exp(L), rounded for display {float(upper_k):.9f}")


def angle_check():
    rng = Random(18231)
    for _ in range(2000):
        count = rng.randrange(2, 21)
        # Each state is a superposition of a low and high vector. The
        # correct-effect vector is oriented toward the high component.
        data = []
        for _ in range(count):
            theta = (pi/2)*rng.random()
            phi = (pi/2-theta)*rng.random()
            p, t, q = sin(phi+theta)**2, sin(theta)**2, sin(phi)**2
            assert abs(angle(p, t)-q) < 2e-12
            data.append((p, t, q))
        p, t, q = (fsum(col)/count for col in zip(*data))
        assert angle(p, t) <= q + 2e-13
        if q < p:
            assert angle(p, q) <= t + 2e-13
    print("C3 angle and convexity   2000 heterogeneous ensembles passed")


def compact_example():
    n = 10_000
    h = fsum(1.0/j for j in range(1, n+1))
    assert log(n+1) <= h <= 1 + log(n)
    print(f"C2 compact example   M={n}, sum={h:.7f}, success={h/n:.7g}")


def orbit_check():
    # Delta=1, omega in (2,4). Put the compact bump at omega=3.
    def bump_sq(u):
        return exp(-2/(1-u*u)) if abs(u) < 1 else 0.0

    bins = 1024
    labels = 32
    weights = []
    for i in range(2*bins):
        k = 2 + (i+0.5)/bins
        x = k-3
        denom = fsum(bump_sq(x+j) for j in range(-2, 3))
        weights.append((k, bump_sq(x)/denom/bins))
    err = 0.0
    for n in range(labels):
        real = fsum(w*cos(2*pi*k*n) for k, w in weights)
        imag = fsum(w*sin(2*pi*k*n) for k, w in weights)
        err = max(err, abs(complex(real-(n == 0), imag)))
    assert err < 1e-12
    # Elementary Gaussian Weyl integral constant in C7.
    assert (1+sqrt(2))*sqrt(2*pi) + 4 < 11
    print(f"C7 periodic spectrum   {labels} labels, discrete Gram error={err:.3g}")


def numerical_scan(e, p):
    """A single valid choice of cutoff and m suffices. Not a global optimizer."""
    if not (0 < p <= 1 and 0 < e <= 1e10):
        raise ValueError("expected 0 < success <= 1, 0 < energy <= 1e10")
    bounds = []
    for n in range(1, 241):
        r = p*n/241
        y = e/r
        for scale in (1, 2, 3, 4):
            m = max(1, ceil(y*scale))
            log_m = log_weight(y, m) - log(angle(p, r))
            bounds.append((log_m, y, m))
    value, y, m = min(bounds)
    print(f"C4 floating scan   2RE/(hbar c)={e:g}, p={p:g}, y={y:.8g}, m={m}")
    print(f"  upper bound on ln M, rounded for display {value:.9g}")


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--energy", type=float, default=0.001)
    cli.add_argument("--success", type=float, default=0.9)
    args = cli.parse_args()
    certificate()
    angle_check()
    compact_example()
    orbit_check()
    numerical_scan(args.energy, args.success)
