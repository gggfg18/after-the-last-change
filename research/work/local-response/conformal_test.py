"""Exact local checks for KG relabelling and the two FLRW comparisons.

Only the standard library is needed. Signature (-+++), P=Box-m^2-xi*R.
We verify algebraic identities, not global well-posedness or implementability.
"""

from fractions import Fraction
from math import asinh, exp


class Laurent:
    """Sparse rational Laurent polynomials in named variables."""

    def __init__(self, terms):
        self.terms = {k: Fraction(c) for k, c in terms.items() if c}

    @staticmethod
    def lift(x):
        return x if isinstance(x, Laurent) else Laurent({(): x})

    def __add__(self, other):
        result = self.terms.copy()
        for key, val in self.lift(other).terms.items():
            result[key] = result.get(key, 0) + val
        return Laurent(result)

    __radd__ = __add__

    def __neg__(self):
        return Laurent({k: -v for k, v in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        result = {}
        for left, a in self.terms.items():
            for right, b in self.lift(other).terms.items():
                powers = dict(left)
                for name, order in right:
                    powers[name] = powers.get(name, 0) + order
                key = tuple(sorted((k, v) for k, v in powers.items() if v))
                result[key] = result.get(key, 0) + a * b
        return Laurent(result)

    __rmul__ = __mul__

    def __pow__(self, n):
        if len(self.terms) == 1:
            ((powers, coefficient),) = self.terms.items()
            return Laurent({tuple((k, i * n) for k, i in powers if n): coefficient**n})
        if n < 0:
            raise ValueError("negative exponent requires a monomial")
        value = self.lift(1)
        for _ in range(n):
            value *= self
        return value

    def derivative(self, velocities):
        result = self.lift(0)
        for powers, c in self.terms.items():
            term = Laurent({powers: c})
            for name, order in powers:
                if name in velocities:
                    result += order * term * var(name)**-1 * velocities[name]
        return result


def var(name):
    return Laurent({((name, 1),): 1})


def check(a, b):
    remainder = Laurent.lift(a - b).terms
    if remainder:
        raise AssertionError(remainder)


def normal_coordinates():
    """Contract the curvature difference directly, keeping arbitrary two-jets."""
    w, phi, m2, xi, scalar = map(var, ["w", "u", "M", "xi", "R"])
    indices, signs = range(4), (-1, 1, 1, 1)
    partial = []
    for i in indices:
        velocities = {}
        for name in ("w", "u"):
            velocities[name] = var(f"{name}{i}")
            for j in indices:
                velocities[f"{name}{j}"] = var(f"{name}{min(i,j)}{max(i,j)}")
        partial.append(velocities)

    def d(field, i):
        return field.derivative(partial[i])

    def box(field):
        return sum(signs[i] * d(d(field, i), i) for i in indices)

    # Difference of Levi-Civita connections, with first derivatives of g zero at p.
    def c(a, b, k):
        return w**-1 * ((a == b) * d(w, k) + (a == k) * d(w, b)
                        - (b == k) * signs[b] * signs[a] * d(w, a))

    delta_r = sum(signs[b] * (
        d(c(a, b, b), a) - d(c(a, a, b), b) +
        sum(c(a, a, j) * c(j, b, b) - c(a, b, j) * c(j, a, b) for j in indices))
        for a in indices for b in indices)
    scaled_r = (scalar + delta_r) * w**-2
    check(w**2 * scaled_r, scalar - 6 * box(w) * w**-1)

    def transformed(field):
        contracted = sum(signs[b] * c(a, b, b) * d(field, a)
                         for a in indices for b in indices)
        return w**-2 * (box(field) - contracted) - (m2 + xi * scaled_r) * field

    original = box(phi) - (m2 + xi * scalar) * phi
    condition = (1 - 6 * xi) * box(w) + m2 * (w**2 - 1) * w
    check(w**3 * transformed(phi * w**-1) - original, -phi * condition * w**-1)
    # If the condition vanishes, P' (u/w) dV' = w P(u) dV.
    # Thus the two source-density arguments of the primed kernel each gain w.
    check(w**4 * transformed(phi * w**-1), w * original - phi * condition)
    # The leading field-field bracket transforms by N'/sqrt(h') = w^-2 N/sqrt(h).
    lapse, root_h, gain = map(var, ["N", "root_h", "gain"])
    check(gain**2 * w * lapse * (w**3 * root_h)**-1,
          gain**2 * w**-2 * lapse * root_h**-1)
    print("4D arbitrary jets: Ricci contraction, KG defect, source weights and CCR scale exact")


def common_past():
    """Prescribed backgrounds, not two developments of identical Einstein data."""
    # t<=0: w=1. For t>0 let z=exp(-1/t), p=t^2 z and w=exp(-p).
    t, z, w = map(var, ["t", "z", "w"])
    p = t**2 * z
    velocities = {"t": 1, "z": z * t**-2}
    dp = p.derivative(velocities)
    ddp = dp.derivative(velocities)
    check(dp, (2 * t + 1) * z)
    check(ddp, (2 + 2 * t**-1 + t**-2) * z)
    velocities["w"] = -dp * w
    ddw = w.derivative(velocities).derivative(velocities)
    check(6 * ddw * w**-3, 6 * (dp**2 - ddp) * w**-2)
    check(-(1 - 6 * Fraction(1, 6)) * ddw + 0 * (w**2 - 1) * w, 0)
    # For t>=2: 1>=z>=1-1/t>=1/2. Thus p>=t, dp>=5/2, ddp<=13/4.
    lower = Fraction(5, 2)**2 - Fraction(13, 4)
    check(lower, 3)
    print(f"Common past, conformal massless probe: tau <= 2+exp(-2) = {2+exp(-2):.9f}"
          f" vs infinity, R >= {6*lower} exp(2t) for t>=2")


def dual_radiation():
    """H_Lambda=1. The two branches have opposite initial extrinsic curvature."""
    a, m2, xi, k2 = map(var, ["a", "M", "xi", "k2"])
    b, w = a**-1, a**-2
    v2 = 1 + a**4  # (da/deta)^2

    def da(poly):
        return poly.derivative({"a": 1})

    def dd(poly):
        return v2 * da(da(poly)) + Fraction(1, 2) * da(v2) * da(poly)

    def box(poly):
        return -a**-2 * (dd(poly) + 2 * a**-1 * v2 * da(poly))

    mu = m2 + 12 * xi - 2
    for scale in (a, b):
        check(v2 * da(scale)**2, 1 + scale**4)
        check(6 * dd(scale) * scale**-3, 12)
        h2 = v2 * da(scale)**2 * scale**-4
        acceleration = dd(scale) * scale**-3 - h2
        check(12 * (acceleration**2 + h2**2), 24 * (1 + scale**-8))
        check(k2 + m2 * scale**2 + (6 * xi - 1) * dd(scale) * scale**-1,
              k2 + mu * scale**2)
        # Derivative of asinh(scale^2)/2 squared, with 1+scale^4 cleared.
        check((scale * da(scale))**2 * v2, (1 + scale**4) * scale**2)
    check(w * a, b)
    check(box(w), 2 * (w - w**3))
    check((1 - 6 * xi) * box(w) + m2 * (w**2 - 1) * w, mu * (w**2 - 1) * w)
    # F(r)=r^(3/4)/(1+r), r=scale^-4. Compare phase rates after clearing denominators.
    check(a**-2 * (1 + b**-4), b**-2 * (1 + a**-4))
    check(a**-2 * (1 + a**4), a**2 * (1 + a**-4))
    print(f"S22-S25: reciprocal branches, R=12, K=24(1+a^-8), tau_-={asinh(1)/2:.9f}"
          " vs infinity, common phase, all-mode KG matching iff m^2+12xi-2=0")


if __name__ == "__main__":
    normal_coordinates()
    common_past()
    dual_radiation()
