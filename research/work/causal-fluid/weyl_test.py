"""Exact coordinate check of the four-dimensional Weyl invariant.

Run with python -B -W error weyl_test.py (SymPy 1.14).  No numerical
substitutions.  Coordinates (s,z,v,phi) use v=cos(theta) on the unit S².
Both F(s,z) and Y(s,z) are arbitrary positive functions in the tensor
calculation.  The fluid equations enter only in check_fluid().
"""
from functools import lru_cache
from pathlib import Path
import sys

try:
    import sympy as sp
except ModuleNotFoundError as exc:
    # An existing copy is bundled with the earlier no-terminal-change work.
    deps = Path(__file__).resolve().parents[1] / "no-terminal-change" / "deps"
    if exc.name != "sympy" or not (deps / "sympy").is_dir():
        raise
    sys.path.insert(0, str(deps))
    import sympy as sp


s, z, v, phi = coords = sp.symbols("s z v phi", real=True)
F, Y = (sp.Function(name, positive=True)(s, z) for name in ("F", "Y"))
a, b = 1-z**2, 1-v**2
gbar = (-Y**2, 1/a, a/b, a*b)
indices = range(4)
pairs = [(i, j) for i in indices for j in indices if i < j]


def equal(left, right, label):
    error = sp.factor(left-right)
    if error != 0:
        raise ArithmeticError(f"{label} residual = {error}")


def curvature(scale):
    """Build the Levi-Civita connection and Riemann tensor of gbar/scale²."""
    g = tuple(c/scale**2 for c in gbar)
    inv = tuple(1/c for c in g)

    @lru_cache(None)
    def gamma(i, j, k):
        val = (g[i].diff(coords[j]) if i == k else 0)
        val += (g[i].diff(coords[k]) if i == j else 0)
        val -= (g[j].diff(coords[i]) if j == k else 0)
        return sp.factor(inv[i]*val/2)

    @lru_cache(None)
    def riem(i, j, k, l):
        # First lower the first index of R^i_{jkl}. No staticity assumption.
        r = gamma(i, l, j).diff(coords[k])-gamma(i, k, j).diff(coords[l])
        r += sum(gamma(i, k, m)*gamma(m, l, j)
                 - gamma(i, l, m)*gamma(m, k, j) for m in indices)
        return sp.factor(g[i]*r)

    ric = sp.Matrix(4, 4, lambda j, l: sp.factor(
        sum(inv[i]*riem(i, j, i, l) for i in indices)))
    scalar = sp.factor(sum(inv[i]*ric[i, i] for i in indices))
    schouten = (ric-sp.diag(*g)*scalar/6)/2

    def weyl(i, j, k, l):
        val = riem(i, j, k, l)
        if i == k:
            val -= g[i]*schouten[j, l]
        if i == l:
            val += g[i]*schouten[j, k]
        if j == k:
            val += g[j]*schouten[i, l]
        if j == l:
            val -= g[j]*schouten[i, k]
        return sp.factor(val)

    # Ordered antisymmetric pairs. Factor four counts both orientations
    # in each pair. Each mixed pair and its transpose are counted separately.
    square = sp.S.Zero
    for i, j in pairs:
        for k, l in pairs:
            component = weyl(i, j, k, l)
            if (i, j) != (k, l):
                equal(component, 0, f"mixed Weyl[{i},{j},{k},{l}]")
            square += 4*inv[i]*inv[j]*inv[k]*inv[l]*component**2

    # Ensure derivatives w.r.t. s were actually present before contraction.
    equal(gamma(0, 0, 0), Y.diff(s)/Y-scale.diff(s)/scale, "time derivative")
    if scale == F and not (ric[0, 1].has(F.diff(s, z)) and ric[1, 1].has(F.diff(s, 2))):
        raise ArithmeticError("missing mixed or second time derivatives in Ricci")
    square = sp.factor(square)
    equal(square, 4*scale**4*a**2*(Y.diff(z, 2)/Y)**2/3, "Weyl contraction")
    return square


def check_fluid(cbar2, cg2):
    """Use the NR29 ODE, its parameter derivative and its equatorial data."""
    lam, alpha = sp.symbols("lambda A", positive=True)
    f0 = sp.cosh(sp.sqrt(lam)*z)
    f = sp.Function("f", positive=True)(alpha, z)
    y = f.diff(alpha)
    ode = lam*f**2/f0
    k = sp.factor(ode.diff(alpha)/y)
    equal(k, 2*lam*f/f0, "linearized lapse equation")
    k = k.subs(f, F)
    if k.is_positive is not True:
        raise ArithmeticError("strict positivity of k was lost")
    sub = {Y.diff(z, 2): k*Y}
    equal(cbar2.subs(sub), 4*k**2*a**2/3, "optical representative")
    equal(cg2.subs(sub), F**4*cbar2.subs(sub), "physical representative")

    # On the closed range |z| <= 1, a=1-z² is nonnegative. Use an
    # independent symbol for that factor to avoid taking the wrong root.
    u = sp.Symbol("u", nonnegative=True)
    invariant = sp.factor(cg2.subs(sub)/a**2)*u**2
    equal(invariant, 4*F**4*u**2*k**2/3, "closed-range factorization")
    weight = sp.sqrt(3*invariant)/2
    equal(weight/F**2, k*u, "canonical metric multiplier")
    if sp.solveset(a, z, domain=sp.Interval(-1, 1)) != sp.FiniteSet(-1, 1):
        raise ArithmeticError("wrong polar zero set")

    # Smooth tensor identities extend across the polar coordinate
    # singularities. The free antipodal action identifies the two poles.
    # f(A,0)=A implies Y(A,0)=1. The equatorial double cover has unit S²
    # metric diag(1/b,b) in the (v,phi) directions.
    y_eq = alpha.diff(alpha)
    k_eq = k.subs(F, alpha).subs(z, 0)
    eq = sp.diag(*(k_eq*gbar[j].subs(Y, y_eq).subs(z, 0) for j in (0, 2, 3)))
    darea = sp.sqrt(eq[1:, 1:].det())
    area = sp.integrate(darea, (v, -1, 1), (phi, 0, 2*sp.pi))/2
    equal(area/(2*sp.pi), 2*lam*alpha, "projective equator area")
    for residual in eq/(area/(2*sp.pi))-sp.diag(-1, 1/b, b):
        equal(residual, 0, "equator normalization")
    print("PASS  k=2 lambda F/F0 > 0, zero set z=+/-1 (one axis in RP^3)")
    print("PASS  g#=k(1-z^2) gbar, area(RP^2)/(2 pi)=2 lambda A")
    print("PASS  g# on equator divided by area ratio = -ds^2 + unit RP^2")


if __name__ == "__main__":
    cbar2 = curvature(sp.S.One)
    cg2 = curvature(F)
    print("PASS  Cbar^2 = (4/3)(1-z^2)^2 (Y_zz/Y)^2")
    print("PASS  Cg^2 = F^4 Cbar^2 for independent nonstatic F,Y")
    check_fluid(cbar2, cg2)
