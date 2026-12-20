"""Symbolic cross-check of the CE71 perturbation and relaxation arguments.

Run with python -B -W error work/causal-fluid/perturb_test.py.
The tests concern exact identities on the open active interval. They do
not establish existence or well-posedness at a degenerate vacuum boundary.
"""
from pathlib import Path
import sys

try:
    import sympy as sp
except ModuleNotFoundError as error:
    if error.name != "sympy":
        raise
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "no-terminal-change" / "deps"))
    import sympy as sp


checks = []


def zero(label, expr):
    residual = sp.factor(sp.cancel(expr))
    if residual != 0:
        residual = sp.simplify(sp.trigsimp(residual))
    if residual != 0:
        raise AssertionError(f"{label} residual {residual}")
    checks.append(label)


def positive(label, expr):
    if expr.is_positive is not True:
        raise AssertionError(f"sign unverified for {label} {expr}")
    checks.append(label)


H, R, W, ell = sp.symbols("H R W ell", positive=True)
lam = ell * (ell + 2)
E, D, A, c = sp.symbols("E D A c")


def comoving_system():
    # Keep the variations of the lapse in both convective derivatives.
    z, Ep, Dp, eps = sp.symbols("z Ep Dp eps")
    theta = 3 * H
    dP = -E + c * D
    lapse = sp.solve(W * A + dP, A)[0]
    energy = (-theta * W + z * Ep) / (1 + z * A) + (W + z * (E + dP)) * (theta + z * D)
    # The wave-map contribution to Ric(u,u) starts at second order.
    speed2 = sp.Symbol("speed2")
    ric = (eps + z * E + 3 * (W - eps + z * dP)) / 2 + 2 * z**2 * speed2
    ray = (-3 * W / 2 + z * Dp) / (1 + z * A) + (theta + z * D)**2 / 3 + ric + z * lam * R**2 * A
    linear = [sp.diff(eq, z).subs({z: 0, A: lapse}) for eq in (energy, ray)]
    solution = sp.solve(linear, (Ep, Dp), dict=True)[0]
    zero("energy", solution[Ep] + 3 * H * E + W * D)
    zero("Raychaudhuri", solution[Dp] + 2 * H * D + E / 2 - lam * R**2 * (c * D - E) / W)
    shift = sp.Symbol("shift")
    zero("gauge invariant", (D - shift * 3 * W / 2) - (E - shift * theta * W) / (2 * H)
         - (D - E / (2 * H)))
    U, Dpos = sp.symbols("U Dpos", positive=True)
    positive("inward U derivative", (-solution[Ep]).subs({E: 0, D: Dpos}))
    positive("lower growth bound", sp.simplify((solution[Dp] - (-2 * H + lam * c * R**2 / W) * D)
                                               .subs(E, -U)))


def sphere_constraints():
    # Radial harmonics on the unit round S^3. Use a warped radial metric
    # h=l^2 dx^2 + r^2 dOmega^2, not the linear conformal-curvature formula.
    z, x, psi = sp.symbols("z x psi")
    f = sp.Function("f")(x)
    fp = sp.diff(f, x)
    fpp = -2 * sp.cot(x) * fp - lam * f
    scale = (1 + z * psi * f) / R
    radius = scale * sp.sin(x)
    dxr = sp.diff(radius, x) / scale
    curvature = -4 * sp.diff(dxr, x) / (scale * radius) + 2 * (1 - dxr**2) / radius**2
    dcurv = sp.diff(curvature, z).subs(z, 0).subs(sp.diff(f, x, 2), fpp)
    zero("scalar curvature", sp.trigsimp(dcurv) - 4 * (lam - 3) * R**2 * psi * f)
    # T is the trace-free Hessian of f. Use its radial and angular entries.
    tr = fpp + lam * f / 3
    ta = sp.cot(x) * fp + lam * f / 3
    div = (sp.diff(tr, x) + 2 * sp.cot(x) * (tr - ta)).subs(sp.diff(f, x, 2), fpp)
    zero("trace", tr + 2 * ta)
    zero("radial momentum", D * fp / 3 + D * div / (3 - lam) - D * fp)
    k = [H + z * (D * f / 3 + D * t / (3 - lam)) for t in (tr, ta, ta)]
    # Y is the identity with zero initial normal velocity.
    extrinsic = (sum(k)**2 - sum(t**2 for t in k)) / 2
    drho = sp.diff(extrinsic - 3 / scale**2, z).subs(z, 0) + sp.trigsimp(dcurv) / 2
    psi0 = (E / 2 - H * D) / (lam * R**2)
    zero("Hamiltonian", drho.subs(psi, psi0) - E * f)


def growth():
    g, gp = sp.symbols("g gp", positive=True)
    # H' = -g, R' = -HR. The exact positive correction is important.
    y = R**2 / g
    yp = -H * R * sp.diff(y, R) - g * gp * sp.diff(y, g)
    slope = (2 * gp / 3) * R**2 / (2 * g)
    zero("integrated growth", slope - yp / 3 - 2 * H * y / 3)
    positive("strict growth correction", 2 * H * y / 3)


def relaxation(modes):
    # Principal symbol in a frozen rest frame. Unknowns are density,
    # particle density, individual bulk pressures and longitudinal velocity.
    n, pe, pn, v, theta = sp.symbols("n pe pn v theta")
    b = sp.symbols(f"b0:{modes}", nonnegative=True)
    a = sp.symbols(f"a0:{modes}", nonnegative=True)
    pi = sp.symbols(f"pi0:{modes}")
    transport = [W, n, *b]
    gradient = [pe, pn] + [1] * modes
    size = len(transport)
    symbol = (-v * sp.eye(size)).row_join(sp.Matrix(transport))
    symbol = symbol.col_join(sp.Matrix([gradient + [-v * W]]))
    cs2 = pe + (n * pn + sum(b)) / W
    zero(f"characteristics m={modes}", symbol.det() - (-v)**(size - 1) * W * (v**2 - cs2))
    source = sum(ai * p for ai, p in zip(a, pi))
    Wdot = -(1 + pe) * W * theta - pn * n * theta - sum(
        bi * theta + ai * p for bi, ai, p in zip(b, a, pi))
    zero(f"enthalpy m={modes}", Wdot + (1 + cs2) * theta * W + source)
    gp = sp.Symbol("gp")
    need = sp.solve((Wdot + source).subs(theta, 3 * H) - sp.Symbol("S") + gp * W,
                    sp.Symbol("S"))[0]
    zero(f"required source m={modes}", need / W - gp + 3 * H * (1 + cs2))
    # Certify the inequalities by writing the differences as nonnegative
    # sums. The dummy variable gap denotes 1 - c_s^2.
    gap, expansion, diss = sp.symbols("gap expansion diss", nonnegative=True)
    for sign in (1, -1):
        # sign +1 expansion and Pi_i <= 0, sign -1 contraction and Pi_i >= 0.
        rate = -(2 - gap) * sign * expansion * W + sign * diss
        slack = sp.expand(sign * rate + 2 * expansion * W)
        zero(f"causal margin m={modes} sign={sign}", slack - (gap * expansion * W + diss))
        if slack.is_nonnegative is not True:
            raise AssertionError("negative margin")


def singular_example():
    # R_1(s). Treat z=exp(-4/s) exactly through its differential equation.
    s, z, alpha = sp.symbols("s z alpha", positive=True)
    beta, w = sp.symbols("beta w", nonnegative=True)

    def ds(expr):
        return sp.diff(expr, s) + 4 * z * sp.diff(expr, z) / s**2

    r = 1 + s * z
    h = alpha * ds(r)
    g = alpha**2 * r * ds(ds(r))
    gp = sp.factor(ds(g) / ds(h))
    zero("positive slope", gp - alpha * (ds(r) + r * (4 / s**2 - 3 / s)))
    rho, enthalpy = 3 * h**2, 2 * g
    pi = enthalpy - (1 + w) * rho
    b = (beta - w) * enthalpy
    a = enthalpy * (gp - 3 * h * (1 + beta)) / pi
    zero("CE71 density", -alpha * r * ds(rho) + 3 * h * enthalpy)
    zero("single mode speed", w + b / enthalpy - beta)
    zero("single mode evolution", -alpha * r * ds(pi) + b * 3 * h + a * pi)
    # z/s^8 -> 0. After substitution these rational expressions are
    # continuous at (s,d)=(0,0); test the denominator there explicitly.
    d = sp.Symbol("d")
    for label, value, expected in [
        ("positive pressure ratio", pi / enthalpy, 1),
        ("divergent relaxation", s**2 * a, 4 * alpha),
    ]:
        num, den = sp.fraction(sp.cancel(value.subs(z, s**8 * d)))
        origin = {s: 0, d: 0}
        if den.subs(origin).is_zero is not False:
            raise AssertionError("unverified denominator")
        zero(label, num.subs(origin) / den.subs(origin) - expected)


if __name__ == "__main__":
    comoving_system()
    sphere_constraints()
    growth()
    for count in (1, 3):
        relaxation(count)
    singular_example()
    print(f"PASS {len(checks)} symbolic checks (SymPy {sp.__version__})")
    print("Comoving perturbations, S3 constraints, growth, 1/3 mode symbols, CE71 endpoint.")
