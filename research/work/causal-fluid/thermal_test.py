"""Independent numerical checks of the unit-mobility model, beta = 1.

Run with python -B -W error work/causal-fluid/thermal_test.py.
Only the Python standard library is needed.  Finite samples check identities
and asymptotic constants, not PDE existence, uniqueness or limiting proofs.
"""

from decimal import Decimal as D, getcontext


getcontext().prec = 144
ALPHA = D("0.001")
HSTEP = D("1e-29")


def check(name, actual, predicted, tol="1e-36"):
    scale = max(abs(actual), abs(predicted), D("1e-40"))
    if abs(actual - predicted) > D(tol) * scale:
        raise AssertionError((name, actual, predicted, tol))


def require(name, condition):
    if not condition:
        raise AssertionError(name)


def derivative(f, x):
    dx = HSTEP * x
    return (f(x + dx) - f(x - dx)) / (2 * dx)


def radius(s, n):
    return 1 + s**n * (-4 / s).exp()


def geometry(s, n):
    """Compute H, density and pressure from the FLRW geometry."""
    z = (-4 / s).exp()
    r = radius(s, n)
    sign = 1 if n == 1 else -1
    v = n * s ** (n - 1) + 4 * s ** (n - 2)
    u = (n * (n - 1) * s ** (n - 2) + 8 * (n - 1) * s ** (n - 3)
         + 16 * s ** (n - 4))
    h = sign * ALPHA * z * v
    g = ALPHA**2 * r * z * u
    rho = 3 * (r * r + h * h)
    p = 2 * g - 3 * h * h - r * r
    return r, h, g, rho, p, p - rho / 3


def reaction(s, n, k):
    """k=None denotes the smooth-pressure model.  k>0 is the critical variant."""
    sign = 1 if n == 1 else -1
    log_inverse = 1 / s.sqrt() if k is None else k / s
    rate = log_inverse / ((2 if k is None else 1) * s)
    lam = sign * (-log_inverse).exp()
    return lam, ALPHA * radius(s, n) * abs(lam) * rate


def check_history(s, n, k):
    r, h, g, rho, p, f = geometry(s, n)
    w = rho + p
    density = r**3
    ds = (-1 if n == 1 else 1) * ALPHA * r
    lam, b = reaction(s, n, k)
    dlam_ds = derivative(lambda x: reaction(x, n, k)[0], s)
    df_ds = derivative(lambda x: geometry(x, n)[5], s)
    fp = df_ds / dlam_ds
    jp = b + fp / w  # incoming or restarting history
    check("D lambda", ds * dlam_ds, -b)
    check("H", -ds * derivative(lambda x: radius(x, n), s) / r, h)
    check("D H", ds * derivative(lambda x: geometry(x, n)[1], s), -g)
    check("particle conservation",
          ds * derivative(lambda x: radius(x, n)**3, s), -3 * h * density)
    check("energy conservation",
          ds * derivative(lambda x: geometry(x, n)[3], s), -3 * h * w)
    check("pressure transport",
          ds * derivative(lambda x: geometry(x, n)[4], s), -h * w - fp * b)
    require("dominant energy and enthalpy", rho > abs(p) and w >= 2)

    def log_term(x):
        rx, _, _, rhox, px, _ = geometry(x, n)
        return ((rhox + px) / (2 * rx**4)).ln()

    # This differentiates the algebraic entropy, independently of its evolution law.
    check("entropy production", ds * (derivative(log_term, s) - jp * dlam_ds),
          b**2, "1e-30")
    check("EOS density", 3 * r**4 * log_term(s).exp() / 2 - 3 * f / 4, rho)

    # Thermodynamic partial derivatives off the target trajectory.  The arbitrary
    # additive constant of J is absorbed in sigma.  A tangent replaces J only
    # to first order at this one point.  Test both signs of the negative law.
    for chi in ([1] if n == 1 else [1, -1]):
        jp0 = chi * b + fp / w
        sigma = D("0.3")
        count = D("1.5")

        def eos(num, sig, x):
            local_lambda = reaction(x, n, k)[0]
            a = 3 * num ** (D(4) / 3) * (sig + jp0 * (local_lambda - lam)).exp() / 2
            return a - 3 * geometry(x, n)[5] / 4

        e = eos(count, sigma, s)
        p0 = count * derivative(lambda num: eos(num, sigma, s), count) - e
        e_sigma = derivative(lambda sig: eos(count, sig, s), sigma)
        e_lambda = derivative(lambda x: eos(count, sigma, x), s) / dlam_ds
        w0 = e + p0
        check("pressure from EOS", p0, e / 3 + f)
        check("temperature", e_sigma, 3 * w0 / 4)
        require("positive temperature", e_sigma > 0 and w0 > 1)
        check("mobility one", -e_lambda / e_sigma, -chi * b + fp * (1 / w0 - 1 / w))


def scaled_endpoint(s, n, k):
    """Numerically stable evaluation after factoring out exp(-4/s)."""
    z = (-4 / s).exp()
    q = s**n
    r = 1 + z * q
    v = n * s ** (n - 1) + 4 * s ** (n - 2)
    u = (n * (n - 1) * s ** (n - 2) + 8 * (n - 1) * s ** (n - 3)
         + 16 * s ** (n - 4))
    du = (n * (n - 1) * (n - 2) * s ** (n - 3)
          + 8 * (n - 1) * (n - 3) * s ** (n - 4) + 16 * (n - 4) * s ** (n - 5))
    f_scaled = 2 * ALPHA**2 * (r * u - 2 * z * v**2) - 2 * q * (2 + z * q)
    df_scaled = (2 * ALPHA**2 * (r * (du + 4 * u / s**2) - 3 * z * v * u)
                 - 4 * r * v)
    log_inverse = 1 / s.sqrt() if k is None else k / s
    rate = log_inverse / ((2 if k is None else 1) * s)
    abs_ratio = (2 * log_inverse - 4 / s).exp() * abs(df_scaled) / (ALPHA * r * rate**2)
    return f_scaled, abs_ratio


def check_threshold():
    for n in (1, 6):
        for k in (None, D("1.5")):
            s = D("0.2")
            f_scaled, ratio = scaled_endpoint(s, n, k)
            f = geometry(s, n)[5]
            df_ds = derivative(lambda x: geometry(x, n)[5], s)
            dl_ds = derivative(lambda x: reaction(x, n, k)[0], s)
            check("scaled pressure", f_scaled, (f + 2) * (4 / s).exp())
            check("scaled affinity", ratio, abs(df_ds / dl_ds) / reaction(s, n, k)[1])
        s = D("1e-5")
        f_scaled, ratio = scaled_endpoint(s, n, None)
        check("leading coefficient", f_scaled * s ** (4 - n), 32 * ALPHA**2, "1e-4")
        require("flat correction", ratio < D("1e-50"))
        lam, b = reaction(s, n, None)
        check("smooth-pressure rate", b / (abs(lam) * (-abs(lam).ln())**3), ALPHA / 2)
        for m in (2, 3, 4, 10):
            c = D("1.01") * m * ALPHA / 4
            k = (ALPHA / c + D(4) / m) / 2
            lam, b = reaction(s, n, k)
            f_scaled, ratio = scaled_endpoint(s, n, k)
            rate = b / (abs(lam) * (-abs(lam).ln())**2)
            check("critical model rate", rate, ALPHA / k)
            require("strict threshold", 4 / k > m and rate * (1 + 2 * ratio) < c)
            require("critical endpoint correction", ratio < D("1e-50"))
    small = scaled_endpoint(D("1e-5"), 1, None)[0]
    large = scaled_endpoint(D("1e-4"), 1, None)[0]
    check("obstruction at equality", small / large, D(1000), "1e-5")


def check_instability(delta):
    root = D(2).sqrt()

    def scale_squared(t):
        a = (root * t).exp()
        return 1 + delta * (a - 1 / a) / root

    x = -root / (2 * delta)
    end = (x + (1 + x * x).sqrt()).ln() / root
    require("positive finite collapse time", 0 < end < D("Infinity"))
    require("zero scale", abs(scale_squared(end)) < D("1e-110"))
    check("perturbed initial scale", scale_squared(D(0)), D(1))
    for fraction in ("0.01", "0.5", "0.99"):
        t = D(fraction) * end
        y = scale_squared(t)
        dy = derivative(scale_squared, t)
        ddy = derivative(lambda u: derivative(scale_squared, u), t)
        h = dy / (2 * y)
        rho = 3 * (h**2 + 1 / y)
        p = rho / 3 - 2
        check("scale equation", ddy, 2 * (y - 1))
        check("enthalpy after perturbation", rho + p, (2 + 4 * delta**2) / y**2)
        require("collapsing and DEC", 0 < y < 1 and h < 0 and rho > abs(p))
    return end


if __name__ == "__main__":
    for index in (1, 6):
        for model in (None, D("1.5"), D("0.9")):
            for point in ("0.1", "0.2", "1", "2.5", "10", "40"):
                check_history(D(point), index, model)
    print("PASS: 36 FLRW samples, EOS partials, conservation, entropy, both reaction signs")
    check_threshold()
    print("PASS: endpoint scaling, critical obstruction and m = 2, 3, 4, 10")
    for perturbation in ("-1e-3", "-1e-8", "-1e-20"):
        collapse = check_instability(D(perturbation))
        print(f"PASS: H(0) = {perturbation}, collapse time = {collapse:.12f}")
