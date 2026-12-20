"""Standalone rational interval check of the four-state clock. Python >=3.10.

Only the construction and constants are taken from the statement. No original
software modules or numerical libraries are used. All checks survive Python -O.
"""
from fractions import Fraction as Q
from math import factorial

SCALE = 1 << 256
STEPS = 216
ROOT_STEPS = 174
N = 70


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def ceil_div(p, q):
    return -((-p) // q)


def rounded_string(a, places, round_up=False):
    base = 10 ** places
    n = (ceil_div if round_up else int.__floordiv__)(a * base, SCALE)
    w, f = divmod(abs(n), base)
    return ("-" if n < 0 else "") + str(w) + "." + str(f).zfill(places)


class I:
    """Closed rational interval [lo/SCALE, hi/SCALE]."""
    __slots__ = "lo", "hi"

    def __init__(self, lo, hi):
        check(type(lo) is int and type(hi) is int and lo <= hi, "endpoints")
        self.lo, self.hi = lo, hi

    def __add__(self, b):
        b = box(b)
        return I(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, b):
        return self + (-box(b))

    def __rsub__(self, b):
        return box(b) + (-self)

    def __mul__(self, b):
        b = box(b)
        p = (self.lo * b.lo, self.lo * b.hi, self.hi * b.lo, self.hi * b.hi)
        return I(min(p) // SCALE, ceil_div(max(p), SCALE))

    __rmul__ = __mul__

    def inverse(self):
        check(self.hi < 0 or self.lo > 0, "division by an interval containing zero")
        return I(SCALE ** 2 // self.hi, ceil_div(SCALE ** 2, self.lo))

    def __truediv__(self, b):
        return self * box(b).inverse()

    def __rtruediv__(self, b):
        return box(b) * self.inverse()

    def show(self, places=32):
        return "[" + rounded_string(self.lo, places) + ", " + rounded_string(self.hi, places, True) + "]"

    def inside(self, l, h):
        check(self.lo > box(l).hi and self.hi < box(h).lo, f"{self.show()} outside ({l}, {h})")


def box(x):
    if isinstance(x, I):
        return x
    check(isinstance(x, (str, int, Q)), "use rational input")
    t = Q(x) * SCALE
    return I(t.numerator // t.denominator, ceil_div(t.numerator, t.denominator))


def exp_point(x):
    # x denotes a scalar x/SCALE. Halve the magnitude to [0,1]. Every term
    # is then nonnegative. The omitted sum is at most 2/(N+1)!.
    a = abs(x)
    k = 0
    while a > SCALE << k:
        k += 1
    lower = upper = tlo = thi = SCALE
    for j in range(1, N + 1):
        den = (j * SCALE) << k
        tlo = tlo * a // den
        thi = ceil_div(thi * a, den)
        lower += tlo
        upper += thi
    ret = I(lower, upper + ceil_div(2 * SCALE, factorial(N + 1)))
    for _ in range(k):
        ret = ret * ret
    return ret if x >= 0 else ret.inverse()


def exp(x):
    return I(exp_point(x.lo).lo, exp_point(x.hi).hi)


def log_point(x):
    # Invert the monotone exponential. Never assume a sign from overlapping
    # intervals. Check the final bracket directly, including exact log(1).
    l, h = -16 * SCALE, 16 * SCALE
    for _ in range(STEPS):
        m = (l + h) // 2
        e = exp_point(m)
        if e.hi < x:
            l = m
        elif e.lo > x:
            h = m
        else:
            l, h = m - (SCALE >> STEPS), m + (SCALE >> STEPS)
            break
    check(exp_point(l).hi < x < exp_point(h).lo, "logarithm enclosure")
    return I(l, h)


def log(x):
    return I(log_point(x.lo).lo, log_point(x.hi).hi)


def amplitude():
    # At the unique optimum, d=(19/20)*20^(-1/19). Use integer powers only.
    l, h = 0, SCALE
    for _ in range(STEPS):
        m = (l + h) // 2
        if 20 * m ** 19 < SCALE ** 19:
            l = m
        else:
            h = m
    check(20 * l ** 19 < SCALE ** 19 < 20 * h ** 19, "19th root")
    return 19 * I(l, h) / 20


def relative_entropy(mu, pi):
    check(len(mu) == len(pi), "law size")
    return sum(a * log(a / b) for a, b in zip(mu, pi))


def binary(u, d):
    # p-q = u*q*(1-q) is the stationary condition in the q variable.
    q = 1 / u - 1 / (exp(u) - 1)
    p = q + u * q * (1 - q)
    q.inside(0, 1)
    p.inside(0, 1)
    (p - q).inside(0, 1)
    b = relative_entropy([p, 1 - p], [q, 1 - q])
    return q, p, b, (1 + d * (p - q)) / 2


def minus_generator(pi, rate, q):
    fwd = [box(82), box(302), rate * (1 - q) * q / pi[2]]
    T = [[box(0) for _ in pi] for _ in pi]
    for j, a in enumerate(fwd):
        b = pi[j] * a / pi[j + 1]
        check(min(a.lo, b.lo) > 0, "positive rates")
        T[j][j + 1], T[j + 1][j] = -a, -b
        T[j][j] += a
        T[j + 1][j + 1] += b
    return T


def determinant_sign(T, x):
    # Leading principal minors of tridiagonal T-xI.
    t = I(x, x)
    prev, cur = box(1), T[0][0] - t
    for i in range(1, len(T)):
        prev, cur = cur, (T[i][i] - t) * cur - T[i - 1][i] * T[i][i - 1] * prev
    check(cur.hi < 0 or cur.lo > 0, "unresolved determinant sign")
    return 1 if cur.lo > 0 else -1


def root(T, a, b):
    l, h = a * SCALE, b * SCALE
    sl = determinant_sign(T, l)
    check(sl != determinant_sign(T, h), "missing sign change")
    for _ in range(ROOT_STEPS):
        m = (l + h) // 2
        if determinant_sign(T, m) == sl:
            l = m
        else:
            h = m
    check(determinant_sign(T, l) != determinant_sign(T, h), "lost sign change")
    return I(l, h)


def column(T, roots, time):
    # exp(-t*T)e4 = sum_j exp(-t*lambda_j) prod_{k!=j}
    # ((T-lambda_k*I)/(lambda_j-lambda_k)) e4.
    output = [box(0) for _ in T]
    for j, r in enumerate(roots):
        v = [box(0), box(0), box(0), box(1)]
        for k, other in enumerate(roots):
            if j == k:
                continue
            v = [(sum(a * b for a, b in zip(row, v)) - other * v[i]) / (r - other)
                 for i, row in enumerate(T)]
        weight = exp(-time * r)
        output = [a + weight * b for a, b in zip(output, v)]
    for item in output:
        item.inside(0, 1)
    return output


def three_state_constants(rate, d, q_hi):
    # This checks the numerical estimates, not the analytic reductions.
    checks = []

    def positive(name, z):
        check(z.lo > 0, name + " failed, margin " + z.show())
        checks.append((name, z))

    C, rho, B, U = map(box, ("1.0069", "0.5251", "0.627", "1.5751"))
    H, ymax, gamma = map(box, ("0.46", "1.46", "0.165"))
    sq = lambda x: x * x
    D = lambda r: (exp(-box(r) / 10) - exp(-2 * box(r))) / d
    positive("H bound", H - 1 / (exp(box(1)) * d))
    positive("C at U", 2 * (1 - exp(-U)) / U - C)
    positive("rho at U", rho - U / 3)
    positive("single short state", 1 - H * U)
    positive("series denominator", 1 - rho * ymax)
    disc = sq(1 - C * (rho + box("0.5"))) - 2 * C * rho * (C - 1)
    positive("quadratic discriminant", box("-0.006") - disc)
    positive("q at U", q_hi - (1 - B))
    z = box("0.79")
    positive("xi lower bound", z - U / 2)
    positive("phi lower bound", (exp(-z) - 1 + z) / sq(z) - box("0.39"))
    positive("mgf coefficient", 2 * C * box("0.39") - box("0.75"))
    positive("complete square, step 1", (1 - rho * H) * 3 / 4 - rho)
    positive("complete square, step 2", box("1.32") - 1 / (1 - rho * H))
    positive("complete square, step 3", box("0.092") - sq(C * rho) * box("1.32") * ymax / 6)
    positive("mixed term", C * rho * B / 2 - box("0.092"))
    alpha = box("0.332")
    positive("H coefficient", alpha - C * rho * B)
    positive("w coefficient", 1 - C / 2 - C * rho * B - gamma)
    positive("large c", C - 1 + box("0.15") - alpha * H)
    positive("large h", C - 1 + gamma - alpha * H)
    positive("R cutoff", D(21) - box("0.15"))
    positive("r cutoff", box("0.835") - D(4))
    rate.inside("1.5", "1.6")
    positive("concave chord", 1 - exp(box("-4.75")) - box("0.39") * box("2.5"))
    positive("integral lower bound", exp(box("-0.4")) * box("0.39") / (20 * d) - sq(box("0.12")))
    positive("square root", gamma * box("0.85") * sq(box("0.12")) - sq(box("0.044")))
    positive("slope bound", box("0.025") - alpha * 21 / (17 ** 2))
    positive("c lower bound", (1 - exp(box("-39.9"))) / d - box("1.2"))
    target = box("0.5312")
    positive("F on [21,22]", (C - 1 + box("1.2") * exp(box("-2.2"))) * box("19.4") - target)
    positive("F past 80", (C - 1) * box("78.4") - target)
    c69 = box("1.2") * exp(box("-6.9"))
    positive("F(69)", (C - 1 + c69) * box("67.4") - box("0.546"))
    slope = C - 1 + c69 * (1 - box("6.74"))
    positive("F'(69) lower", slope + box("0.00005"))
    positive("F'(69) upper", -slope)
    positive("tangent lower", box("0.546") - 11 * box("0.00005") - target)
    print("PASS:", len(checks), "positive numerical margins in the three-state argument, plus 1.5 < r* < 1.6.")
    for name, z in checks:
        print("  ", name, z.show(14))


def main():
    u, v, eps = map(box, ("1.575", "1.57499987860245", "0.0002"))
    rate = 10 * log(box(20)) / 19
    d = amplitude()
    q, p, b, a2 = binary(u, d)
    q_hi, _, b_hi, _ = binary(box("1.5751"), d)
    for key, val in [("r*", rate), ("d", d), ("q", q), ("p", p),
                     ("b(1.575)", b), ("b(1.5751)", b_hi), ("A2", a2)]:
        print(key, val.show())
    pi = [44 * eps / 126, 82 * eps / 126, q - eps, 1 - q]
    for item in pi:
        item.inside(0, 1)
    T = minus_generator(pi, rate, q)
    # The row sums vanish exactly by construction. The three disjoint
    # sign-changing intervals and the root 0 account for all four roots.
    roots = [box(0), root(T, 1, 5), root(T, 6, 150), root(T, 151, 900)]
    for idx, val in enumerate(roots[1:], 1):
        print("eigenvalue", idx, val.show())
    short = column(T, roots, box("0.1"))
    long = column(T, roots, box(2))
    z = [m * exp(v * (l - s) / d) for m, l, s in zip(pi, long, short)]
    mu = [w / sum(z) for w in z]
    for i, (m, s, l) in enumerate(zip(mu, short, long), 1):
        m.inside(0, 1)
        print("state", i, "mu", m.show(), "short->4", s.show(), "long->4", l.show())
    # Compute the KL cost directly and score the prescribed decision rule.
    cost = relative_entropy(mu, pi)
    score = sum(m * ((1 - s) + l) / 2 for m, l, s in zip(mu, long, short))
    slack, gain = b - cost, score - a2
    for key, val in [("D4", cost), ("A_rule", score), ("budget slack", slack),
                     ("accuracy gain", gain), ("b(1.5751)-D4", b_hi - cost)]:
        print(key, val.show(40))
    slack.inside("3.22e-14", "3.24e-14")
    gain.inside("1.07e-12", "1.09e-12")
    b.inside("0.280744", "0.280745")
    b_hi.inside("0.280776", "0.280777")
    print("PASS: D4 < b(1.575) < 0.280745 < 0.280776 < b(1.5751), A_rule > A2.")
    three_state_constants(rate, d, q_hi)


if __name__ == "__main__":
    main()
