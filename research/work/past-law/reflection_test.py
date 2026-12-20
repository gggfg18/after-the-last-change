"""Exact finite-order checks of G4–G7 and G9. No numerical test of G8."""

from fractions import Fraction as Q

N = 12
zero = [Q(0)] * (N + 1)
t = zero.copy()
t[1] = Q(1)


def times(a, b):
    out = zero.copy()
    for i, u in enumerate(a):
        if u:
            for j, v in enumerate(b[: N + 1 - i]):
                if v:
                    out[i + j] += u * v
    return out


def compose(a, b):
    assert b[0] == 0
    out = zero.copy()
    for c in reversed(a):
        out = times(out, b)
        out[0] += c
    return out


def solve(a, rhs):
    """Solve a(b(t)) = rhs(t) modulo t^(N+1), with b(0)=0."""
    assert a[0] == rhs[0] == 0 and a[1] != 0
    b = zero.copy()
    for j in range(1, N + 1):
        b[j] = (rhs[j] - compose(a, b)[j]) / a[1]
    assert compose(a, b) == rhs
    return b


def reflect(a):
    f = solve(a, [-x for x in a])
    assert compose(f, f) == t
    return f


def check():
    # G6. Each new even coefficient can first enter at its own order.
    for j in range(2, N + 1, 2):
        H = t.copy()
        H[j] = Q(-3, 7)
        f = reflect(H)
        assert f[:j] == [-x for x in t[:j]]
        assert f[j] == Q(6, 7)
        # G5. Comparing to the linear reflection requires a nontrivial jet.
        h = solve([-x for x in t], f)
        assert h[:j] == t[:j] and h[j] == Q(-6, 7)

    targets = {j: Q((-1) ** (j // 2) * (j + 1), j + 2) for j in range(2, N + 1, 2)}
    H = t.copy()
    for j, target in targets.items():
        H[j] = (reflect(H)[j] - target) / 2
    f = reflect(H)
    assert all(f[j] == b for j, b in targets.items())
    # Odd-order constraints from composition, including b3 = -b2^2.
    assert f[3] == -(f[2] ** 2)
    for j in range(2, N + 1):
        alt = f.copy()
        alt[j] += 1
        assert compose(alt, alt)[j] == (-1) ** j - 1

    # G7. h(g)=f(h), including the constant shift for shrinking supports.
    for a, c in [(Q(1), Q(1)), (Q(3, 5), Q(-2, 9)), (Q(4), Q(0))]:
        h = t.copy()
        h[1], h[2], h[4] = a, c, Q(7, 9)
        g = solve(h, compose(f, h))
        assert compose(g, g) == t
        assert g[2] == a * f[2] - 2 * c / a
        assert g == reflect(compose(H, h))

    # G9. A change between two coordinates linearising f must be odd.
    u = [(x - y) / 2 for x, y in zip(t, f)]
    assert reflect(u) == f
    change = compose(H, solve(u, t))
    assert all(c == 0 for c in change[::2])
    # G4. An odd power of u changes sign under the same reflection.
    s = u.copy()
    for power in range(3, N, 2):
        s = times(s, times(u, u))
        assert s[power] > 0 and all(c == 0 for c in s[:power])
        assert compose(s, f) == [-x for x in s]
    print("G4–G7, G9  OK  exact rational reflection and conjugacy through order", N)


if __name__ == "__main__":
    check()
