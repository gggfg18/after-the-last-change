"""Exact rational checks for a delay bound. Pure Python, standard library only.

Run with python -B -W error grid.py. The shortest-path graph is constructed
from the original two inequalities, without using G. Its vertices are a
finite uniform grid, so a legal real intermediate point may be missing.
"""
from fractions import Fraction as Q
from math import ceil, lcm


def back(t, a, p):
    return max(a * t / (a + p), t - p)


def bound(s, t, a, p, L, eps, mesh=None):
    """Return the candidate and one minimizing count (None for an infimum)."""
    s, t, a, p, L, eps = map(Q, (s, t, a, p, L, eps))
    assert 0 <= s <= t and a >= 0 and p > 0 and min(L, eps) >= 0
    if eps == 0 and mesh is None and a > 0 and s == 0 < t and L > 0:
        return Q(0), None  # G^n(t)>0 for each finite n, but tends to zero.
    best, count = min(Q(1), L * (t - s)), 0
    n = 0
    while t > s and (n + 1) * eps < best:
        lower = back(t, a, p)
        if mesh is not None:
            lower = ceil(lower / mesh) * mesh
        if lower == t:  # A grid may have no smaller legal vertex.
            break
        t, n = lower, n + 1
        cost = n * eps + L * max(0, t - s)
        if cost < best:
            best, count = cost, n
    return best, count


def paths(size, mesh, a, p, L, eps):
    """Undirected Floyd-Warshall with integer edge weights in common units."""
    unit = lcm((L * mesh).denominator, eps.denominator)
    cost = [[0] * (size + 1) for _ in range(size + 1)]
    for i in range(size + 1):
        for j in range(i + 1, size + 1):
            h = mesh * (j - i)
            edge = min(Q(1), L * h)
            if h <= p and i * mesh >= a * h / p:
                edge = min(edge, eps)
            cost[i][j] = cost[j][i] = int(edge * unit)
    for k, row in enumerate(cost):
        for source in cost:
            offset = source[k]
            for j, tail in enumerate(row):
                if offset + tail < source[j]:
                    source[j] = offset + tail
    return [[Q(x, unit) for x in row] for row in cost]


def audit(size, mesh, a, p, L, eps):
    mesh, a, p, L, eps = map(Q, (mesh, a, p, L, eps))
    graph = paths(size, mesh, a, p, L, eps)
    nodes = range(size + 1)
    real = [[Q(0)] * len(nodes) for _ in nodes]
    strict = 0
    for j in nodes:
        t = mesh * j
        for i in range(j + 1):
            s = mesh * i
            d, n = bound(s, t, a, p, L, eps)
            real[i][j] = real[j][i] = d
            assert 0 <= d <= min(1, L*(t-s))
            if t-s <= p and s*p >= a*(t-s):
                assert d <= eps
            assert graph[i][j] == bound(s, t, a, p, L, eps, mesh)[0]
            gap = graph[i][j] - d
            assert gap >= 0
            if n is not None:
                assert gap <= L*n*mesh
            strict += gap > 0
            if i > 0:
                assert d <= real[i-1][j-1]  # Common translation to the right.
            for u, v in [(back(s, a, p), back(t, a, p)),
                         (s/3, t/3), (1+2*s/3, 1+2*t/3)]:
                assert bound(u, v, a, p, L, eps)[0] <= d
    for i in nodes:
        for j in nodes:
            for k in nodes:
                assert real[i][j] <= real[i][k] + real[k][j]
    return (size + 1) * (size + 2) // 2, strict


if __name__ == "__main__":
    cases = [
        (32, "1/8", 1, 2, 1, "1/10"),
        (24, "1/6", "7/5", "4/7", "5/3", "1/13"),
        (24, "1/6", 0, "2/5", "2/3", "1/8"),
        (18, "1/3", 1, "1/5", 2, "1/15"),  # No grid jump fits.
        (16, "1/4", 1, 1, 2, 0),
        (16, "1/4", 0, 1, 2, 0),
        (16, "1/4", 3, 1, 0, "1/4"),
        (16, "1/4", 2, 1, 1, "5/4"),
    ]
    counts = [audit(*case) for case in cases]
    total, strict = map(sum, zip(*counts))
    print(f"Checked {total} endpoint pairs. Grid strictly above continuum in {strict}.")
    eps = Q(1, 10)
    exact = bound(0, 1, 1, 2, 1, eps)
    assert exact == (Q(14, 45), 2)
    print("a=1 p=2 L=1 eps=1/10 s=0 t=1. Continuous optimum", exact[0])
    for N in [2, 4, 8, 16, 32, 64, 9]:
        g = paths(N, Q(1, N), Q(1), Q(2), Q(1), eps)[0][N]
        assert (g == exact[0]) == (N == 9)
        print(f"mesh 1/{N}    graph {g}    gap {g-exact[0]}")
