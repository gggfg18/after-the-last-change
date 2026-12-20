"""Finite checks for smooth-flow.md.  No simulation, random seed, or external file."""
from collections import defaultdict
from math import (sqrt, log2, log1p, cosh, acosh, expm1, pi,
                  cos, fsum, floor, isclose)


def check(x, y):
    assert isclose(x, y, abs_tol=2e-11, rel_tol=2e-10), (x, y)


# Exact arithmetic with integer pairs representing a + b*r, r*r = 6*r-1.
def mul(x, y):
    a, b = x
    c, d = y
    return a*c-b*d, a*d+b*c+6*b*d


def dot(x, y):
    (a, b), (c, d) = (mul(u, v) for u, v in zip(x, y))
    return a+c, b+d


r, s, beta = (0, 1), (1, -1), (6, -1)
assert mul(r, beta) == (1, 0) and mul(s, s) == (0, 4)
Q = (((0, 4), mul(r, s)), (s, r))
for i in range(2):
    for j in range(2):
        assert dot(Q[i], [Q[0][j], Q[1][j]]) == mul((0, 5), Q[i][j])


def geometry(trace):
    beta = (trace + sqrt(trace*trace - 4))/2
    r = 1/beta
    s = 1-r
    left, width, height = (0, s), (s, r), (beta, beta-1)
    check(s*beta + r*(beta-1), beta-r)
    # Pull each candidate target interval back and keep positive lengths.
    paths = []
    for start in range(2):
        for digit in range(trace):
            for end in range(2):
                low = r*(digit+left[end])
                high = low+r*width[end]
                if min(high, left[start]+width[start])-max(low, left[start]) > 1e-12:
                    assert low >= left[start]-1e-12
                    assert high <= left[start]+width[start]+1e-12
                    paths.append((start, digit, end))
    for start in range(2):
        for end in range(2):
            count = sum(i == start and j == end for i, _, j in paths)
            assert count == ((trace-1, trace-2), (1, 1))[start][end]
    for end in range(2):
        bottom = 0
        for digit, h in sorted((a, r*height[i]) for i, a, j in paths if j == end):
            check(bottom, digit)
            bottom += h
        check(bottom, height[end])
    return beta, r, s, left, width, height, paths


for trace in (8, 10, 24, 100, 1024):
    geometry(trace)
beta, r, s, left, width, height, paths = geometry(6)
gamma = 2*r/(1+r)
check(gamma, 1-1/sqrt(2))
check((1/(beta-1)+1/s)/(beta-r), 0.25)
assert cos(pi/6)/8-1/64 > 0.09


def cylinders(state, turns, offset=0, scale=1, sides=(), word=()):
    j = state[-1]
    if not turns:
        density = height[state[0]]/(beta-r)
        yield ((state, sides), word, offset+scale*left[j],
               scale*width[j], density)
        return
    for i, a, k in paths:
        if j != i:
            continue
        event = i == k == 0 and a in (1, 3)
        label = (a-2,) if event else ()
        yield from cylinders(state+(k,), turns-1, offset+scale*r*a,
                             scale*r, sides+(event,), word+label)


# V here contains only states/flags up through n, never data after n.
# Its finite-cell guess probability is a lower bound on the full one.
def predictor(records, bits):
    buckets = defaultdict(lambda: defaultdict(float))
    bins = 2**bits
    for side, word, lo, length, density in records:
        hi = lo+length
        for j in range(floor(lo*bins), floor(hi*bins)+1):
            area = min(hi, (j+1)/bins)-max(lo, j/bins)
            if area > 0:
                buckets[side, j][word] += area*density
    entropy, hits, weights = [], [], []
    for (side, _), table in buckets.items():
        weights.append(fsum(table.values()))
        hits.append(max(table.values()))
        if bits == 0:
            assert len(table) == 2**sum(side[1])
            check(min(table.values()), max(table.values()))
        entropy.extend(w*log2(weights[-1]/w) for w in table.values())
    check(fsum(weights), 1.0)
    return fsum(entropy), fsum(hits)


for n in range(1, 7):
    records = [rec for i in (0, 1) for rec in cylinders((i,), n)]
    old_H, old_P = float("inf"), 0.0
    for b in sorted({0, n, 2*n, round(log2(beta)*n)}):
        H, P = predictor(records, b)
        assert H <= old_H+1e-10 and P >= old_P-1e-10
        if b == 0:
            check(H, n*gamma)
            check(P, (1-gamma/2)*(5*r)**(n-1))
        old_H, old_P = H, P
    print(f"B3/B7 n={n} cylinders={len(records)} b={b} finite_H={H:.7f} finite_hit={P:.7f}")


for m in range(1, 9):
    # Underlying x-interval and a fixed negative bias in B8.
    delta = 1.2*s*r**m
    assert s*r**m <= delta < s*r**(m-1)
    assert 0 < r-delta < r+s*r**m-delta < r
    for j in range(m):
        lo = r if j == 0 else 0
        hi = lo+s*r**(m-j)
        digit = int(j == 0)
        check(beta*lo-digit, 0)
        check(beta*hi-digit, s*r**(m-j-1))

for n in (1, 2, 5, 10, 20, 100, 500):
    I0 = 1/16
    t = expm1(n)/I0
    check(log1p(I0*t), n)
    eta = I0/cosh(n)
    check(acosh(I0/eta), n)
print(f"B2-B11 checks passed, gamma={gamma:.12f}, bits/turn={log2(beta):.12f}")
