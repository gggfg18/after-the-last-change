"""Finite orbit laws, projection tests and cutoff bounds. Python 3, stdlib only.

Symbol 0 is stopping. The other symbols are possible orientations, acted
on by the same permutation in all copies unless specified otherwise.
All probabilities use rational arithmetic. Only logs and roots use floats.
"""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, fsum, log, prod, sqrt


def push(law, mapping):
    out = defaultdict(Q)
    for x, p in law.items():
        if p:
            out[mapping(x)] += p
    assert sum(out.values()) == 1
    return dict(out)


def group(m):
    return [(0,) + p for p in permutations(range(1, m))]


def rep(x, G):
    return min(tuple(g[i] for i in x) for g in G)


def quotient(mu, G):
    return push(mu, lambda x: rep(x, G))


def lift(P, G):
    U = {}
    for x, p in P.items():
        orbit = {tuple(g[i] for i in x) for g in G}
        assert x == min(orbit) and orbit.isdisjoint(U)
        U.update({y: p / len(orbit) for y in orbit})
    assert quotient(U, G) == P
    return U


def iid(p, n):
    return {x: prod(p[i] for i in x)
            for x in product(range(len(p)), repeat=n)}


def tv(a, b):
    return sum(abs(a.get(x, 0) - b.get(x, 0)) for x in a.keys() | b.keys()) / 2


def kl(a, b):
    return fsum(float(p) * log(p / b[x]) for x, p in a.items() if p)


def proj(mu, J):
    return push(mu, lambda x: tuple(x[i] for i in J))


def cutoff(P, m, n):
    G = group(m)
    U = iid([Q(1, m)] * m, n)
    R = quotient(U, G)
    M = len(R)
    mu = lift(P, G)
    B = M * max(P.values())
    D = kl(mu, U)
    cap = log(m**n * B / M)
    assert abs(kl(P, R) - D) < 1e-12
    assert D <= cap + 1e-12 and cap <= log(len(G) * B) + 1e-12
    for k in range(1, n + 1):
        pk = quotient(proj(mu, range(k)), G)
        rk = quotient(proj(U, range(k)), G)
        for J in combinations(range(n), k):
            assert quotient(proj(P, J), G) == pk
            assert lift(pk, G) == proj(mu, J)
        assert kl(pk, rk) <= k * D / n + 1e-12
        assert tv(pk, rk) <= sqrt(k * cap / (2*n)) + 1e-12
    return B


def counterexamples():
    G = group(3)
    for n in range(1, 6):
        U = iid([Q(1, 3)] * 3, n)
        P = quotient(U, G)
        assert len(P) == (3**n + 1)//2
        assert proj(P, [0])[(0,)] == Q(1, 3)
        assert cutoff(P, 3, n) <= len(G)
        # Independent coordinate renaming removes all relative orientations.
        local = lambda x: tuple(int(i != 0) for i in x)
        separate = {y: Q(1, 2**n) for y in {local(x) for x in U}}
        assert separate == iid([Q(1, 2)] * 2, n)
        # Equal orbit weights at THIS cutoff fail as a family.
        equal = {x: Q(1, len(P)) for x in P}
        assert proj(equal, [0])[(0,)] == Q(3**(n-1) + 1, 3**n + 1)
        assert cutoff(equal, 3, n) == 1
        # Exponential preference allows a biased, projective product law.
        tilted = quotient(iid([Q(1, 2), Q(1, 4), Q(1, 4)], n), G)
        assert cutoff(tilted, 3, n) == Q(3**n + 1, 2**(n+1))
        # Prefix consistency alone does not control the first coordinate.
        first = quotient({x: 3*p for x, p in U.items() if x[0] == 0}, G)
        assert len(P) * max(first.values()) <= 3 * len(G)
        if n > 1:
            assert proj(first, range(n-1)) == last
            assert proj(first, [0]) != proj(first, [1])
        last = first
    print("Stop probability: shared frame 1/3, independent frames 1/2.")
    print("Tested biased products, prefix-only laws and cutoff equal weights N=1..5.")


def stabilizers():
    # S3 acting on three directions plus a fixed stop.
    G = group(4)
    H = {frozenset(G): Q(1, 5), frozenset([G[0]]): Q(1, 2)}
    for i in (1, 2, 3):
        H[frozenset(g for g in G if g[i] == i)] = Q(1, 10)
    fixed = {h: {i for i in range(4) if all(g[i] == i for g in h)} for h in H}
    for n in range(1, 5):
        mu, sets = {}, defaultdict(set)
        for x in product(range(4), repeat=n):
            st = frozenset(g for g in G if all(g[i] == i for i in x))
            sets[st].add(x)
            mu[x] = sum(H[h] / len(F)**n for h, F in fixed.items() if h <= st)
        P = quotient(mu, G)
        by_order = defaultdict(set)
        for x, p in P.items():
            by_order[sum(all(g[i] == i for i in x) for g in G)].add(p)
        assert all(len(s) == 1 for s in by_order.values())
        assert cutoff(P, 4, n) >= len(quotient(iid([Q(1, 4)]*4, n), G)) * H[frozenset(G)]
        if n > 1:
            assert proj(mu, range(n-1)) == last
        last = mu
        for h, layer in sets.items():
            assert len({mu[x] for x in layer}) == 1
            F = fixed[h]
            missed = 1 - Q(len(layer), len(F)**n)
            bound = sum(Q(sum(g[i] == i for i in F), len(F))**n
                        for g in G if g not in h)
            assert 0 <= missed <= bound
    print("S3: five possible stabilizers, mixture, projection and entropy bounds verified.")
    # Under S3, a pair breaks all extra symmetries precisely when it
    # contains two distinct nonzero directions. Use the n=4 mixture.
    def breaks(pair):
        return 0 not in pair and pair[0] != pair[1]
    p = sum(w for x, w in P.items() if breaks(x[:2]))
    both = sum(w for x, w in P.items() if breaks(x[:2]) and breaks(x[2:]))
    q = Q(6, 16)
    c = both - p*p
    a = H[frozenset([G[0]])]
    assert p == a*q and both == a*q*q and c/(p*p+c) == 1-a
    # A uniformly random transposition fixes m-2 out of m directions.
    # Its mixture covers every short tuple up to m-2, but misses all bases.
    for m in (3, 4, 5):
        alphabet = range(m+1)
        pairs = list(combinations(range(1, m+1), 2))
        for k in (m-2, m-1):
            support = {x for pair in pairs
                       for x in product(set(alphabet)-set(pair), repeat=k)}
            assert (len(support) == (m+1)**k) == (k == m-2)
            assert all(len(set(x)-{0}) <= m-2 for x in support)
    print("S3: two-block base test p=%s, covariance=%s, excluded mass=%s." %
          (p, c, c/(p*p+c)))


def majority():
    for n in range(1, 10, 2):
        mu = {x: Q(2, 2**n) for x in product(range(2), repeat=n) if sum(x) > n//2}
        bias = proj(mu, [0])[(1,)] - Q(1, 2)
        assert bias == Q(comb(n-1, n//2), 2**n)
        assert cutoff(mu, 2, n) == 2
    for n in (101, 1001, 10001):
        bias = Q(comb(n-1, n//2), 2**n)
        assert .39 < sqrt(n)*bias < .4
    print("Odd majority cutoff: N^0.5 times the single-copy bias at 10001 = %.7f." %
          (sqrt(n)*bias))


def base_cutoff():
    G = group(4)
    q = Q(6, 16)
    for n in (4, 5):
        U = iid([Q(1, 4)] * 4, n)
        full = lambda x: len(set(x)-{0}) >= 2
        eps = sum(w for x, w in U.items() if not full(x))
        assert eps <= sum(Q(sum(i == j for i, j in enumerate(g)), 4)**n
                          for g in G if g != G[0])
        for alpha in (Q(1, 3), Q(1), 1/(1-eps)):
            # No equality is imposed on nonfree orbits. Both signs of
            # covariance are possible when the family ends at n.
            mu = {x: alpha*w for x, w in U.items() if full(x)}
            mu[(0,)*n] = 1 - alpha*(1-eps)
            P = quotient(mu, G)
            p = sum(w for x, w in P.items() if full(x[:2]))
            both = sum(w for x, w in P.items() if full(x[:2]) and full(x[2:4]))
            c = both - p*p
            assert p == alpha*q and both == alpha*q*q
            assert tv(P, quotient(U, G)) <= 1 - (1-eps)*min(1, alpha)
            assert tv(mu, U) <= eps + max(0, c)/(p*p+c)
    print("Finite base cutoff with arbitrary nonfree masses: both covariance signs.")


if __name__ == "__main__":
    counterexamples()
    stabilizers()
    base_cutoff()
    majority()
