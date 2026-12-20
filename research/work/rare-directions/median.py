"""Exact rational checks of the dimension bound. Only the Python standard library is used.

C[i][j] is flow of a + channel. Its reverse has the same flow and scores -1.
Hid is symmetric, with no score. Diagonal entries vanish. Multiplying all flows
by one small common factor permits any strictly positive stationary law and
an exit-rate ceiling of one. It leaves both counted-step laws unchanged.
"""
from fractions import Fraction as F
from random import Random


def zeros(n):
    return [[0 for _ in range(n)] for _ in range(n)]


def solve(a, b):
    """Exact Gauss-Jordan solve, multiple right hand sides."""
    n = len(a)
    tab = [list(map(F, x+y)) for x, y in zip(a, b)]
    for i in range(n):
        pivot = tab[i][i]
        assert pivot > 0  # symmetric positive definite
        tab[i] = [x/pivot for x in tab[i]]
        for j in range(n):
            c = tab[j][i]
            if j != i and c:
                tab[j] = [x-c*y for x, y in zip(tab[j], tab[i])]
    return [row[n:] for row in tab]


def count_laws(C, Hid=None):
    """Return kernels for the first counted jump, with and without hidden waiting.

    All hidden components used here can reach some counted endpoint. When a
    state cannot itself issue a counted jump its forced row is absent.
    """
    d = len(C)
    Hid = zeros(d) if Hid is None else Hid
    both = [C[i]+[C[j][i] for j in range(d)] for i in range(d)]
    D = list(map(sum, both))
    H = [[D[i]+sum(Hid[i]) if i == j else -Hid[i][j] for j in range(d)]
         for i in range(d)]
    assert all(Hid[i][j] == Hid[j][i] and Hid[i][j] >= 0 and C[i][j] >= 0
               for i in range(d) for j in range(d))
    raw = solve(H, both) if Hid != zeros(d) else None
    forced = [[F(x, D[i]) for x in row] if D[i] else [] for i, row in enumerate(both)]
    if raw is None:
        raw = forced
    assert all(sum(row) == 1 and min(row) >= 0 for row in raw)
    def sparse(rows):
        return [[(j % d, 1 if j < d else -1, p) for j, p in enumerate(row) if p]
                for row in rows]
    return sparse(raw), sparse(forced)


def step(kernel, previous):
    """Backwards recurrence for every score, including failed directions."""
    out = []
    for row in kernel:
        law = {}
        for j, sign, p in row:
            for score, q in previous[j].items():
                law[score+sign] = law.get(score+sign, 0)+p*q
        assert not row or sum(law.values()) == 1
        out.append(law)
    return out


def tail(law, k):
    return sum(q for s, q in law.items() if s >= k)


def hidden_tests():
    rng = Random(168433)
    totals = [0, 0, 0]
    for d in range(2, 8):
        for sample in range(5):
            c, h = zeros(d), zeros(d)
            active = d-1 if sample == 0 and d >= 3 else d
            for i in range(d):
                for j in range(i+1, d):
                    if j < active:
                        c[i][j] = rng.randint(1, 60)
                        c[j][i] = rng.randint(0, 60) if sample % 2 else 0
                    if sample != 3:
                        h[j][i] = h[i][j] = rng.randint(1, 50)
            raw, force = count_laws(c, h)
            prev = [{0: F(1)} for _ in range(d)]
            for n in range(1, 16):
                for row in force:
                    for j, sign, _ in row:
                        # Only the exact current channel is specified.
                        assert 2*tail(prev[j], d+1-sign) < 1
                        totals[2] += 1
                forced = step(force, prev)
                prev = step(raw, prev)
                for mode, laws in enumerate((prev, forced)):
                    for law in laws:
                        if law:
                            assert 2*tail(law, d) < 1
                            assert 2*sum(q for s, q in law.items() if s <= -d) < 1
                            totals[mode] += 1
    print('Strict dimension bounds, ordinary, forced and exact channel:', totals)


def equality_tests():
    # d=k+1, n=k. Every successful history must take k positive jumps.
    # The consecutive rightward probabilities telescope to exactly 1/2.
    for k in range(2, 16):
        c = zeros(k+1)
        flow = 1
        for i in range(k):
            if i:
                flow *= k+i-2
            c[i][i+1] = flow
        raw, force = count_laws(c)
        prev = [{0: F(1)} for _ in c]
        for _ in range(k-1):
            prev = step(raw, prev)
        for law in (step(force, prev), step(raw, prev)):
            assert tail(law[0], k) == F(1, 2)
    # Opposite parallel channels give unbiased signs on two states.
    raw, force = count_laws([[0, 1], [1, 0]], [[0, 2], [2, 0]])
    prev = [{0: F(1)}, {0: F(1)}]
    for n in range(1, 16):
        forced = step(force, prev)
        prev = step(raw, prev)
        if n % 2:
            assert tail(prev[0], 1) == tail(forced[0], 1) == F(1, 2)
    print('Boundary k=d-1: 22 exact half-probability checks passed.')


def constructions():
    R = 10000
    totals = [0, 0]
    for k in range(1, 16):
        for specify_channel in (False, True):
            if k == 1 and specify_channel:
                continue  # no physical self jumps
            d = k if specify_channel else k+1
            c = zeros(d)
            for i in range(d-1):
                c[i][i+1] = R**(i+1)
            if specify_channel:
                # A rare closing jump 2 -> 0 is forced in reversed order.
                # d=2 uses a separate parallel channel with opposite sign.
                c[min(2, d-1)][0] = 1
            raw, force = count_laws(c)
            prev = [{0: F(1)} for _ in c]
            for n in range(1, 16):
                before = prev
                prev = step(raw, before)
                if n < k or (n-k) % 2:
                    continue
                if specify_channel:
                    assert tail(before[0], k-1) > F(99, 100)
                    totals[1] += 1
                else:
                    forced = step(force, before)
                    # For the ordinary task take initial equilibrium mass
                    # 99.9% at 0. The other initial states need not help.
                    assert F(999, 1000)*tail(prev[0], k) > F(99, 100)
                    assert tail(forced[0], k) > F(99, 100)
                    totals[0] += 1
    print('Attaining examples above 99% at each compatible threshold:', totals)


if __name__ == '__main__':
    hidden_tests()
    equality_tests()
    constructions()
