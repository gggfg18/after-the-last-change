"""F3-F7. Finite checks of the phase maps, not a long FLRW integration.

Both cases use exact rational arithmetic. The variable case chooses the
positive excess r on window j of round n as -log(1-d)/log(base), where
d=2^(-12-10*n-3*j), j=0,1,2. It can be smoothly interpolated between
the disjoint windows. Integrating (1+r) g_j gives h=1+r on that window
and base^(-h)=(1-d)/base. Thus the excesses are summable. This is a
test schedule for the algebra; it is not asserted to solve the q ODE.
Every tested sequence has an infinite eventually constant right tail.
"""
from fractions import Fraction as F
from itertools import product
from math import prod

A = F(2, 3)
N = 8
EXTRA = (1, -1, -1, 1, -1, 1)  # Remaining symbols are all +1.
ROUNDS = N + len(EXTRA)
ALPHABET = (-1, 1)


def weights(n, variable):
    return tuple((F(1) - (F(1, 2**(12+10*n+3*j)) if variable else 0)) / base
                 for j, base in enumerate((4, 4, 16)))


def bit(value):
    assert abs(value) >= F(1, 4)  # No evaluation in the transition strip.
    return 1 if value > 0 else -1


def build_history(prefix, coeff):
    symbols = prefix + EXTRA + (1,)
    n = len(coeff)
    # The constant tail has exactly X_n=A since the weights telescope.
    future = [A]*(n+1)
    for i in reversed(range(n)):
        l = coeff[i][1]
        future[i] = l*future[i+1]+(1-l)*A*symbols[i]
        assert A/2 <= symbols[i]*future[i] <= A
    # Independently compute F3 as a sum with the exact final tail.
    power, total = F(1), F(0)
    for i, (_, l, _) in enumerate(coeff):
        total += power*(1-l)*symbols[i]
        power *= l
    assert A*(total+power) == future[0]

    # Run forward without consulting any new input symbols.
    x, y, c = future[0], F(0), F(0)
    history = [(x, y, c)]
    for i, (p, l, w) in enumerate(coeff):
        assert 0 < p <= F(1, 4) and 0 < l <= F(1, 4) and 0 < w <= F(1, 16)
        y = A*bit(x) + (y-A*bit(x))*p
        assert A/2 <= y*symbols[i] <= A
        x = A*bit(y) + (x-A*bit(y))/l
        assert x == future[i+1] and abs(x) <= A
        target = bit(x)*bit(y)
        c = target + (c-target)*w
        assert F(7, 8) <= c*symbols[i]*symbols[i+1] <= 1
        history.append((x, y, c))

    # F6 inversion from the current Y only, stopping at the blank.
    y = history[N][1]
    decoded = []
    for p, _, _ in reversed(coeff[:N]):
        decoded.append(bit(y))
        y = (y-(1-p)*A*decoded[-1])/p
    assert y == 0 and tuple(reversed(decoded)) == prefix
    return history


def suffix_bound(histories, coeff):
    # Exact minimum separation over distinct k-letter suffixes. It suffices
    # to examine adjacent real values with different suffix labels.
    ordered = sorted((h[N][1], w) for w, h in histories.items())
    assert len({x for x, _ in ordered}) == 2**N
    for k in range(1, N+1):
        j = N-k
        closest = min(z-y for (y, a), (z, b) in zip(ordered, ordered[1:])
                      if a[j:] != b[j:])
        P = prod(v[0] for v in coeff[j+1:N])
        p = coeff[j][0]
        H = prod(v[0] for v in coeff[:j+1])
        assert closest == 2*A*P*(1-2*p+H)
        assert A*P <= closest <= 2*A*F(1, 4)**(k-1)
        if all(v[0] == F(1, 4) for v in coeff):
            assert closest/2 == F(1, 3)*F(1, 4)**(k-1)+A*F(1, 4)**N
    return closest/2


def twin_checks(histories, coeff):
    # Each pair differs only in the j-th letter. The common continuation
    # still flips sign repeatedly in EXTRA. X matches at the start and end
    # of each later gate; for an affine gate the complete arc then matches.
    pairs = 0
    for word, u in histories.items():
        for j, symbol in enumerate(word):
            if symbol > 0:
                continue
            v = histories[word[:j]+(1,)+word[j+1:]]
            k = N-j
            assert all(u[i][0] != v[i][0] for i in range(j+1))
            assert all(u[i][0] == v[i][0] for i in range(j+1, ROUNDS+1))
            assert abs(u[0][0]-v[0][0]) == (
                2*A*(1-coeff[j][1])*prod(z[1] for z in coeff[:j]))
            assert bit(u[j+1][1]) != bit(v[j+1][1])
            assert bit(u[j+1][2]) != bit(v[j+1][2])
            dy = abs(u[N][1]-v[N][1])
            dc = abs(u[N][2]-v[N][2])
            assert dy == 2*A*(1-coeff[j][0])*prod(z[0] for z in coeff[j+1:N])
            assert dy <= 2*A*F(1, 4)**(k-1)
            if k >= 2:
                assert dc <= 2*F(1, 16)**(k-2)
            for n in range(N, ROUNDS):
                p, _, w = coeff[n]
                dy, dc = p*dy, w*dc
                assert abs(u[n+1][1]-v[n+1][1]) == dy
                assert abs(u[n+1][2]-v[n+1][2]) == dc
            pairs += 1
    assert pairs == N * 2**(N-1)
    return pairs


def intervals(n, k, variable):
    rows = []
    for suffix in product(ALPHABET, repeat=k):
        a,b = -A,A
        for i, symbol in enumerate(suffix, n-k):
            p = weights(i, variable)[0]
            a,b = p*a+(1-p)*A*symbol, p*b+(1-p)*A*symbol
        rows.append((a,b))
    return rows


def undated_decoder():
    # Check F7 with any initial Y in [-A,A], not just attainable prefixes.
    for k in range(1, N+1):
        model = intervals(k, k, False)
        ordered = sorted(model)
        gap = min(y-b for (_, b), (y, _) in zip(ordered, ordered[1:]))
        assert gap == A*F(1, 4)**(k-1)
        # One fixed table: epsilon=gap/3, independent of round number.
        last = None
        for n in (k, k+1, k+4):
            actual = intervals(n, k, True)
            diff = max(abs(x-y) for m, a in zip(model, actual) for x, y in zip(m, a))
            if last is not None:
                assert diff < last
            last = diff
        assert diff < gap/2-gap/3
    print("F7: exact decoded interval tests k=1..%d; maximum-k late drift %.3g"
          % (N, float(diff)))


def main():
    for variable in (False, True):
        coeff = [weights(n, variable) for n in range(ROUNDS)]
        runs = {prefix:build_history(prefix, coeff)
                for prefix in product(ALPHABET,repeat=N)}
        radius = suffix_bound(runs, coeff)
        pairs = twin_checks(runs, coeff)
        print("F3-F7: %s, %d prefixes, %d one-bit pairs; k=%d threshold %.12g"
              % ("summable excess" if variable else "h=1", len(runs),
                 pairs, N, float(radius)))
    undated_decoder()


if __name__ == '__main__':
    main()
