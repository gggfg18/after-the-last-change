"""Exact finite-word checks and finite LP diagnostics for unclocked event tables.

Run with python -B -W error root_test.py. Time labels never enter. The integer
positions below count adjacent occurrences in an oriented word. In the padded
window tests -1 is a sentinel; it is not an event.
"""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product

import numpy as np
from scipy.optimize import linprog


def near(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=2e-9)


def hall_check(r, edges):
    """Compare the actual symmetric-fill LP to its independent-set formula."""
    n = len(r)
    inc = np.zeros((n, len(edges)))
    for k, (u, v) in enumerate(edges):
        inc[u, k] = inc[v, k] = 1
    deficit = sum(r)
    if edges:
        opt = linprog(-2 * np.ones(len(edges)), A_ub=inc, b_ub=r)
        assert opt.success
        deficit += opt.fun
    max_deficit = 0
    independent = 0
    for mask in range(1 << n):
        u = {i for i in range(n) if mask & (1 << i)}
        nb = {j for a, b in edges for i, j in ((a, b), (b, a)) if i in u}
        delta = sum(r[i] for i in u) - sum(r[j] for j in nb)
        max_deficit = max(max_deficit, delta)
        if u.isdisjoint(nb):
            independent = max(independent, delta)
    near(deficit, max_deficit)
    near(deficit, independent)
    return deficit


def static_checks():
    # Rank-one configurations. J_ij=2 Im(conj(psi_j) H_ji psi_i).
    triangle = list(combinations(range(3), 2))
    j = 1/8
    for p, expected in [(np.array([.5, .25, .25]), j),
                        (np.ones(3)/3, 0)]:
        psi = np.sqrt(p)
        J = j * np.array([[0, 1, -1], [-1, 0, 1], [1, -1, 0]])
        L = 3*np.eye(3)-np.ones((3, 3))
        H = (L-.5j*J)/np.outer(psi, psi)
        near(H @ psi, 0)
        near(H.conj().T, H)
        assert np.linalg.eigvalsh(H)[1] > 1
        near(2*np.imag(H.T*np.outer(psi, psi)), J)
        r = p - np.maximum(J, 0).sum(1)
        near(hall_check(r, triangle), expected)
    print("Same stationary current, two root laws: minimum end probabilities 1/8 and 0.")
    count = 0
    for n in (2, 3, 4):
        all_edges = list(combinations(range(n), 2))
        for bits in product((0, 1), repeat=len(all_edges)):
            edges = [e for bit, e in zip(bits, all_edges) if bit]
            for r in (np.ones(n), np.arange(n), np.arange(1, n+1)**2):
                hall_check(r/sum(r), edges)
                count += 1
    print(f"Hall deficit = symmetric-fill LP for {count} finite examples.")


def absorption(Qmat):
    # Probability of ever encountering a missing transition. Restrict the
    # linear system to vertices from which a loss is reachable.
    loss = 1 - Qmat.sum(1)
    live = loss > 1e-10
    for _ in range(len(loss)):
        live |= Qmat[:, live].sum(1) > 1e-10
    out = np.zeros_like(loss)
    if live.any():
        M = Qmat[live][:, live]
        out[live] = np.linalg.solve(np.eye(len(M)) - M, loss[live])
    return out


def interval(p, F):
    """Bound the bi-infinite mass. Check both extremal constructions."""
    n = len(p)
    near(p.sum(), 1)
    assert p.min() > 0 and F.min() >= 0
    end, start = p-F.sum(1), p-F.sum(0)
    assert min(end.min(), start.min()) > -1e-10
    # Weak components with end loss have zero survival for the Markov law.
    reach = np.logical_or(F > 0, F.T > 0) | np.eye(n, dtype=bool)
    for k in range(n):
        reach |= reach[:, [k]] & reach[[k], :]
    death = (reach @ end > 1e-10).astype(float)
    near(absorption(F/p[:, None]), death)
    near(absorption(F.T/p[:, None]), death)
    lo = p @ (1 - death)

    # Maximal circulation. The remaining nonnegative flow must be acyclic.
    I, J = np.nonzero(F)
    X = np.zeros_like(F)
    if len(I):
        A = np.eye(n)[:, I] - np.eye(n)[:, J]
        opt = linprog(-np.ones(len(I)), A_eq=A, b_eq=np.zeros(n),
                      bounds=[(0, F[i, j]) for i, j in zip(I, J)])
        assert opt.success
        X[I, J] = opt.x
    near(X.sum(0), X.sum(1))
    hi = X.sum()
    assert hi >= lo-1e-9
    residual = F-X
    assert residual.min() >= -1e-9
    paths = residual > 1e-10
    for k in range(n):
        paths |= paths[:, [k]] & paths[[k], :]
    assert not paths.diagonal().any()
    # Independently propagate the source mass along all finite paths.
    finite = p-X.sum(1)
    Qmat = np.divide(residual, finite[:, None], out=np.zeros_like(F),
                     where=finite[:, None] > 1e-10)
    arrivals = np.linalg.solve(np.eye(n)-Qmat.T, start)
    near(arrivals, finite)
    near(arrivals*(1-Qmat.sum(1)), end)
    near(X + arrivals[:, None]*Qmat, F)
    near(arrivals.sum(), 1-hi)
    return lo, hi


def windows(laws, R):
    """Return exact root-window and outgoing neighboring-window masses.

    Each component is a directed three-cycle word. Its start phase is
    uniform. A finite word has a uniform root. A bi-infinite periodic word
    has a uniform phase at the root, never a uniform integer position.
    """
    p, F = defaultdict(Q), defaultdict(Q)
    for size, weight in laws:
        for a in range(3):
            for u in range(size or 1):
                def block(c):
                    return tuple((a+i) % 3 if size is None or 0 <= i < size else -1
                                 for i in range(c-R, c+R+1))
                w = weight/(3*(size or 1))
                p[block(u)] += w
                if size is None or u+1 < size:
                    F[block(u), block(u+1)] += w
    return dict(p), dict(F)


def arrays(tables):
    p, F = tables
    ix = {u: i for i, u in enumerate(sorted(p))}
    M = np.zeros((len(p), len(p)))
    for (u, v), y in F.items():
        assert u[1:] == v[:-1]
        M[ix[u], ix[v]] = float(y)
    return np.array([float(p[u]) for u in ix]), M


def history_checks():
    # Also cover unequal endpoint laws and an isolated eternal component.
    p = np.array([3, 4, 2, 1, 1], dtype=float)/11
    F = np.zeros((5, 5))
    F[0, 1], F[1, 2], F[2, 1], F[3, 4], F[4, 3] = 3, 2, 1, 1, 1
    near(interval(p, F/11), [2/11, 4/11])
    h = Q(1, 10)
    L = 151
    beta = (1-h)*L/(L-1)
    for R in (0, 1, 2, 5, 9):
        m = 2*R+1
        A = [(1, 1-beta), (L, beta)]
        B = [(1, 1-beta), (m, beta*m/L), (None, beta*(L-m)/L)]
        a, b = windows(A, R), windows(B, R)
        assert a == b
        p0, F0 = windows(A, 0)
        assert set(p0.values()) == {Q(1, 3)}
        assert len(F0) == 3 and set(F0.values()) == {(1-h)/3}
        bound = beta*(L-m)/L
        assert sum(w for (u, v), w in a[1].items()
                   if -1 not in u and -1 not in v) == bound
        near(interval(*arrays(a)), [0, float(bound)])
        print(f"R={R}: exact equal rooted windows and pairs; infinite mass from 0 to {bound}.")


def marked_root_checks():
    # The complete random past is a cyclic word determined by a SINGLE phase.
    # Thus each exact past is an atom of mass 1/3, not a zero-probability path.
    h = Q(1, 10)
    for R in (0, 1, 3, 7):
        def data(long_end):
            table, after, before = defaultdict(Q), defaultdict(Q), defaultdict(Q)
            for phase in range(3):
                for end, weight in [(0, h), (long_end, 1-h)]:
                    word = tuple((phase+n) % 3 if end is None or n <= end else -1
                                 for n in range(-R, R+2))
                    table[phase, word] += weight/3
                    before[phase] += weight/3
                    if end is None:
                        after[phase] += weight/3
            assert set(before.values()) == {Q(1, 3)}
            return table, {a: after[a]/before[a] for a in range(3)}
        fa, pa = data(R+1)
        fb, pb = data(None)
        assert fa == fb and set(pa.values()) == {0} and set(pb.values()) == {1-h}
        assert sum(w for (_, word), w in fa.items() if word[R+1] == -1) == h
    print("Marked root: each exact past has mass 1/3; eternal continuation 0 vs 9/10.")


if __name__ == '__main__':
    static_checks()
    history_checks()
    marked_root_checks()
