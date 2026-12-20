"""Finite diagnostics for the static inverse problem. Run with python -B -W error."""
from itertools import combinations, product
from math import pi, sin, sqrt

import numpy as np


def close(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=2e-11)


def local_dimension(h, edges):
    """Real dimension of the supported Hermitian solutions of [h,k]=0."""
    n = len(h)
    basis = [np.diag(row) for row in np.eye(n)]
    for i, j in edges:
        for value in (1, 1j):
            k = np.zeros_like(h, dtype=complex)
            k[i, j], k[j, i] = value, value.conjugate()
            basis.append(k)
    columns = np.column_stack([(h @ k - k @ h).ravel() for k in basis])
    matrix = np.vstack((columns.real, columns.imag))
    return len(basis) - np.linalg.matrix_rank(matrix, tol=1e-10)


def tree_edges(code):
    # Decode a labelled tree by removing the least remaining leaf each time.
    vertices = set(range(len(code) + 2))
    for i, j in enumerate(code):
        leaf = min(vertices.difference(code[i:]))
        yield leaf, j
        vertices.remove(leaf)
    yield tuple(sorted(vertices))


def trees():
    h = np.array([[0., 1., 0.], [1., 2., 1.], [0., 1., 0.]])
    e, q = np.linalg.eigh(h)
    close(e, [1 - sqrt(3), 0, 1 + sqrt(3)])
    # q has eigenvectors as columns. Solve k[0,2]=0 for spectrum (0,1,a).
    close(q.T @ q, np.eye(3))
    close(q @ np.diag(e) @ q.T, h)
    a = -q[0, 1] * q[2, 1] / (q[0, 2] * q[2, 2])
    close(a, 3 + sqrt(3))
    close(q @ np.diag([0, 1, a]) @ q.T, (h - e[0]*np.eye(3)) / (e[1]-e[0]))
    assert local_dimension(h, [(0, 1), (1, 2)]) == 2
    count = 0
    for n in range(2, 6):
        for code in product(range(n), repeat=n-2):
            edges = list(tree_edges(code))
            k = np.diag(np.arange(n, dtype=complex))
            for i, j in edges:
                k[i, j] = (i+1) + 1j*(j+1)
                k[j, i] = k[i, j].conjugate()
            assert local_dimension(k, edges) == 2
            # Commutator curvature lower bound for the site projections.
            b = np.zeros_like(k)
            for p in map(np.diag, np.eye(n)):
                c = k @ p - p @ k
                b += c.conj().T @ c
            off = k - np.diag(k.diagonal())
            lower = np.min(np.sum(abs(off)**2, axis=0))
            assert np.linalg.eigvalsh(b)[0] >= lower - 1e-10 > 0
            count += 1
    assert count == 145
    print(f"Open chain ratio {a:.9f}; {count} labelled trees: dimension 2, positive site curvature.")
    return h


def radical_sign(x, y, d):
    """Exact sign of x + y sqrt(d), where d is 2 or 3."""
    if not x or not y or x*y > 0:
        return (x+y > 0) - (x+y < 0)
    return (1 if x > 0 else -1) * (1 if x*x > d*y*y else -1)


def square_and_order():
    x = np.array([[0, 1], [1, 0]])
    a, b = np.kron(x, np.eye(2)), np.kron(np.eye(2), x)
    edges = [(0, 1), (0, 2), (1, 3), (2, 3)]
    q = np.kron(*([np.array([[1., 1.], [-1., 1.]]) / sqrt(2)] * 2))
    close(q.T @ q, np.eye(4))
    for d in (2, 3):
        h = a + sqrt(d)*b
        assert local_dimension(h, edges) == 3
        close(q.T @ h @ q, np.diag([i + sqrt(d)*j for i, j in product((-1, 1), repeat=2)]))
    # In the shared product eigenbasis the two positive-sign counts suffice.
    # Differences of the two counts range independently from -n to n.
    for dx, dy in product(range(-12, 13), repeat=2):
        for d in (2, 3):
            assert (radical_sign(dx, dy, d) == 0) == (dx == dy == 0)
    # For (0,1,sqrt(d)) the two non-ground counts sum to at most n.
    first = None
    for n in range(1, 13):
        counts = [(i, j) for i in range(n+1) for j in range(n+1-i)]
        for (i, j), (k, l) in combinations(counts, 2):
            s, t = (radical_sign(i-k, j-l, d) for d in (2, 3))
            assert s*t != 0
            if s != t and first is None:
                first = n
    assert first == 3 and radical_sign(3, -2, 2) == 1 and radical_sign(3, -2, 3) == -1
    print("Square dimension 3; equal-energy blocks checked through n=12; qutrit order first differs at n=3.")


def torus():
    # Pairs represent a + b sqrt(2). All congruences here are exact.
    def mul(x, y):
        a, b = x
        c, d = y
        return a*c + 2*b*d, a*d + b*c

    v, w = ((1, 0), (0, 1)), ((1, 0), (1, 1))
    t, u = [(0, 0), (1, 0), (-1, 1)], [(0, 0), (1, 0), (-2, 1)]
    for i, shifts in enumerate([(0, 0), (0, -1), (1, 2)]):
        for j, m in enumerate(shifts):
            a, b = mul(t[i], v[j])
            c, d = mul(u[i], w[j])
            assert (a-c, b-d) == (m, 0)
    for i, j in combinations(range(3), 2):
        assert any(mul(t[i], x)[1] != mul(t[j], x)[1] for x in v)
    for times, order in [(t, (0, 2, 1)), (u, (2, 0, 1))]:
        for i, j in zip(order, order[1:]):
            assert radical_sign(times[j][0]-times[i][0], times[j][1]-times[i][1], 2) > 0
    print("Torus: three distinct common points, order 0<2<1 versus 2<0<1 (exact).")


def gate_threshold(h):
    # Numerically recover a real qutrit's variance quartic from a binary
    # tolerance predicate on rank-one phase gates. No experimental data.
    eps = 2.1
    exponents = [p for p in product(range(5), repeat=3) if sum(p) == 4]

    def monomials(v):
        return np.prod(v**np.asarray(exponents), axis=1)

    def accepted(p, theta):
        u = np.eye(3) + np.expm1(1j*theta)*p
        return np.linalg.norm(u.conj().T @ h @ u - h, ord=2) <= eps

    rows, data = [], []
    for x, y in product(range(-4, 5), repeat=2):
        v = np.array([x, y, 3.])
        v /= np.linalg.norm(v)
        p = np.outer(v, v)
        if accepted(p, pi):
            continue
        lo, hi = 0., pi
        for _ in range(52):
            mid = (lo + hi)/2
            if accepted(p, mid):
                lo = mid
            else:
                hi = mid
        rows.append(monomials(v))
        data.append((eps/(2*sin(hi/2)))**2)
    coefficients, _, rank, _ = np.linalg.lstsq(rows, data, rcond=None)
    assert rank == len(exponents) == 15
    e, q = np.linalg.eigh(h)
    for i, j in combinations(range(3), 2):
        v = (q[:, i] + q[:, j])/sqrt(2)
        close(4*monomials(v) @ coefficients, (e[i]-e[j])**2)
    print("Simulated tolerance gates: quartic rank 15; all three squared gaps recovered.")


if __name__ == "__main__":
    chain = trees()
    square_and_order()
    torus()
    gate_threshold(chain)
