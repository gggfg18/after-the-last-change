"""Numerical cross-checks of Q1-Q7. Run: python -B -W error paths.py

Use the six permutations for three copies and the m cyclic shifts for m
copies. No construction of a space of dimension m**m or enumeration of
the simple cycles of a graph is needed.
"""
from collections import deque
from itertools import permutations
from math import ceil, e, exp, inf, pi, sqrt, tan

import numpy as np
from numpy.testing import assert_allclose
from scipy.optimize import minimize_scalar
from scipy.stats import binom, poisson


def close(x, y):
    assert_allclose(x, y, atol=3e-12, rtol=3e-11)


def channel(C):
    close(C, C.conj().T)
    close(C.diagonal(), 1)
    assert np.linalg.eigvalsh(C)[0] > -3e-12


def multipliers(C, words):
    """Restriction of the tensor Schur multiplier to a list of words."""
    block = np.ones((len(words), len(words)), dtype=complex)
    for labels in words.T:
        block *= C[labels[:, None], labels]
    return block


def single_paths():
    rng = np.random.default_rng(192)
    for m in (2, 3, 7):
        amplitudes = rng.normal(size=(m, 5))+1j*rng.normal(size=(m, 5))
        amplitudes /= np.linalg.norm(amplitudes, axis=1)[:, None]
        C = amplitudes @ amplitudes.conj().T
        channel(C)
        operators = [np.diag(column) for column in amplitudes.T]
        close(sum(K.conj().T @ K for K in operators), np.eye(m))
        psi = rng.normal(size=m)+1j*rng.normal(size=m)
        psi /= np.linalg.norm(psi)
        states = [np.outer(v, v.conj()) for v in np.eye(m)]
        states.append(np.outer(psi, psi.conj()))
        for state in states:
            direct = sum(K @ state @ K.conj().T for K in operators)
            close(direct, C*state)
        gauge = np.exp(1j*rng.normal(size=m))
        G = np.outer(gauge, gauge.conj())
        labels = np.arange(m)
        pair = np.stack([labels, labels[::-1]])
        close(multipliers(G, pair), 1)
        close(multipliers(C*G, pair), multipliers(C, pair))
    print("Q1-Q2: Kraus, Schur and common phase checks in three dimensions of path space.")


def shortest_witness(C, D):
    """All-roots shortest-path trees, with a complex phase at each node.

    An inconsistent edge closes a nontrivial walk via the root. Conversely
    root the search anywhere on a shortest inconsistent cycle. At least
    one of its edges disagrees with the tree phases, and the two endpoint
    depths plus one are at most the cycle length.
    """
    if not np.allclose(abs(C), abs(D), atol=1e-12, rtol=1e-12):
        return 2
    graph = [[(j, D[i, j]/C[i, j]) for j in range(len(C))
              if i != j and C[i, j] != 0] for i in range(len(C))]
    best = inf
    for root in range(len(C)):
        path = {root: (0, 1.)}
        queue = deque([root])
        while queue:
            i = queue.popleft()
            d, u = path[i]
            for j, w in graph[i]:
                if j not in path:
                    path[j] = (d+1, u*w)
                    queue.append(j)
                elif abs(u*w-path[j][1]) > 1e-10:
                    best = min(best, d+path[j][0]+1)
    return best


def residue_walk(mask, phase, modulus):
    """Independent BFS on (vertex, accumulated phase modulo modulus)."""
    neighbors = [np.flatnonzero(row).tolist() for row in mask]
    best = inf
    for root in range(len(mask)):
        queue, seen = deque([(root, 0, 0)]), {(root, 0)}
        while queue:
            i, k, dist = queue.popleft()
            if dist >= best:
                continue
            for j in neighbors[i]:
                r = (k+phase[i, j]) % modulus
                if j == root and r:
                    best = min(best, dist+1)
                if (j, r) not in seen:
                    seen.add((j, r))
                    queue.append((j, r, dist+1))
    return best


def graphs(rng):
    # Masked positive definite correlations with gauged and ungauged phases.
    modulus = 7
    trials = 0
    for m in (3, 4, 5, 8, 13, 23):
        for p in (.11, .43, 1.):
            upper = np.triu(rng.random((m, m)) < p, 1)
            edge = upper | upper.T
            C = np.eye(m) + .8/max(1, edge.sum(axis=1).max())*edge
            channel(C)
            gauge = rng.integers(modulus, size=m)
            raw = rng.integers(modulus, size=(m, m))
            for phase in (gauge[:, None]-gauge, raw-raw.T):
                D = C*np.exp(2j*pi*phase/modulus)
                channel(D)
                assert shortest_witness(C, D) == residue_walk(edge, phase, modulus)
                trials += 1

    for m in (3, 4, 7, 12, 25, 41):
        P = np.roll(np.eye(m), 1, axis=1)
        C = (np.eye(m)+.4*(P+P.T)).astype(complex)
        D = C.copy()
        D[0, 1] *= 1j
        D[1, 0] = D[0, 1].conjugate()
        for M in (C, D):
            channel(M)
            assert np.linalg.eigvalsh(M)[0] >= .2-1e-12
        assert shortest_witness(C, D) == m
        x = np.arange(m)
        pair = np.stack([x, np.roll(x, -1)])
        # Divide before comparing because the off-diagonal size is .4**m.
        close(multipliers(D, pair)[0, 1]/multipliers(C, pair)[0, 1], 1j)
        assert shortest_witness(C, np.eye(m)) == 2
    print(f"Q2-Q3: {trials} tree/residue comparisons, 6 rings through length 41.")


def generator(V, frequencies):
    K = V.conj() @ V.T
    norms = np.diag(K).real
    return K-(norms[:, None]+norms)/2+1j*(frequencies[:, None]-frequencies)


def polygon(Z):
    k = len(Z)
    z = Z[np.arange(k), (np.arange(k)+1) % k].sum()
    B, omega = -z.real, z.imag
    assert abs(omega) <= B/tan(pi/k)+1e-11
    if k == 3:
        a, b, c = -Z[0, 2].real, -Z[1, 2].real, -Z[0, 1].real
        assert omega**2 <= 4*a*b-(a+b-c)**2 + 1e-10
    return B, omega


def regular(k):
    return generator(np.exp(2j*pi*np.arange(k)/k)[:, None], np.zeros(k))


def geometry(rng):
    for k in (3, 4, 5, 7, 10, 23, 55):
        for sign in (1, -1):
            Z = regular(k)
            B, omega = polygon(Z if sign > 0 else Z.conj())
            close(omega/B, sign/tan(pi/k))
        for _ in range(12):
            V = rng.normal(size=(k, 3))+1j*rng.normal(size=(k, 3))
            Z = generator(V, rng.normal(size=k))
            polygon(Z)
            anchored = V-V[-1]
            close(Z-Z[:, [-1]]-Z[[-1], :], anchored.conj() @ anchored.T)
            channel(np.exp(.17*Z))
            close(np.exp(.17*Z)*np.exp(.34*Z), np.exp(.51*Z))
    print("Q4: 84 complex vector families, 14 oriented regular polygons.")


def triples(rng):
    # All six permutations in one number sector, not a selected orientation.
    words = np.array(list(permutations(range(3))))
    groups = np.array([[0, 3, 4], [1, 2, 5]])
    peak = .5+exp(-pi/(2*sqrt(3)))/(2*sqrt(3))
    # Optimize the physically prepared equal-weight three-word state directly.
    def score(t):
        result = multipliers(np.exp(t*regular(3)), words[groups[0]])/3
        return .5+.25*abs(np.linalg.eigvalsh(result-result.conj())).sum()

    numerical = minimize_scalar(lambda t: -score(t), bounds=(0, pi/polygon(regular(3))[1]),
                                method='bounded', options={'xatol': 1e-12})
    assert numerical.success
    close(-numerical.fun, peak)
    for trial in range(25):
        if trial == 0:
            Z = regular(3)
            t = pi/(6*polygon(Z)[1])
        else:
            Z = generator(rng.normal(size=(3, 2))+1j*rng.normal(size=(3, 2)),
                          rng.normal(size=3))
            t = rng.uniform(.01, .43)
        B, omega = polygon(Z)
        C = np.exp(t*Z)
        M = multipliers(C, words)
        channel(M)
        for block in (np.array([[0, 1], [1, 0]]),
                      np.array([[0, 0, 1], [0, 1, 0], [1, 0, 0]])):
            close(multipliers(C, block).imag, 0)
        z_im = exp(-B*t)*abs(np.sin(omega*t))
        optimum = .5+z_im/sqrt(3)
        assert optimum <= peak + 1e-13
        if not trial:
            close(peak, optimum)
        for j in range(10):
            p = rng.dirichlet(np.full(6, .55))
            if j == 0:
                p[:] = 0
                p[groups[0]] = 1/3
            # Include an inert, nonorthogonal two-level ancilla explicitly.
            anc = rng.normal(size=(6, 2))+1j*rng.normal(size=(6, 2))
            anc /= np.linalg.norm(anc, axis=1)[:, None]
            psi = (np.sqrt(p)[:, None]*anc).reshape(-1)
            rho = np.outer(psi, psi.conj())
            out = rho*np.kron(M, np.ones((2, 2)))
            other = rho*np.kron(M.conj(), np.ones((2, 2)))
            success = .5+.25*abs(np.linalg.eigvalsh(out-other)).sum()
            grouped = .5+z_im*np.sqrt((p[groups]*np.roll(p[groups], -1, axis=1)).sum(axis=1)).sum()
            close(success, grouped)
            assert success <= optimum+1e-13
            if j == 0:
                close(success, optimum)
    for r in (1, 5, 11, 31, 101):
        assert binom.cdf(r//2, r, peak) <= (2*sqrt(peak*(1-peak)))**r
    print(f"Q5-Q6: 250 ancilla tests, 5 majority bounds, p3 peak={peak:.12f}.")


def cyclic_readout():
    rate_time = 1/(2*e)
    for m in (3, 4, 5, 11, 20, 41, 64, 101):
        j = np.arange(m)
        words = (j[:, None]+j) % m
        F = np.exp(-2j*pi*j[:, None]*j/m)/sqrt(m)
        phases = np.exp(2j*pi*(j[:, None]-j)/m)
        mean = m*rate_time
        n = np.arange(4*m+30)
        assert poisson.sf(n[-1], mean) < 1e-20
        for sign in (1, -1):
            C = np.exp(rate_time*((phases if sign > 0 else phases.conj())-1))
            state = multipliers(C, words)/m
            measured = F @ state @ F.conj().T
            prob = np.bincount((sign*n) % m, weights=poisson.pmf(n, mean), minlength=m)
            close(measured, np.diag(prob))
            # Count all boundary outcomes as errors for a conservative bound.
            residues = (sign*j) % m
            errors = prob[(residues == 0) | (residues >= m/2)].sum()
            tail = poisson.pmf(0, mean)+poisson.sf(ceil(m/2)-1, mean)
            assert errors <= tail+1e-14
            assert tail <= 2*exp(-mean)
        # Shared noise produces a common phase in this sector.
        close(np.exp(2j*pi*words.sum(axis=1)/m), np.full(m, (-1.)**(m-1)))
    print("Q6: 16 Fourier blocks through m=101 match signed Poisson residues.")


if __name__ == "__main__":
    random = np.random.default_rng(73501)
    single_paths()
    graphs(random)
    geometry(random)
    triples(random)
    cyclic_readout()
