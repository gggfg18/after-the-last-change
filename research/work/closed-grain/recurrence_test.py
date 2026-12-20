"""Finite checks for CF05–14. No sampling of the paths or extrapolation of finite bounds."""
from math import comb, exp, sqrt

import numpy as np
from numpy.testing import assert_allclose as close
from scipy.stats import poisson


def norm1(h):
    return np.abs(np.linalg.eigvalsh(h)).sum()


def prefix_check():
    # Noncommuting weak measurements. Keep both subnormalized matrices on every prefix.
    rot = np.array([[0.96, -0.28], [0.28, 0.96]])
    ops = [np.diag(np.sqrt([.82, .12])), rot @ np.diag(np.sqrt([.18, .88]))]
    close(sum(u.T @ u for u in ops), np.eye(2), atol=1e-15)
    a = np.diag([1., 0.])
    v = np.array([sqrt(1-.008**2), .008])
    b = np.outer(v, v)
    d = norm1(a-b)/2
    depth = 11
    nodes = {}
    leaves = []

    def branch(key, left, right, trail):
        p, q = np.trace(left), np.trace(right)
        x, y = left/p, right/q
        dist = norm1(x-y)/2
        cost = norm1(left-right)
        assert min(p, q)*dist <= cost + 1e-14
        history = trail + [(x, y)]
        if len(key) == depth:
            leaves.append((key, p, q, history))
            overlap = min(p, q)
        else:
            overlap = sum(branch(key+str(i), u@left@u.T, u@right@u.T, history)
                          for i, u in enumerate(ops))
        assert overlap <= min(p, q) + 1e-14
        nodes[key] = (p, q, dist, cost, overlap)
        return overlap

    shared = branch("", a, b, [])
    close((sum(p for _, p, _, _ in leaves), sum(q for _, _, q, _ in leaves)), (1., 1.))
    assert 0 < 1-shared <= d+1e-13
    assert sum(nodes[k][3] for k, *_ in leaves) <= 2*d+1e-13
    for delta in (.025, .05, .1):
        # Independently aggregate full-word overlap by first bad prefix.
        bad = {}
        frontier = set()
        for key, p, q, _ in leaves:
            for j in range(depth+1):
                prefix = key[:j]
                if nodes[prefix][2] > delta:
                    bad[prefix] = bad.get(prefix, 0.) + min(p, q)
                    break
            frontier.add(prefix)
        close(np.sum([nodes[k][:2] for k in sorted(frontier)], axis=0), [1., 1.])
        assert all(abs(z-nodes[k][4]) < 1e-13 for k, z in bad.items())
        assert sum(nodes[k][3] for k in sorted(frontier)) <= 2*d+1e-13
        assert 0 < sum(bad.values()) <= 2*d/delta + 1e-13
        assert 1-shared+sum(bad.values()) <= d+2*d/delta+1e-13
        print("CF05–06: delta=%.3f first-crossing prefixes=%d bad overlap=%.9f unmatched=%.9f" %
              (delta, len(bad), sum(bad.values()), 1-shared))
    # g(rho,sigma)=D(rho,sigma) with two-step offset, Lipschitz constant 2.
    maxima = np.zeros((depth-1, 2))
    for key, p, q, path in leaves:
        g = np.array([[norm1(path[i][j]-path[i+2][j])/2 for j in (0, 1)]
                      for i in range(depth-1)])
        maxima += np.maximum.accumulate(g[::-1], axis=0)[::-1]*[p, q]
    assert np.max(np.diff(maxima, axis=0)) <= 1e-13
    assert np.max(abs(maxima[:, 0]-maxima[:, 1])) <= d+4*sqrt(d)
    # A three-cycle on orthogonal projectors, lifted to real time by a cyclic unitary
    # with period three. All integer shifts include a maximizing phase for this grid.
    phases = np.arange(3)
    g = np.array([0., .3, 1.])
    for lag in range(20):
        vals = g[(phases[:, None]+np.arange(lag, lag+3)) % 3]
        close(vals.max(axis=1), np.ones(3))
    print("CF07–10: finite translated maxima and exact cyclic example checked.")


def energy_check(rng):
    n = 22
    for rank in (1, 5, n):
        v = rng.normal(size=(n, rank))+1j*rng.normal(size=(n, rank))
        v *= np.exp(-np.arange(n)[:, None]/4)
        x = v@v.conj().T
        x /= np.trace(x).real
        mean = x.diagonal().real@np.arange(n)
        for r in range(1, n-1):
            y = np.zeros_like(x)
            y[:r+1, :r+1] = x[:r+1, :r+1]
            tail = np.trace(x-y).real
            assert norm1(x-y) <= 2*sqrt(tail)+1e-12
            assert tail <= mean/r
    print("CF11: coherent spectral truncation, pure and mixed states checked.")


def loss_check():
    dim = 17

    def loss(q):
        return [np.diag([sqrt(comb(n, l)*(1-q)**l*q**(n-l))
                         for n in range(l, dim)], l) for l in range(dim)]

    for r, s in ((.71, .38), (.96, .95)):
        earlier, later, whole = loss(r), loss(s), loss(r*s)
        for ops in (earlier, later, whole):
            close(sum(x.T@x for x in ops), np.eye(dim), atol=2e-14)
        # Conditional on l total losses, the earlier count is Bin(l,w).
        # Matrix identities check all coherences, not only diagonal populations.
        w = (1-r)/(1-r*s)
        for l in range(dim):
            for i in range(l+1):
                weight = comb(l, i)*w**i*(1-w)**(l-i)
                close(later[l-i]@earlier[i], sqrt(weight)*whole[l], atol=1e-14)
    print("CF12: Kraus completeness and all two-piece count refinements verified.")


def record_check(rng):
    # Exact effects for the last loss in (kh,(k+1)h], h=-log(q), kappa=1.
    # The denominator is never conditioned on there being a last event.
    q, c, N = .75, 1.5, 15
    n = np.arange(300)
    k = np.arange(1, N+1)[:, None]
    means = c*q**(-k)
    assert poisson.sf(n[-1], means).max() < 1e-28
    rho = poisson.pmf(n, means)
    effects = (1-q**(k+1))**n-(1-q**k)**n
    assert np.min(effects) >= -1e-14 and np.max(effects.sum(axis=0)) <= 1+1e-14
    p = exp(-c*q)-exp(-c)
    close((rho*effects).sum(axis=1), p, atol=2e-13, rtol=0.)
    for d in (5, 12, 32):
        # Noncommuting projection, with most support in the low levels.
        v = rng.normal(size=(d+2, d))+1j*rng.normal(size=(d+2, d))
        v[-2:] *= .05
        u = np.linalg.qr(v)[0]
        P = u@u.conj().T
        close(P@P, P, atol=1e-13)
        assert np.linalg.norm(P-np.diag(np.diag(P))) > .01
        diag = np.pad(P.diagonal().real, (0, len(n)-len(P)))
        w = 1-rho@diag
        lower = np.maximum(sqrt(p)-np.sqrt(w), 0.)**2
        upper = effects@diag
        assert np.all(lower <= upper+1e-12)
        assert 0 < lower.sum() <= upper.sum() <= d+1e-12
        assert np.count_nonzero(w <= p/4) <= 4*d/p
        spectral_tail = rho[:, d:].sum(axis=1)
        assert np.all((rho@n) >= d*spectral_tail-1e-12)
        print("CF13–14: d=%d p=%.9f sum lower=%.8f sum trace=%.8f" %
              (d, p, lower.sum(), upper.sum()))
    # Escaping number labels have bounded degenerate energy 1 but unbounded mean n.
    close(rho.sum(axis=1), np.ones(N), atol=2e-13, rtol=0.)
    close(rho@n, means[:, 0], rtol=2e-13)


if __name__ == "__main__":
    rng = np.random.default_rng(790795)
    prefix_check()
    energy_check(rng)
    loss_check()
    record_check(rng)
