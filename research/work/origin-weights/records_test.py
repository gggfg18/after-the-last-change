# -*- coding: utf-8 -*-
"""Finite checks of readable, protected and replayable branch records.

Run directly with Python and NumPy. This checks examples and algebraic identities;
the continuum of effects, arbitrary depths and small-angle limit require proofs.
"""
import math
from itertools import product

import numpy as np


EPS = 3e-11
RNG = np.random.default_rng(465192)


def adj(a):
    return a.conj().T


def sqnorm(v):
    return float(np.vdot(v, v).real)


def pure(v):
    return np.outer(v, v.conj())


def check(a, b, tol=EPS):
    np.testing.assert_allclose(a, b, atol=tol, rtol=tol)


def random_unitary(m):
    q, _ = np.linalg.qr(RNG.normal(size=(m, m)) + 1j * RNG.normal(size=(m, m)))
    return q


def record_examples():
    # Single sector. Coordinates are hidden factor first, allowed factor second.
    # Terms below give exactly the visible and hidden reduced density matrices.
    def flags(v, w):
        a, b = v.reshape(2, 2), w.reshape(2, 2)
        visible = sqnorm(a.T @ a.conj() @ b.T @ b.conj()) < EPS
        hidden = sqnorm(a @ adj(a) @ b @ adj(b)) < EPS
        # Independent check by the matrix units of A and A'.
        units = np.eye(4).reshape(4, 2, 2)
        no_cross = max(abs(np.vdot(v, np.kron(np.eye(2), x) @ w)) for x in units) < EPS
        no_dual = max(abs(np.vdot(v, np.kron(x, np.eye(2)) @ w)) for x in units) < EPS
        assert hidden == no_cross and visible == no_dual
        return visible, no_cross

    e00, e01, e10, e11 = np.eye(4)
    assert flags(e00, e01) == (True, False)
    assert flags(e00, e10) == (False, True)
    assert flags(e00, e11) == (True, True)
    assert flags(e00 + e11, e00 - e11) == (False, False)
    psi = (e00 + e11) / math.sqrt(2)
    flip = np.kron(np.eye(2), np.array([[0, 1], [1, 0]]))
    v = [e00 / math.sqrt(2), e11 / math.sqrt(2)]
    a = [np.kron(np.eye(2), pure(x)) for x in np.eye(2)]
    b = [np.kron(pure(x), np.eye(2)) for x in np.eye(2)]
    for i in range(2):
        check(a[i] @ psi, v[i])
        check(b[i] @ psi, v[i])
        check(b[i] @ flip @ psi, flip @ v[i])
        check(a[i] @ flip @ v[i], np.zeros(4))
    # Nonprojective scalar Kraus pair: real late interference is always zero,
    # yet the two normalized conditional states coincide.
    c, d = (1 + 1j) / 2, (1 - 1j) / 2
    check(c + d, 1)
    check(abs(c)**2 + abs(d)**2, 1)
    check((c.conjugate() * d).real, 0)
    check(pure(c * psi), pure(d * psi))
    assert not any(flags(c * psi, d * psi))
    print("records | visible / commutant support: four cases, Bell swap, scalar Kraus pair OK")


def weyl(m):
    for a, b in product(range(m), repeat=2):
        yield np.roll(np.diag(np.exp(2j * np.pi / m * a * np.arange(m))), b, axis=0)


def robust_guess():
    # Two sectors, three branch labels. p[i,s] includes the prior.
    p = np.array([[.30, .06], [.11, .15], [.04, .34]])
    check(p.sum(), 1)
    score = np.zeros((4, 9))
    central = 0.
    for s, (r, m) in enumerate([(3, 2), (2, 3)]):
        vs = random_unitary(r*m)[:, :3] * np.sqrt(p[:, s])
        rho = [w.T @ w.conj() for w in [v.reshape(r, m) for v in vs.T]]
        q = random_unitary(m*3)[:, :m].reshape(3, m, m)
        povm = [adj(x) @ x for x in q]
        check(sum(povm), np.eye(m))
        local = []
        for u in weyl(m):
            rotated = [u @ z @ adj(u) for z in rho]
            local.append(sum(np.trace(e @ z).real for e, z in zip(povm, rotated)))
            check(np.trace(rotated[p[:, s].argmax()]), p[:, s].max())
        check(np.mean(local), sum(p[i, s] * np.trace(e) / m for i, e in enumerate(povm)))
        score += np.array(local).reshape((-1, 1) if s == 0 else (1, -1))
        central += p[:, s].max()
    check(central, .64)
    assert score.min() <= score.mean() <= central + EPS
    print("records | 36 joint Weyl choices, central optimum %.2f, sample POVM mean %.6f"
          % (central, score.mean()))


def _bound(n):
    return 2 + 2*math.cos(math.pi / n) if n > 1 else 0.


def replay(x, path):
    """Unnormalized error for a particular leaf. The last test fixes x."""
    check(path[-1] @ x, x)
    w = x.copy()
    s = t = 0.
    for p in path:
        delta = x - w
        t += sqnorm(delta - p @ delta)
        assert t <= s + EPS
        s += sqnorm(x - p @ x)
        w = p @ w
        check(sqnorm(x - w), s - t)
    loss = sqnorm(x) - sqnorm(w)
    assert -EPS <= loss <= _bound(len(path)) * s + EPS
    return loss, s


def tree(n, adaptive, commuting):
    # An allowed algebra I_2 x M_4. First basis vector index is inaccessible.
    dim = 8
    eye = np.eye(dim)
    psi = random_unitary(dim)[:, 0]
    shared = [random_unitary(4) for _ in range(n)]
    nodes = {(): (eye, [])}
    for k in range(n):
        for h in product([0, 1], repeat=k):
            c, path = nodes[h]
            q = np.eye(4) if commuting else random_unitary(4) if adaptive else shared[k]
            y = q[:, :(1 + k % 3)]
            proj = np.kron(np.eye(2), y @ adj(y))
            for bit, p in enumerate([proj, eye - proj]):
                nodes[h + (bit,)] = p @ c, path + [p]
    leaves = {i: c @ psi for i, (c, _) in nodes.items() if len(i) == n}
    check(sum(leaves.values()), psi)
    check(sum(adj(nodes[i][0]) @ nodes[i][0] for i in leaves), eye)
    loss = total = gap = cross_bound = 0.
    for i, x in leaves.items():
        c, path = nodes[i]
        err, s = replay(x, path)
        check(err, sqnorm(x) - sqnorm(c @ x))
        loss += err
        total += s
    for h, (c, path) in nodes.items():
        sub = [x for i, x in leaves.items() if i[:len(h)] == h]
        check(sum(sub), c @ psi)
        if path:
            q = eye - path[-1]
            check(q @ sum(sub), np.zeros(dim))
            gap += sum(sqnorm(q @ x) for x in sub)
        if len(h) < n:
            a, b = [(nodes[h + (j,)][0] @ psi).reshape(2, 4) for j in range(2)]
            ab = b.T @ a.conj()
            # The visible partial trace of |b><a| is off-diagonal for siblings.
            sv = np.linalg.svd(ab, compute_uv=False).sum()
            check(np.maximum(np.linalg.eigvalsh(ab + adj(ab)), 0).sum(), sv)
            cross_bound += sv
    check(total, gap)
    assert -EPS <= loss <= min(_bound(n)*gap, 4*cross_bound) + EPS
    if commuting:
        check([gap, loss], [0, 0])


def sharp(n, epsilon):
    # n-1 tests with certain initial pass, then one basis readout.
    e0, e1, f = np.eye(3)
    plus, minus = (e0 + e1) / math.sqrt(2), (e0 - e1) / math.sqrt(2)
    theta = np.zeros(n + 1)
    path = []
    for j in range(1, n):
        theta[j] = epsilon * (-1)**j * math.sin(math.pi*j/n)
        u = math.cos(theta[j])*minus + math.sin(theta[j])*f
        p = pure(plus) + pure(u)
        check(p @ plus, plus)
        path.append(p)
    loss = gap = 0.
    for e in (e0, e1):
        x = pure(e) @ plus
        err, s = replay(x, path + [pure(e)])
        loss += err
        gap += s
    check(gap, np.sin(theta).dot(np.sin(theta)) / 2)
    check(1-loss, (1 + np.cos(np.diff(theta)).prod())**2 / 4)
    # Direct verification of the limiting Rayleigh quotient.
    check(sqnorm(np.diff(theta)) / sqnorm(theta), _bound(n))
    return loss / gap


def main():
    record_examples()
    robust_guess()
    for n in range(1, 7):
        for adaptive, commuting in [(False, True), (False, False), (True, False)]:
            tree(n, adaptive, commuting)
    print("replay | 18 complete projective trees with depths 1..6, including adaptive tests OK")
    for n in (2, 3, 4, 8, 16, 64, 256):
        a = sharp(n, .01)
        b = sharp(n, .0002)
        assert a < b and abs(b - _bound(n)) < 5e-5
        print("replay | n=%3d err/gap=%.8f limit=%.8f" % (n, b, _bound(n)))


if __name__ == "__main__":
    main()
