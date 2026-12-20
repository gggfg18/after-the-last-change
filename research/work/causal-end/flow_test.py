"""CE23-32. Exact past tails in layered orders, transport and random comb.

Finite numerical identities check the estimates; the common L^2 subsequence
and conclusions about infinite histories use the arguments in the text.
"""
from fractions import Fraction as Fr
from itertools import product
import numpy as np

rng = np.random.default_rng(510840)


def close(x, y, tol=3e-11):
    np.testing.assert_allclose(x, y, atol=tol, rtol=tol)


def layers(widths):
    # Finite core: every level is completely linked to the next.
    # A semi-infinite chain of singletons precedes the core. Collapse
    # all those starting points to 0. Each has the same hitting law
    # on the core, and their weights are in exact geometric progression.
    widths = np.array(widths)
    level = np.repeat(np.arange(-1, len(widths)), np.r_[1, widths])
    n = len(level)
    edge = level[:, None]+1 == level
    adj = edge*rng.uniform(.07, 1., (n, n))
    P = adj/np.where(edge.any(axis=1), adj.sum(axis=1), 1.)[:, None]
    H = np.eye(n)
    for a in reversed(range(n)):
        H[a] += P[a]@H
    close(H@(np.eye(n)-P), np.eye(n))
    # Hitting a layer from node 0 has probability one. Also test
    # conservation, which does not hold at the collapsed boundary.
    close((H[0]@P)[1:], H[0, 1:])
    for i in range(len(widths)):
        close(H[0, level == i].sum(), 1.)
    pred = np.eye(n, dtype=bool) | (level[:, None] > level)
    k = np.zeros((n, n), int)
    for e in range(1, n):
        for a in np.flatnonzero(pred[e]):
            k[e, a] = np.count_nonzero(pred[e] & ~pred[a])
            if a != e:
                # The difference is the sum of the widths of all levels
                # from a's through the one immediately preceding e's.
                assert k[e, a] == np.count_nonzero((level >= level[a]) &
                                                   (level < level[e]))
        assert np.all(np.bincount(k[e, pred[e]]) <= np.arange(n+1)[:k[e].max()+1]+1)
    out = []
    for m in (2., 20., 200., 2000., 200000.):
        w = pred*np.exp(-k/m)
        # The negative-index chain is counted once geometrically, not
        # once as if history had a first event.
        w[:, 0] /= -np.expm1(-1./m)
        mu = w / w.sum(axis=1)[:, None]
        tv = .5*np.abs(mu[:, None, :]-mu[None, :, :]).sum(axis=2)
        for u, e in product(range(1, n, max(1, n//6)), repeat=2):
            shared = pred[u] & pred[e]
            a, b = mu[u, shared], mu[e, shared]
            close(a/a.sum(), b/b.sum())
            close(tv[u, e], max(1-a.sum(), 1-b.sum()))
        v = (mu*H.T).sum(axis=1)
        defect = np.abs(v - v@P)
        error_bound = np.diag(mu) + (P*tv).sum(axis=0)
        assert np.all(defect[1:] <= error_bound[1:]+1e-12)
        # Common launch distribution concentrated on the negative chain.
        bound = np.max(1-mu[1:, 0])
        assert np.max(abs(v[1:]-H[0, 1:])) <= bound+1e-12
        for i, size in enumerate(widths):
            assert abs(v[level == i].sum()-1.) <= size*bound+1e-12
        out.append([tv[1:, 1:].max(), defect[1:].max(),
                    np.max(abs(v[1:]-H[0, 1:]))])
    assert max(out[-1]) < .001
    return out


for widths in ([2, 1, 3, 6, 1], [7, 5, 3, 11, 8], [1, 3, 2, 7, 5, 2, 1, 4]):
    errors = layers(widths)
print('CE23-30: total variation, flow defect and limit error on final order',
      np.round(errors, 7).tolist())


def x(n):
    r = Fr(4, 3)**n
    return r/(1+r)


def split(z):
    # Both descendants, only the spine, or only a leaf.
    return (1-z, 2*z/3, z/3)


# Test a fully non-diagonal effect in a randomly rotated basis.
u = np.linalg.qr(rng.normal(size=(3, 3))+1j*rng.normal(size=(3, 3)))[0]
v = np.linalg.qr(rng.normal(size=(3, 3))+1j*rng.normal(size=(3, 3)))[0]
B = v@np.diag([.13, .61, .89])@v.conj().T
T = np.array([[1/2, 0., 1/2], [0., 2/3, 1/3], [0., 0., 0.]])
A = np.array([0., 0., 1.])
close(T.sum(axis=1)+A, np.ones(3))
effect = u@np.diag(T@np.diag(u.conj().T@B@u))@u.conj().T
leaf = u@np.diag(A)@u.conj().T
close(np.trace(leaf@effect), 0.)
for n in range(-120, 121):
    z, y = x(n), x(n+1)
    both, spine, end = split(z)
    assert both+spine+end == 1
    p = both/2+spine
    assert p == (3+z)/6 and y == (4*z)/(3+z)
    assert p*(1-y) == (1-z)/2 and p*y == 2*z/3
    assert both/2+end == (1-z)/2+z/3
    here = u@np.diag([1-float(z), float(z), 0.])@u.conj().T
    nex = u@np.diag([1-float(y), float(y), 0.])@u.conj().T
    weighted = float(both)*(nex+leaf)/2+float(spine)*nex+float(end)*leaf
    close(np.trace(weighted@B), np.trace(here@effect))

# Conditional on being at n, explicitly enumerate all weighted spine
# histories up to a leaf at distance j. Earlier survival affects neither
# the independent trials nor the known conditional probability at n.
for n in (-9, -1, 0, 3, 44):
    rho = np.array([1-float(x(n)), float(x(n)), 0.])
    total = Fr(0)
    for j in range(1, 9):
        paths = [Fr(1)]
        for l in range(j-1):
            both, spine, _ = split(x(n+l))
            paths = [a*b for a in paths for b in (both/2, spine)]
        both, _, end = split(x(n+j-1))
        hit = sum(paths)*(both/2+end)
        total += hit
        close(float(hit), rho@np.linalg.matrix_power(T, j)@A)
    # At step eight the third component is the new leaf already counted.
    close(float(1-total), (rho@np.linalg.matrix_power(T, 8))[:2].sum())

# Truncating the random law before -N has a rigorous union error bound.
# Every active vertex earlier than -N is "both" in the truncated sample.
N = 128
omitted = 3*Fr(3, 4)**N  # sum_{n < -N} (4/3)^n
assert omitted < Fr(1, 10**14)
assert (Fr(5, 6)**256) < Fr(1, 10**19)  # x_n>=1/2 for n>=0

# Exact v_m in sample histories with an all-splitting far past. A distant
# spine start reaches its two children with half the current mass each.
last = []
for _ in range(18):
    events = []
    for n in range(-N, 256):
        outcome = rng.choice(3, p=np.array(split(x(n)), float))
        events.append(outcome)
        if outcome == 2:
            break
    assert events[-1] == 2
    res = []
    for m in (1., 10., 100., 1000., 1000000.):
        r = np.exp(-1/m)
        normal = -np.expm1(-1/m)
        mass = normal/(1-r/2)
        top = mass
        for outcome in events:
            if outcome != 1:
                leaf_mass = normal + r*mass*(1. if outcome == 2 else .5)
                top = max(top, leaf_mass)
            if outcome != 2:
                mass = normal + r*mass*(1. if outcome == 1 else .5)
                top = max(top, mass)
        res.append(top)
    assert res[-1] < .00001
    last.append(res[-1])
print('CE31-32: exact affine identity, first eight weighted leaf arrivals,',
      'omitted left-tail bound %.3g and terminal sample max weight %.3g' %
      (float(omitted), max(last)))

