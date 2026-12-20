"""Finite checks for gap-clock.md. Run with python -B -W error.

These test the probability and operator inequalities, not the field limits.
"""
import math
from itertools import product

import numpy as np
from scipy.special import roots_legendre, xlogy


rng = np.random.default_rng(534296)


def normal(*shape):
    return rng.normal(size=shape) + 1j*rng.normal(size=shape)


def entropy(p):
    return -xlogy(p, p).sum(axis=-1)


def information(prior, laws):
    # Also valid for the contributions of success symbols alone.
    return entropy(prior@laws) - prior@entropy(laws)


def projector(x):
    return np.outer(x, x.conj())


def spectrum(rho):
    return np.maximum(0., np.linalg.eigvalsh(rho))


def clock_and_reference():
    # A pure phase clock and a binary independent reference input.
    for angle, q in product((0., .27, 2., np.pi), (0., 1e-6, .45, 1.)):
        a = projector(np.array([1, 1])/np.sqrt(2))
        b = projector(np.array([1, np.exp(1j*angle)])/np.sqrt(2))
        v = abs(np.sin(angle/2))
        ref = np.diag([1+q, 1-q])/2
        delta = np.kron(a, ref)-np.kron(b, ref[::-1, ::-1])
        joint = np.abs(np.linalg.eigvalsh(delta)).sum()/2
        assert abs(joint**2-(v*v+q*q-v*v*q*q)) < 1e-13
        assert max(v, q)-1e-13 <= joint <= v+q+1e-13

    # Compress a mixed input on A x R by keeping its purification F.
    d, r, f = 2, 7, 3
    psi = normal(d, r*f)
    psi /= np.linalg.norm(psi)
    u, s, vh = np.linalg.svd(psi, full_matrices=False)
    compressed = u*s
    embed = np.kron(np.eye(d), vh.T)
    zeta, states, x = [], [], []
    for _ in range(12):
        ops = [np.linalg.qr(normal(d, d))[0] for _ in range(5)]
        weights = rng.dirichlet(np.ones(5))
        small = sum(w*projector(a@compressed) for a, w in zip(ops, weights))
        full = sum(w*projector(a@psi) for a, w in zip(ops, weights))
        np.testing.assert_allclose(embed@small@embed.conj().T, full, atol=1e-14)
        states.append(full.reshape(d*r, f, d*r, f).trace(axis1=1, axis2=3))
        val, vec = np.linalg.eigh(small)
        root = (vec*np.sqrt(np.maximum(0., val)))@vec.conj().T
        x.append(np.r_[root.real.ravel(), root.imag.ravel()])
        zeta.append(small)
    x, states, zeta = map(np.array, (x, states, zeta))
    np.testing.assert_allclose((x*x).sum(1), 1., atol=1e-13, rtol=0.)
    basis = np.linalg.qr(normal(d*r, d*r))[0]
    laws = np.diagonal(basis.conj().T@states@basis, axis1=1, axis2=2).real
    distances = np.linalg.norm(x[:, None]-x, axis=2)
    assert np.all(abs(laws[:, None]-laws).sum(2)/2 <= distances+1e-12)
    prior = rng.dirichlet(np.ones(len(laws)))

    def holevo(a):
        mean = np.einsum('i,ijk->jk', prior, a)
        return entropy(spectrum(mean)) - prior@entropy(spectrum(a))

    assert information(prior, laws) <= holevo(states)+1e-12
    assert holevo(states) <= holevo(zeta)+1e-12
    # Perturb the common reference experiment. Compare group and parity entropy.
    def binary(p):
        return entropy(np.array([p, 1-p]))

    def conditional(g, p, a):
        weights = np.bincount(g, weights=p)
        mean = np.zeros((len(weights), a.shape[1]))
        np.add.at(mean, g, p[:, None]*a)
        keep = weights > 0
        return weights[keep], mean[keep]/weights[keep, None]

    other = rng.dirichlet(np.ones(d*r), size=len(prior))
    noise = rng.uniform(.01, .1, (len(prior), 1))
    actual = laws*(1-noise) + other*noise
    error = prior@abs(actual-laws).sum(1)/2
    for side in (.32, .6, .9, 1.6):
        _, groups = np.unique(np.rint(x/side), axis=0, return_inverse=True)
        groups = groups.ravel()
        ref = information(*conditional(groups, prior, laws))
        perturbed = information(*conditional(groups, prior, actual))
        assert abs(ref-perturbed) <= binary(error)+error*math.log(groups.max()+1)+1e-12
        pair_error = 0.
        for g in np.unique(groups):
            idx = np.flatnonzero(groups == g)
            mass = prior[idx].sum()
            p, a = prior[idx]/mass, actual[idx]
            pair = p@(abs(a[:, None]-a).sum(2)/2)@p
            pair_error += mass*pair
            weight, means = conditional(idx % 2, p, a)
            deviation = weight@abs(means-p@a).sum(1)/2
            assert deviation <= pair+1e-12
            assert information(weight, means) <= binary(deviation)+1e-12
        assert pair_error <= np.sqrt(x.shape[1])*side+2*error+1e-12
    print('G2-G4 16 binary product tests, 12 clock channels, compression and entropy passed')


def representatives():
    # Condition on a public bit, then sample one date per cell independently.
    cells = 5
    shape = (cells, 2)
    prior = rng.dirichlet(np.ones(2*cells)).reshape(shape)
    public = rng.dirichlet([.4, .7], size=shape)
    laws = rng.dirichlet(np.ones(6), size=shape+(2,))
    cost = np.exp(3*rng.normal(size=shape+(2,)))
    recovered = 0.
    for j in range(2):
        post = prior*public[:, :, j]
        mass = post.sum()
        weights = post.sum(1)/mass
        within = post/post.sum(1)[:, None]
        mixture = np.einsum('ij,ijk->ik', within, laws[:, :, j])
        fail = mixture[:, -1]
        p = weights@fail
        success = information(weights, mixture[:, :-1])
        assert information(weights, mixture)-success <= -p*math.log(p)+1e-13
        upper = 0.
        for pattern in product(range(2), repeat=cells):
            ix = (np.arange(cells), np.array(pattern))
            prob = within[ix].prod()
            upper += prob*information(weights, laws[ix][:, j, :-1])
            recovered += mass*prob*(weights@cost[ix][:, j])
        assert success <= upper+1e-13
    np.testing.assert_allclose(recovered, (prior[:, :, None]*public*cost).sum(), rtol=1e-13)
    print('G4-G5 64 conditional representative tables, failure and cost bounds passed')


def median_tree(coords, copies, laws):
    # Integer copies implement exact dyadic mass splits, including tied values.
    # Duplicate atoms have identical success laws. No distinctness assumption.
    n, dims = coords.shape
    total = copies.sum()
    assert total & (total-1) == 0
    population = rng.permutation(np.repeat(np.arange(n), copies))[None, :]
    pair = np.zeros((n, n))
    h2 = ((np.sqrt(laws[:, None])-np.sqrt(laws))**2).sum(2)
    cuts = np.column_stack([c > level for c in coords.T for level in np.unique(c)[:-1]])
    crossing = []
    increments = 0.
    while population.shape[1] > 1:
        count, width = population.shape
        depth = len(crossing)
        key = coords[population, depth % dims]
        ordered = np.take_along_axis(population, key.argsort(1, kind='stable'), axis=1)
        population = ordered.reshape(2*count, width//2)
        child = np.zeros((2*count, n))
        np.add.at(child, (np.arange(2*count)[:, None], population), 2./width)
        left, right = child[::2], child[1::2]
        parent = (left+right)/2
        fraction = parent@cuts
        mixed = (fraction > 0) & (fraction < 1)
        crossing.append(mixed)
        if depth >= dims:
            # In a full cycle at most half of a node's descendants cross a fixed cut.
            block = mixed.reshape(count//2**dims, 2**dims, -1)
            assert np.all(block.sum(1) <= 2**(dims-1)*crossing[depth-dims])
        delta = entropy(parent@laws)-(entropy(left@laws)+entropy(right@laws))/2
        cross = ((left@h2)*right).sum(1)
        assert np.all((delta >= -1e-13) & (delta <= cross/2+1e-13))
        increments += delta.mean()
        pair += parent.T@parent/count
    carleson = np.zeros_like(crossing[-1], dtype=float)
    for mixed in reversed(crossing):
        if len(carleson) > len(mixed):
            carleson = (carleson[::2]+carleson[1::2])/2
        carleson += mixed
        assert carleson.max() <= 2*dims
    prior = copies/total
    assert abs(increments-information(prior, laws)) < 2e-12
    assert increments <= (pair*h2).sum()+2e-12
    # Largest eigenvalue after prior normalization checks every f simultaneously.
    normalized = pair/np.sqrt(np.outer(prior, prior))
    for v in [*coords.T, *cuts.T.astype(float), np.exp(-coords[:, 0])]:
        if not np.ptp(v):
            continue
        w = (v-v.min())/np.ptp(v)
        for alpha in (1./3, 1., 2.):
            mat = normalized*abs(w[:, None]-w)**alpha
            bound = 8*dims if np.unique(w).size == 2 else 8*dims/(1-2**(-alpha))
            assert np.linalg.eigvalsh(mat)[-1] <= bound+1e-10
    return prior, pair


def fees(coords, prior, pair):
    n, dims = coords.shape
    h, U, eta = .7, 15., .03
    k = coords[:, 0]
    memory = eta*coords[:, 1:]
    memory_gap = ((memory[:, None]-memory)**2).sum(2)
    c2 = 8*dims/(1-.25)
    assert (pair*memory_gap).sum() <= c2*(dims-1)*eta**2
    t = 1+np.exp(3*rng.normal(size=n))
    lam = np.exp(-h*(U+k)/2)
    charge = (lam[:, None]+lam)*np.sqrt(np.outer(t, t))
    np.fill_diagonal(charge, 0.)
    limit = 16*dims*np.exp(-h*U/2)/(1-np.exp(-h/2))*(prior@t)
    assert (pair*charge).sum() <= limit

    # Six disjoint smooth windows. Test the diagonal truncation and Holder sum
    # for a decreasing profile whose square is not integrable but cube is.
    x, w = roots_legendre(120)
    x, w = (1+x)/2, w/2
    base = np.exp(-1/(x*(1-x)))
    weight = w*base**2
    weight /= weight.sum()
    e0 = weight@((1-2*x)/(x*(1-x))**2)**2
    width = np.arange(6., 12.)
    start = np.cumsum(width)-width
    u = start[:, None]+width[:, None]*x
    e = e0/width**2
    assert e.max() <= 1
    gamma = .43
    m = (1+U+u)**(-gamma)@weight
    b = np.exp(3*rng.normal(size=(n, len(width))))
    beta = np.sqrt(b[:, None]*b)
    profile = (1+U+u[None, :, :]+k[:, None, None])**(-gamma)@weight
    diff = (profile[:, None]-profile)**2
    raw = (pair[:, :, None]*diff*np.minimum(1., beta)).sum()
    upper = c2 * (m**2 @ (prior@b)**(1./3))
    integral = (1+U)**(1-3*gamma)/(3*gamma-1)
    assert raw <= upper <= c2*(2*integral)**(2./3)*(prior@b@e)**(1./3)
    # A bounded monotone primitive, as used for short E windows.
    w = np.exp(-1.4*np.linspace(.1, .18, len(width)))
    primitive = (1-np.exp(-k[:, None]/width))*w
    charge = abs(primitive[:, None]-primitive)*beta
    assert (pair[:, :, None]*charge).sum() <= 16*dims*(prior@b@w)


def tables():
    for trial in range(8):
        n = 19
        dims = 2+trial % 4
        coords = np.column_stack((2*np.arange(n), rng.integers(0, 4, (n, dims-1))/3))
        weights = rng.dirichlet(np.full(n, .12 if trial % 2 else 1.))
        copies = 1+rng.multinomial(2048-n, weights)
        laws = rng.dirichlet(np.full(7, .22), size=n)[:, :-1]
        laws[0] = 0.
        prior, pair = median_tree(coords, copies, laws)
        fees(coords, prior, pair)
    print('G5-G6 8 cyclic median trees, 16376 nodes, weighted cuts and fee tests passed')


if __name__ == '__main__':
    clock_and_reference()
    representatives()
    tables()
