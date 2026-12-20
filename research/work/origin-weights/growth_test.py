"""Deterministic finite checks for the coarse amplitude bounds.

Run using python -B -W error work/origin-weights/growth_test.py.
No numerical optimizer is trusted.  Primal and dual certificates are supplied
explicitly.  The finite checks do not certify limits or physical assumptions.
Taking a partial trace assumes tensor-product address registers.  It is not
the coherent sum used to forget an unrecorded history coordinate.  Such
registers, their joint measurements and independent repetitions cannot be
inferred merely from a positive branch matrix.
"""
from itertools import product
from math import comb, exp, lgamma, pi, sqrt

import numpy as np

TOL = 3e-10


def near(a, b):
    assert np.allclose(a, b, rtol=TOL, atol=TOL), (a, b)


def psd(a):
    near(a, a.conj().T)
    assert np.linalg.eigvalsh(a)[0] >= -TOL


def tensor(a, n):
    v = np.ones((1, 1), complex)
    for _ in range(n):
        v = np.kron(v, a)
    return v


def cert(h, x, d):
    psd(h)
    psd(x)
    psd(d - h)
    near(np.diag(x), 1)
    near(d, np.diag(np.diag(d)))
    near(h.sum(), 1)
    near(h.trace(), 1)
    near((d - h) @ x, 0)
    near((h @ x).trace(), d.trace())
    return float(d.trace().real)


def all_masks(h):
    """At most 16 labels. Use batches of 512 indicator vectors."""
    m = len(h)
    assert m <= 16
    peak = 0.
    for j in range(0, 2**m, 512):
        numbers = np.arange(j, min(j + 512, 2**m))
        masks = ((numbers[:, None] >> np.arange(m)) & 1).astype(float)
        values = ((masks @ h.real) * masks).sum(axis=1)
        assert values.min() >= -TOL
        peak = max(peak, float(values.max()))
    return peak


def spherical_constant(d):
    moment = exp(lgamma(d) - lgamma(d + .5)) / sqrt(pi)
    return d * moment**2 / 4


def growth(h, x, d, n):
    gamma = cert(h, x, d)
    hh, xx, dd = (tensor(a, n) for a in (h, x, d))
    rate = cert(hh, xx, dd)
    near(rate, gamma**n)
    peak = all_masks(hh)
    # Exact two-point function of the signs of correlated real Gaussians.
    # Snap roundoff at |rho|=1 only. This avoids divergent arcsin derivatives.
    r = xx.real.copy()
    at_edge = np.abs(np.abs(r) - 1) < 1e-13
    r[at_edge] = np.sign(r[at_edge])
    ss = 2 * np.arcsin(r) / pi
    rank = np.linalg.matrix_rank(xx, tol=1e-9)
    factor = spherical_constant(rank)
    assert factor > 1 / (4 * pi)
    psd(ss - 8 * factor * xx.real)
    psd(ss - 4 * factor * xx)
    expected = np.trace(hh @ ((1 + ss) / 4))
    assert abs(expected.imag) < TOL
    assert .25 + factor * rate <= expected.real + TOL
    assert expected.real <= peak + TOL
    assert 1 - TOL <= peak <= (1 + sqrt(rate))**2 / 4 + TOL
    return peak


def tetrahedron():
    omega = np.exp(2j * pi / 3)
    u = np.array([[1j] + [1 / sqrt(3)] * 3,
                  [0] + [sqrt(2 / 3) * omega**k for k in range(3)]])
    near(u @ u.conj().T, 2 * np.eye(2))
    x = u.conj().T @ u
    d = np.eye(4) / 2
    g = x / 4
    near(cert(g, x, d), 2)
    # Exact four-label phase maximum: check the moment identities for all
    # pure states via the two-copy symmetric projector, then the only two
    # candidate types for extrema on the moment sphere, plus a witness.
    for gram in (x, 2 * np.eye(4) - x):
        h = gram / 4
        near(cert(h, gram, d), 2)
        vals, vecs = np.linalg.eigh(gram)
        v = np.sqrt(vals[-2:, None]) * vecs[:, -2:].conj().T
        near(v.conj().T @ v, gram)
        moment = np.zeros((4, 4), complex)
        for w in v.T:
            q = np.outer(w, w.conj())
            moment += np.kron(q, q)
        swap = np.eye(4)[[0, 2, 1, 3]]
        near(moment, (2 / 3) * (np.eye(4) + swap))
        candidate = []
        for k in (1, 2, 3):
            a = .5 + sqrt((4 - k) / (12 * k))
            b = .5 - sqrt(k / (12 * (4 - k)))
            q = np.array([a] * k + [b] * (4 - k))
            near(q.sum(), 2)
            near(q @ q, 4 / 3)
            candidate.append(np.sqrt(q).sum()**2 / 4)
        z = gram[:, 0] / np.abs(gram[:, 0])
        near(max(candidate), 1 + sqrt(3) / 2)
        near(z.conj() @ h @ z, max(candidate))
    return g, x, d


def two_projections(g, x, d):
    # First projected alternatives are orthogonal. The final two orthogonal
    # subspaces produce complementary Gram matrices. There is no postselection.
    def factor(m):
        val, vec = np.linalg.eigh(m)
        nz = val > 1e-11
        return np.sqrt(val[nz, None]) * vec[:, nz].conj().T

    u, w = factor(g), factor(d - g)
    a = np.vstack([u, w]) / sqrt(2)
    near(a.conj().T @ a, d / 2)
    initial = a.sum(axis=1)
    first = 2 * a
    near(first.conj().T @ first, np.eye(4))
    intermediate = first * (first.conj().T @ initial)[None, :]
    p = np.diag([1.] * len(u) + [0.] * len(w))
    branches = np.hstack([p @ intermediate, (np.eye(len(p)) - p) @ intermediate])
    near(branches.sum(axis=1), initial)
    h = branches.conj().T @ branches
    zero = np.zeros_like(g)
    near(h, np.block([[g, zero], [zero, d - g]]) / 2)
    xx = np.block([[x, zero], [zero, 2 * np.eye(4) - x]])
    near(cert(h, xx, np.eye(8) / 4), 2)
    growth(h, xx, np.eye(8) / 4, 1)
    print('Two projective steps: 8 full branches, symmetric rate 1+sqrt(3)/2, unrestricted rate 2.')


def type_check(h, tau, nmax):
    """Compare a polynomial recurrence and exact Fourier quadrature.

    Only type indices are kept.  For n<=2 also compare the literal word sums.
    """
    m = len(h)
    types = [(0,) * m]
    c = np.ones((1, 1), complex)
    for n in range(1, nmax + 1):
        # Append a letter to the ket and the bra, collecting equal exponents.
        nxt = {}
        dest = np.empty((m, len(types)), int)
        for i in range(m):
            for j, a in enumerate(types):
                b = tuple(x + int(i == k) for k, x in enumerate(a))
                dest[i, j] = nxt.setdefault(b, len(nxt))
        types = list(nxt)
        size = len(types)
        assert size == comb(n + m - 1, m - 1)
        new = np.zeros((size, size), complex)
        for i, j in product(range(m), repeat=2):
            new[np.ix_(dest[i], dest[j])] += h[i, j] * c
        c = new
        psd(c)
        near(c.sum(), 1)
        if n <= 2:
            inc = np.zeros((m**n, size))
            for k, seq in enumerate(product(range(m), repeat=n)):
                inc[k, nxt[tuple(seq.count(i) for i in range(m))]] = 1
            near(c, inc.T @ tensor(h, n) @ inc)
        # The common phase cancels, remaining frequencies have modulus <=n.
        roots = np.exp(2j * pi * np.arange(n + 1) / (n + 1))
        z = np.array([(1, *u) for u in product(roots, repeat=m - 1)])
        phase_values = ((z.conj() @ h) * z).sum(axis=1)
        assert np.max(np.abs(phase_values.imag)) < TOL
        assert phase_values.real.max() <= tau + TOL
        total = float(c.trace().real)
        near((phase_values**n).mean(), total)
        if n == 2:
            off = h - np.diag(h.diagonal())
            near(total, 1 + np.linalg.norm(off)**2)
        maximum = float(np.diag(c).real.max())
        assert tau**n / size**2 <= maximum + TOL
        assert maximum <= total + TOL and total <= tau**n + TOL
        if size <= 16:
            assert all_masks(c) <= size * tau**n + TOL
    print('Types: m=%d n=%d bins=%d total=%.8g max-bin=%.8g' %
          (m, nmax, size, total, maximum))
    return total, maximum


def limits():
    # A rank-one family with zero-mean phase grid plus a small common shift.
    # Every maximum is an angular arc from projection on its optimal direction.
    last = None
    for m in (8, 12, 64, 256, 4096, 65536):
        k = np.arange(m + 1)
        arc = np.sin(pi * k / m) / np.sin(pi / m)
        upper = np.max((k / m + sqrt(m - 1) * arc / m)**2)
        lower = (m - 1) * (1 / (m * np.sin(pi / m)))**2
        # The m/2 consecutive labels can be centered to have nonnegative sum.
        if m <= 12:
            v = (1 + sqrt(m - 1) * np.exp(2j * pi * np.arange(m) / m)) / m
            g = np.outer(v.conj(), v)
            z = v.conj() / np.abs(v)
            gamma = cert(g, np.outer(z, z.conj()), np.diag(abs(v) * abs(v).sum()))
            assert m - 1 <= gamma + TOL and gamma <= m + TOL
            assert lower <= all_masks(g) + TOL <= upper + 2 * TOL
        # m-1 <= gamma <= m follows from the phase grid witness and Cauchy.
        last = lower / m, upper / (m - 1)
    assert abs(last[0] - 1 / pi**2) < .002 and abs(last[1] - 1 / pi**2) < .002
    near(spherical_constant(1), 1 / pi**2)
    series = [spherical_constant(d) for d in (1, 2, 8, 64, 4096)]
    assert np.all(np.diff(series + [1 / (4 * pi)]) < 0)
    print('Rank-one grid ratio bracket: %.8f to %.8f. Sphere constants: %s' %
          (*last, ', '.join('%.8f' % x for x in series)))


def sum_sites(a, p, n):
    return sum(np.kron(np.kron(tensor(p, j), a), tensor(p, n-j-1))
               for j in range(n))


def swap_check():
    m = 3
    x = np.eye(m)
    swap = np.eye(m*m).reshape(m, m, m, m).transpose(1, 0, 2, 3).reshape(m*m, m*m)
    equal = np.diag(x.ravel())
    w = swap - equal
    near(w @ w, np.eye(m*m) - equal)
    u = np.diag([1, 1j, -1]) @ x[[1, 2, 0]]
    for v in (np.kron(u, u), swap):
        near(v @ w, w @ v)
    v = np.kron(u, x)
    assert np.linalg.norm(v @ w - w @ v) > .5
    z = np.array([1, 2, 3j]) / sqrt(14)
    rho = np.outer(z, z.conj())
    expectation = lambda r: np.trace(w @ r).real
    near(expectation(np.kron(rho, rho)), np.linalg.norm(rho - np.diag(rho.diagonal()))**2)
    r = (np.kron(rho, x) + np.kron(x, rho)) / (2*m)
    near(expectation(r), 0.)
    local = np.trace(r.reshape(m, m, m, m), axis1=1, axis2=3)
    assert np.linalg.norm(local - np.diag(local.diagonal())) > .1
    bell = np.zeros(m*m)
    bell[[1, m]] = 1 / sqrt(2)
    near(expectation(np.outer(bell, bell)), 1.)
    # Antisymmetric N=m state saturates the lower bound for the pair average.
    singlet = np.zeros((m, m, m))
    for i in range(m):
        singlet[i, (i+1) % m, (i+2) % m] = 1 / sqrt(6)
        singlet[i, (i+2) % m, (i+1) % m] = -1 / sqrt(6)
    for a, b, c in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
        y = singlet.transpose(a, b, c).reshape(m*m, m)
        near(expectation(y @ y.T), -1.)
        near(y.T @ y, x/m)
    print('Swap minus equality: common reference, independent references, product and correlated probes.')


def trace_forgetting():
    y = np.array([[0., -1j], [1j, 0.]])
    for n in range(1, 8):
        d = 2**n
        b = sum_sites(y, np.eye(2), n)
        eig, v = np.linalg.eigh(b)
        signs = np.where(abs(eig) < 1e-9, 0., np.sign(eig))
        g = (np.eye(d) + (v * signs) @ v.conj().T) / d
        psd(g)
        near(g.real, np.eye(d)/d)
        sharp = comb(n-1, (n-1)//2) / 2**(n-1)
        near(sharp, sum(abs(2*k-n)*comb(n, k) for k in range(n+1)) / (n*d))
        near((b @ g).trace(), n * sharp)
        for a in range(n):
            r = np.moveaxis(g.reshape((2,)*(2*n)), (a, a+n), (0, n))
            rho = np.trace(r.reshape(2, d//2, 2, d//2), axis1=1, axis2=3)
            near(rho, (np.eye(2) + sharp*y)/2)
            near(np.linalg.norm(rho - np.diag(rho.diagonal()), ord='nuc'), sharp)
    print('Correlated, real-part diagonal: sharp mean trace norm attained N=1 through 7.')


def coherent_forgetting():
    # A circulatory skew matrix annihilates e and is a rotation on e-perp.
    for prob in (np.ones(3)/3, np.array([.18, .33, .49])):
        e = np.sqrt(prob)
        p = np.outer(e, e)
        a, b, c = e
        j = np.array([[0., -c, b], [c, 0., -a], [-b, a, 0.]])
        near(j @ j, p - np.eye(3))
        previous = np.ones((1, 1))
        for n in range(1, 5):
            k = sum_sites(j, p, n)
            near(np.linalg.norm(k, ord=2), 1.)
            g = tensor(p, n) * (np.eye(3**n) + 1j*k)
            psd(g)
            near(g.real, tensor(np.diag(prob), n))
            near(g.sum(), 1.)
            r = g.reshape(3**(n-1), 3, 3**(n-1), 3)
            near(r.sum(axis=(1, 3)), previous)
            traced = np.trace(r, axis1=1, axis2=3)
            near(traced.real, previous.real)
            near(traced.imag, previous.imag * (prob @ prob))
            previous = g
    # For binary labels the normalized skew operator is a star of norm
    # sqrt(N) times the single-site coupling. The endpoint is attained.
    j = np.array([[0., -1.], [1., 0.]])
    for n in range(1, 8):
        p = np.ones((2, 2)) / 2
        k = sum_sites(j / sqrt(n), p, n)
        near(np.linalg.norm(k, ord=2), 1.)
        g = (np.eye(2**n) + 1j*k) / 2**n
        psd(g)
        near(g.reshape(2, 2**(n-1), 2, 2**(n-1)).sum(axis=(1, 3)),
             (np.eye(2) + 1j*j/sqrt(n))/2)
    print('Coherent contraction: two ternary iid diagonals through N=4, binary star endpoint through N=7.')


def main():
    x = np.array([[1, 1j], [-1j, 1]])
    for t in (0., .1, .7, 1.):
        h = ((1 - t) * np.eye(2) + t * x) / 2
        d = np.eye(2) * (1 + t) / 2
        peaks = [growth(h, x, d, n) for n in range(1, 5)]
        near(peaks[0], 1)
        if t == 1:
            near(peaks, [1, 1.25, 18 / 8, 52 / 16])
        print('Imaginary coherence t=%.1f, peaks through n=4: %s' % (t, peaks))
    total, largest = type_check(x / 2, 2, 12)
    near(total, comb(24, 12) / 2**12)
    near(largest, comb(12, 6)**2 / 2**12)
    # An actual orthogonal tag changes the inner products, not only the name.
    total, _ = type_check(np.eye(2) / 2, 1, 12)
    near(total, 1.)
    g, xx, d = tetrahedron()
    for n in (1, 2):
        growth(g, xx, d, n)
    type_check(g, 1 + sqrt(3) / 2, 7)
    two_projections(g, xx, d)
    limits()
    swap_check()
    trace_forgetting()
    coherent_forgetting()


if __name__ == '__main__':
    main()
