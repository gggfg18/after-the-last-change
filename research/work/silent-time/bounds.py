"""Numerical checks of H1-H5.  Run with python -B -W error bounds.py."""
from math import comb, pi, sqrt

import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import expm


rng = np.random.default_rng(9132)
phi = (1+sqrt(5))/2
norm = np.linalg.norm


def adj(A):
    return A.conj().swapaxes(-1, -2)


def random_matrix(*shape):
    return rng.normal(size=shape)+1j*rng.normal(size=shape)


def close(x, y):
    assert_allclose(x, y, atol=7e-13, rtol=2e-11)


def projections(r):
    eye = np.eye(r)
    pairs = [(i, j) for i in range(r) for j in range(i+1, r)]
    vectors = list(eye)+[(eye[i]+z*eye[j])/sqrt(2) for i, j in pairs for z in (1, 1j)]
    basis = np.array([np.outer(v, v.conj()) for v in vectors])
    samples = []
    for _ in range(24):
        V = np.linalg.qr(random_matrix(r, rng.integers(1, r)))[0]
        P = V @ adj(V)
        a = np.zeros(r*r)
        a[:r] = P.diagonal().real
        for b, (i, j) in enumerate(pairs):
            x, y = P[i, j].real, -P[i, j].imag
            a[r+2*b:r+2*b+2] = (2*x, 2*y)
            a[[i, j]] -= x+y
        close(a @ basis.reshape(r*r, -1), P.ravel())
        assert abs(a).sum() <= r+4*comb(r, 2)
        samples.append(P)
    return np.concatenate([basis, samples])


def check(r, slow, fast, angle, p):
    # A local r-level system, an inaccessible bit and a stationary ground state.
    d = 2*r
    E = np.repeat(np.arange(r)*slow, 2)+np.tile([0., fast], r)
    w = E[:, None]-E
    low = abs(w) <= pi
    S = np.diag(np.eye(d)[0])
    A = random_matrix(d, d)
    V = expm(angle*(A-adj(A)))

    def local(K):
        return adj(V) @ np.kron(K, np.eye(2)) @ V

    P = local(projections(r))
    weights = abs(P @ S)**2
    coeff = (r+4*comb(r, 2))**2
    C = np.eye(d)-P
    post = P @ S @ P+C @ S @ C  # S is a pure ground state
    close(np.trace(np.diag(E) @ post, axis1=1, axis2=2),
          2*(weights*abs(w)).sum(axis=(1, 2)))
    eps = 0.
    for t in (1., phi):
        U = np.diag(np.exp(-1j*t*E))
        q = (weights*abs(np.exp(-1j*t*w)-1)**2).sum(axis=(1, 2))
        close(q, norm((U @ P-P @ U) @ S, axis=(1, 2))**2)
        close(q, norm(C @ U @ P @ S, axis=(1, 2))**2+norm(P @ U @ C @ S, axis=(1, 2))**2)
        bound = coeff*max(q[:r*r])
        assert max(q) <= bound+1e-14
        eps = max(eps, bound)
    # The same linear extension applies to the moment seminorm.
    M = coeff*max((weights[:r*r]*abs(w)**p).sum(axis=(1, 2)))
    F = (2*eps)**(p/(p+2))*M**(2/(p+2)) if not low.all() else 0.
    assert max((weights*w**2*low).sum(axis=(1, 2))) <= eps*(pi/2)**2+1e-14
    assert max((weights*~low).sum(axis=(1, 2))) <= F+1e-14

    # Node order at each depth is parent-major. Different siblings use
    # independent local instruments and different subsequent waiting times.
    def instrument(nodes, branches):
        Q = np.linalg.qr(random_matrix(nodes, branches*r, r))[0]
        return local(Q.reshape(nodes, branches, r, r))

    k = 4
    first = instrument(1, 2)[0]
    X = X0 = first @ S
    density = first @ (S @ S) @ adj(first)
    histories, ops, phases, spans = [], [], [], []
    clock = np.zeros(len(X))
    for j, branches in enumerate((2, 3, 2, 2)):
        s = rng.uniform(.01, .55, len(X))
        s[0] = 0.
        spans.append((clock, clock+s))
        histories.append(X0)
        K = instrument(len(X), branches)
        U = np.exp(-1j*s[:, None]*E)[:, :, None]*np.eye(d)
        phase = np.exp(-1j*s[:, None, None]*w)
        ops.append(K)
        phases.append(phase)
        W = K @ U[:, None]
        density = (W @ density[:, None] @ adj(W)).reshape(-1, d, d)
        X = (K @ (phase*X)[:, None]).reshape(-1, d, d)
        X0 = (K @ X0[:, None]).reshape(-1, d, d)
        clock = np.repeat(clock+s, branches)
    close(density, X @ adj(X))
    actual = np.trace(density, axis1=1, axis2=2).real
    zero = norm(X0, axis=(1, 2))**2
    close([actual.sum(), zero.sum()], [1., 1.])
    event = actual > zero
    tv = abs(actual-zero).sum()/2
    J = event[:, None, None]*X0
    close(tv, 2*np.vdot(J, X-X0).real+norm((X-X0)[event])**2)
    a = 2*pi*max(clock)*sqrt(d*eps)
    R = 4*sqrt(d*F)
    b = 2*k*R
    assert tv <= min(1., a+b, 7*a+4*b*b)+1e-12
    if max(E) > 0:
        tau = pi/max(E)
        short = (weights*abs(np.expm1(-1j*tau*w))**2).sum(axis=(1, 2))
        e_short = coeff*max(short[:r*r])
        assert max((weights*w*w).sum(axis=(1, 2))) <= e_short*(pi/(2*tau))**2+1e-13
        assert tv <= 2*pi*max(clock)*sqrt(d*e_short)/tau+1e-12

    def pull(i, Z):
        K = ops[i]
        return (adj(K) @ Z.reshape(K.shape)).sum(axis=1)

    # The suffix adjoints are evaluated immediately AFTER each wait.
    backward, base = [None]*k, [None]*k
    Y = Y0 = J
    effect = event[:, None, None]*np.eye(d)
    for i in reversed(range(k)):
        backward[i], base[i] = pull(i, Y), pull(i, Y0)
        Y, Y0 = phases[i].conj()*backward[i], base[i]
        K = ops[i]
        effect = (adj(K) @ effect.reshape(K.shape) @ K).sum(axis=1)
        close(base[i], effect @ histories[i])

    forward = np.zeros_like(X)
    for i in range(k):
        Z = (phases[i]-1)*histories[i]
        assert norm(Z*~low) <= 2*R+1e-12 and norm(base[i]*~low) <= R+1e-12
        for j in range(i, k):
            if j > i:
                Z = phases[j]*Z
            Z = (ops[j] @ Z[:, None]).reshape(-1, d, d)
        forward += Z
        # Insert a single adjoint difference on each later zero suffix.
        reverse = np.zeros_like(base[i])
        for j in range(i+1, k):
            Z = (phases[j].conj()-1)*base[j]
            for h in reversed(range(i, j)):
                Z = pull(h, Z)
                if h > i:
                    Z = phases[h].conj()*Z
            reverse += Z
        close(reverse, backward[i]-base[i])
        assert norm(reverse) <= a+b+1e-12
    close(forward, X-X0)
    assert tv <= norm(forward)+1e-12 <= a+b+2e-12
    # Test all distinct active antichains, including crossings of tree levels.
    edges = np.unique(np.concatenate([np.r_[x, y] for x, y in spans]))
    for t in (edges[:-1]+edges[1:])/2:
        for vectors in (histories, base):
            total = sum(norm(w*low*Z[(x <= t) & (t < y)])**2
                        for (x, y), Z in zip(spans, vectors))
            assert total <= 4*pi*pi*d*eps+1e-14
    print(f"d={d}  p={p}  TV={tv:.7g}  H6={min(1., a+b, 7*a+4*b*b):.7g}")


if __name__ == "__main__":
    fib = [1, 2]
    for _ in range(21):
        fib.append(sum(fib[-2:]))
    high = np.r_[rng.uniform(pi, 1e4, 5000), 2*pi*np.array(fib)]
    assert np.all(high**2*sum(abs(np.expm1(1j*t*high))**2 for t in (1., phi)) >= 1)
    for args in [(2, 0., 0., .1, 1), (3, 1e-5, 0., .21, 2),
                 (2, 0., 2*pi*89, 2e-6, 1), (3, 2e-7, 2*pi*34, 1e-7, 2),
                 (2, .71, 9., .2, 3), (3, 1.21, 5., .3, .5)]:
        check(*args)
