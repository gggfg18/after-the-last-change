"""Cross-check V1-V3 on explicit finite models, without assuming a numerical
search covers all protocols. Use just the errors needed by each inequality.
"""
from math import floor, pi, sqrt

import numpy as np
from numpy.linalg import eigvalsh, norm
from numpy.testing import assert_allclose


def close(x, y):
    assert_allclose(x, y, atol=3e-12, rtol=2e-11)


def evaluate(m, copies):
    # A pure state with the spectrum of a sum of discrete uniforms.
    # Add an unoccupied energy and rotate its vector into the accessible
    # projection, so the occupied-energy compression is tested explicitly.
    p = np.array([1.])
    for _ in range(copies):
        p = np.convolve(p, np.ones(m)/m)
    b = len(p)
    d = b+1
    E = 2*pi*np.arange(d)/m
    Y = np.sqrt(np.r_[p, 0.])
    U = lambda s: np.diag(np.exp(-1j*s*E))
    X = U(1) @ Y
    R = m/2
    n = floor(R-.5)
    v = np.eye(d)[-1]+.03*U(-2) @ Y
    for u in (Y, X):
        v -= np.vdot(u, v)*u
    P = np.outer(Y, Y)+np.outer(v, v.conj())/norm(v)**2
    Q = np.eye(d)-P
    close(P @ X, 0)
    close(P @ Y, Y)

    for s in (0., pi/(3*max(E)), pi/max(E), .33):
        h = 1-s
        B = P @ U(h) @ P+Q @ U(h) @ Q
        C = U(h)-B
        q = norm(C.conj().T @ X)**2
        close(q, 1-norm((P @ U(s)-U(s) @ P) @ Y)**2)
        if s*max(E) <= pi:
            assert q+1e-12 >= np.cos(s*max(E)/2)**2
        L = 1+floor((R-1)/h)
        V = C @ C.conj().T @ X/sqrt(q)
        q = min(1., q)
        close(np.vdot(X, V), sqrt(q))
        total = 0.
        for j in range(L):
            for rows in (d, b):
                x = min(1., norm(X[:rows]))
                lower = max(0., sqrt(q)*x-sqrt((1-q)*(1-x*x)))
                assert norm(V[:rows])+2e-12 >= lower
            total += norm(V)**2
            X, V = B @ X, B @ V
        assert total <= d+1e-12
        X = U(1) @ Y

    B = P @ U(1) @ P+Q @ U(1) @ Q
    C = U(1)-B
    powers = [np.eye(d)]
    for _ in range(1, n):
        powers.append(B @ powers[-1])
    vectors = np.column_stack([A @ X for A in powers])
    shifted = U(.5) @ vectors
    M = vectors.conj().T @ shifted
    eps = 0.
    for j, A in enumerate(powers):
        eps = max(eps, 1-norm(vectors[:, j])**2)
        for start in (1., 1.5):
            z = U(start+j) @ Y
            eps = max(eps, (1-np.vdot(z, A @ U(start) @ Y).real)/2)
            absorbed = sum(norm(C.conj().T @ block.conj().T @ z)**2 for block in powers[:j])
            close(absorbed, 1-norm(A.conj().T @ z)**2)
            assert absorbed <= 4*eps+1e-12
    g = lambda t: np.vdot(Y, U(t) @ Y)
    for k in range(2, floor(2*R-2)+1):
        eps = max(eps, abs(g(k/2))**2)
    assert 0 < eps < .5
    i, j = np.indices(M.shape)
    far = (i < j) | (i > j+1)
    assert norm(M[far])**2 <= 32*n*eps+1e-12
    A = np.empty((d, 2*n), complex)
    A[:, ::2], A[:, 1::2] = vectors, shifted
    G = A[:b].conj().T @ A[:b]
    T = np.eye(2*n)+np.eye(2*n, k=1)*g(.5)+np.eye(2*n, k=-1)*g(-.5)
    assert norm(G-T)**2 <= 256*n*eps+1e-12
    spectrum = 1+2*abs(g(.5))*np.cos(np.arange(1, 2*n+1)*pi/(2*n+1))
    close(eigvalsh(T), spectrum[::-1])
    c = min([1.]+[l/(2*(l-1))+(l-2)*sqrt(eps)/2 for l in range(2, floor(2*R))])
    assert abs(g(.5)) <= c+1e-12
    bound = 2*n*(1-2*eps)**4/(1+32*eps+2*(c+4*sqrt(eps))**2)
    assert bound <= G.trace().real**2/norm(G)**2+1e-12 <= b+2e-12
    print(f"V1-V3: b={b}, n={n}, tested error={eps:.5g}, V4 bound={bound:.6g}")


if __name__ == "__main__":
    for size in (12, 18):
        for count in (1, 2, 4):
            evaluate(size, count)
    for n in (7, 37, 501):
        for g_abs in np.linspace(0, 1, 101):
            spec = 1+2*g_abs*np.cos(np.arange(1, 2*n+1)*pi/(2*n+1))
            for eta in (1e-6, .001, .05, .32, .49):
                assert np.count_nonzero(abs(spec) < eta) <= 1+(2*n+1)*sqrt(2*eta)
    print("V5: 1515 small-eigenvalue counts passed.")
