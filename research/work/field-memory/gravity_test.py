"""Finite checks for the field-memory construction.  Run with python -B -W error.

On the unit three-sphere take all harmonics through degree 3. The initial X
velocity is a smooth finite zonal sum, NOT a compactly localized signal. This
tests the covariance and stress identities, not causal support or the infinite
mode limit. Only differences of stress tensors are calculated from the modes.
The reference renormalized stress numbers at the end are synthetic inputs.
No cutoff sum is used as a renormalized vacuum expectation.
"""
from itertools import product
from math import factorial, pi, prod, sqrt

import numpy as np


V = 2*pi**2
M2 = np.array([[1., -1., 0.], [-1., 2., -1.], [0., -1., 1.]])
U = np.array([[1., 1., 1.], [1., 0., -1.], [1., -2., 1.]]).T
U /= np.array([sqrt(3.), sqrt(2.), sqrt(6.)])


def check(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=3e-11, rtol=3e-11)


def powers(degree):
    return [a for a in product(range(degree+1), repeat=4) if sum(a) == degree]


def sphere_integral(exponent):
    # Integral of a monomial in the four ambient coordinates on S^3.
    if any(p % 2 for p in exponent):
        return 0.
    degree = sum(exponent)//2
    odds = prod(prod(range(1, p, 2)) for p in exponent)
    return V*odds/(2**degree*factorial(degree+1))


def harmonics(n):
    # Nullspace of the ambient Laplacian, orthonormalized by exact moments.
    deg = n-1
    terms, lower = powers(deg), powers(deg-2)
    lap = np.zeros((len(lower), len(terms)))
    for j, a in enumerate(terms):
        for i, p in enumerate(a):
            if p >= 2:
                b = list(a)
                b[i] -= 2
                lap[lower.index(tuple(b)), j] += p*(p-1)
    basis = np.linalg.svd(lap, full_matrices=True)[2][len(lower):].T
    assert basis.shape[1] == n*n
    gram = np.array([[sphere_integral(tuple(x+y for x, y in zip(a, b)))
                      for a in terms] for b in terms])
    L = np.linalg.cholesky(basis.T @ gram @ basis)
    C = np.linalg.solve(L, basis.T).T
    check(C.T @ gram @ C, np.eye(n*n))
    check(lap @ C, 0.)

    def evaluate(angle):
        # First row Y and three orthonormal tangent derivatives.
        c, s = np.cos(angle), np.sin(angle)
        x = np.array([c, s, 0., 0.])
        frame = np.array([[-s, c, 0., 0.], [0., 0., 1., 0.], [0., 0., 0., 1.]])
        E = np.zeros((4, len(terms)))
        for j, a in enumerate(terms):
            E[0, j] = np.prod(x**a)
            for i, p in enumerate(a):
                if p:
                    b = list(a)
                    b[i] -= 1
                    E[1:, j] += p*np.prod(x**b)*frame[:, i]
        Y = E @ C
        check(Y @ Y.T, (n*n/V)*np.diag([1.]+[(n*n-1)/3]*3))
        return Y

    return evaluate


def data(sphere, mu2, weight):
    vectors, lengths = [], []
    for n, Y in sphere.items():
        # v = (omega*q, p), apart from the massless n=1 shell where v=P.
        f = Y(0.)[0]*sqrt(V)/(n*n)
        p = weight*f
        v = p if mu2 == 0 and n == 1 else np.r_[np.zeros_like(p), p]
        vectors.append(v)
        lengths.append(np.linalg.norm(v))
    v = np.concatenate(vectors)
    c = np.array(lengths)*sum(lengths)
    diag = np.repeat(c, [len(w) for w in vectors])
    C = np.diag(diag)
    noise = C - np.outer(v, v)
    check(np.dot(v/diag, v), 1.)
    eig = np.linalg.eigvalsh(noise)
    assert eig[0] > -2e-12 and abs(eig[0]) < 2e-12 and eig[1] > 0
    for sign in (-1., 1.):
        check(noise + np.outer(sign*v, sign*v), C)
    rho = pressure = 0.
    for n, coefficient in enumerate(c, start=1):
        w2 = n*n-1+mu2
        if w2 == 0:
            rho += coefficient/(2*V)
            pressure += coefficient/(2*V)
        else:
            rho += n*n*coefficient/V
            pressure += n*n*coefficient*(n*n-1)/(3*V*w2)
    return v, C, noise, rho, pressure


def evaluation_map(sphere, mu2, t, angle):
    # Maps initial energy coordinates to (mu*field, time derivative, gradient).
    blocks = []
    for n, evaluate in sphere.items():
        Y = evaluate(angle)
        w = sqrt(n*n-1+mu2)
        if not w:
            blocks.append(np.array([[0.], [Y[0, 0]], [0.], [0.], [0.]]))
            continue
        c, s = np.cos(w*t), np.sin(w*t)
        q = np.hstack([c*Y, s*Y])/w
        p = np.r_[-s*Y[0], c*Y[0]]
        blocks.append(np.vstack([sqrt(mu2)*q[0], p, q[1:]]))
    return np.hstack(blocks)


def stress(second):
    # T_ab in a unit static orthonormal frame, minimal coupling.
    T = second[1:, 1:].copy()
    T[0, 0] = np.trace(second)/2
    T[1:, 1:] += np.eye(3)*(second[1, 1]-T[0, 0])
    return T


def main():
    check(U.T @ U, np.eye(3))
    check(M2 @ U, U @ np.diag([0., 1., 3.]))
    check(U @ U[0], [1., 0., 0.])
    sphere = {n: harmonics(n) for n in range(1, 5)}
    R = P = 0.
    for mu2, weight in zip((0, 1, 3), U[0]):
        v, C, noise, rho, pressure = data(sphere, mu2, weight)
        R += rho
        P += pressure
        expected = np.diag([rho, pressure, pressure, pressure])
        for t, x in product((0., .45, 2.1, 40.), (0., .48, 1.6, 2.3)):
            B = evaluation_map(sphere, mu2, t, x)
            for sign in (-1., 1.):
                z = B @ (sign*v)
                total = stress(np.outer(z, z)) + stress(B @ noise @ B.T)
                check(total, expected)
        if mu2 == 0:
            # Wrong version: both diagonal sectors retained, but the compensator
            # has no P0/nonzero cross terms. A positive noise covariance alone
            # does not guarantee a static isotropic source.
            bad = noise.copy()
            bad[0, 1:] = bad[1:, 0] = 0.
            assert np.linalg.eigvalsh(bad)[0] >= -2e-12
            leak = []
            for t, x in ((0., 0.), (0., 1.6), (.45, .48)):
                B = evaluation_map(sphere, mu2, t, x)
                residual = stress(B @ (np.outer(v, v) + bad) @ B.T) - expected
                leak.append(residual)
            dr = abs(leak[0][0, 0]-leak[1][0, 0])
            flux = abs(leak[2][0, 1])
            assert dr > 1e-4 and flux > 1e-4
            print(f'P0 cross terms omitted: initial density contrast {dr:.8f}, '
                  f'early momentum flux {flux:.8f}')
        print(f'mu^2={mu2} finite excess a^4 rho={rho:.8f} a^4 p={pressure:.8f}')

    # Synthetic reference inputs for the two Einstein equations, not the
    # renormalized vacuum calculation. Include two massless zero-mode packets.
    width = .3
    y, weights = np.polynomial.legendre.leggauss(100)
    prob = weights*np.exp(-2/(1-y*y))
    pvar = width**2*(prob @ (y*y))/prob.sum()
    Rref, Pref = -.037 + pvar/V, .009 + pvar/V
    kappa, a = 1., 100.
    L2 = (2*a*a/kappa-Rref-Pref)/(R+P)
    assert L2 > 0 and sqrt(L2)*U[0, 0] > width
    rho, p = (Rref+L2*R)/a**4, (Pref+L2*P)/a**4
    Lambda = .5*kappa*(rho+3*p)
    assert Lambda > 0 and rho > p > 0
    check(kappa*rho*a*a + Lambda*a*a, 3.)
    check(kappa*p*a*a - Lambda*a*a, -1.)
    print('Synthetic reference only: Einstein constraints and both shifted P0 '
          'support signs verified. No vacuum constants inferred.')


if __name__ == '__main__':
    main()
