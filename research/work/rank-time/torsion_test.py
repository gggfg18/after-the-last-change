"""B. Component checks with coordinate antisymmetrization; no inverse tetrad."""
from itertools import permutations
from math import exp

import numpy as np
from scipy.integrate import quad

eps = np.zeros((4,)*4, dtype=int)
for p in permutations(range(4)):
    eps[p] = (-1)**sum(p[i] > p[j] for i in range(4) for j in range(i+1, 4))
eta = np.array([-1, 1, 1, 1])
E = np.diag([0, 1, 1, 1])
dx = np.eye(4, dtype=int)
dot = np.einsum


def forms(e, omega, de, dw):
    # Differential inputs already antisymmetrized. Internal indices upper.
    wt = dot('ija,j,jb->iab', omega, eta, e)
    ww = dot('ika,k,kjb->ijab', omega, eta, omega)
    T = de+wt-wt.swapaxes(-1, -2)
    F = dw+ww-ww.swapaxes(-1, -2)
    return T, F


def residual(e, T, F):
    # Each three-form is represented by its four complementary minors
    # (twice the signed coefficient). The density epsilon has no metric.
    EC = dot('ijkl,ka,lbc->ijabc', eps, e, T)
    EE = dot('ijkl,ja,klbc->iabc', eps, e, F)
    return dot('dabc,ijabc->ijd', eps, EC), dot('dabc,iabc->id', eps, EE)


def algebra():
    # B2: injectivity of the projected equations in the temporal parts.
    def mixed(v):
        z = np.zeros((4, 4))
        z[1:, 1:] = v.reshape(3, 3)
        return z[:, None, :]*dx[0, :, None]-z[:, :, None]*dx[0, None, :]

    def rotations(v):
        w = np.zeros((4, 4, 4))
        w[:, :, 1:] = dot('ijk,ka->ija', eps[0, :, :, 1:], v.reshape(3, 3))
        return w

    basis = np.eye(9)
    A, B, C, D = [], [], [], []
    for v in basis:
        T = mixed(v)
        F = np.zeros((4,)*4)
        F[0] = T
        F[:, 0] = -T
        ec, ee = residual(E, T, F)
        A.append(ec.flatten())
        B.append(ee.flatten())
        w = rotations(v)
        torsion, _ = forms(E, w, 0., 0.)
        C.append(torsion.flatten())
        D.append(residual(E, torsion, F)[0].flatten())
    assert [np.linalg.matrix_rank(m) for m in (A, B, C, D)] == [9, 9, 9, 3]
    for i in range(3):
        for j in range(i, 3):
            w = rotations(basis[3*i+j]+basis[3*j+i])
            T, F = forms(E, w, 0., 0.)
            assert not residual(E, T, F)[0].any()
            # j contracted against all sixteen elementary tetrad variations.
            coeff = dot('ijkl,jb,klc->ibc', eps, E, w)
            assert np.all(dot('dabc,ibc->dia', eps, coeff) == 0)
    print("B2/B3/B7: ranks 9,9,9,3; 6 x 16 presymplectic pairings vanish")


def pulse():
    for f in (-5, 0, 3):
        for df in dx:
            omega = np.zeros((4,)*3, dtype=int)
            omega[2, 3] = f*dx[1]
            omega[3, 2] = -omega[2, 3]
            dw = np.zeros((4,)*4, dtype=int)
            dw[2, 3] = np.outer(df, dx[1])-np.outer(dx[1], df)
            dw[3, 2] = -dw[2, 3]
            T, F = forms(E, omega, 0, dw)
            ec, ee = residual(E, T, F)
            assert not ec.any() and not ee.any() and np.array_equal(F, dw)
            J2 = dot('dabc,ia,i,ibc->d', eps, E, eta, T)
            assert np.array_equal(J2, -4*f*dx[0])
            # A constant proper boost with cosh=5/4, sinh=3/4.
            G = np.eye(4)
            G[np.ix_([0, 2], [0, 2])] = [[1.25, .75], [.75, 1.25]]
            w1 = dot('ik,jl,kla->ija', G, G, omega)
            dw1 = dot('ik,jl,klab->ijab', G, G, dw)
            T1, F1 = forms(G@E, w1, 0, dw1)
            assert not any(v.any() for v in residual(G@E, T1, F1))
            assert np.array_equal(J2, dot('dabc,ia,i,ibc->d', eps, G@E, eta, T1))

    # Moving the same torsion into a rank-four patch breaks the equations.
    T, F = forms(dx, omega, 0, dw)
    assert residual(dx, T, F)[0].any()
    # Geometric variation via the derivative of a bump and three widths.
    for width in (.025, 1., 27.):
        def density(t):
            u = t/width
            h = u*(1-u)
            return 2*abs(3*exp(4-1/h)*(1-2*u)/(width*h*h))
        value = quad(density, 0, width, points=[width/2], epsabs=1e-11, epsrel=1e-11)[0]
        assert abs(value-12.) < 1e-10
    print("B4-B6: 12 torsion jets and boosts, invertibility control, 3 widths passed")


def kasner():
    powers = np.array([-2., 3., 6.])/7
    limit = np.zeros((4,)*3)
    limit[0, 1:, 1:] = np.diag(powers)
    limit[:, 0] = -limit[0]
    errors = []
    for delta in (.3, .03, .003, .0003, 0.):
        worst = 0.
        for t in (-1., 0., 1.):
            u = 1+delta*t
            e = np.diag(np.r_[delta, u**powers])
            w = np.zeros((4,)*3)
            de = np.zeros_like(w)
            dw = np.zeros((4,)*4)
            for i, p in enumerate(powers, 1):
                w[0, i, i] = p*u**(p-1)
                de[i, 0, i] = delta*p*u**(p-1)
                dw[0, i, 0, i] = delta*p*(p-1)*u**(p-2)
            w[:, 0] = -w[0]
            dw[:, 0] = -dw[0]
            T, F = forms(e, w, de-de.swapaxes(-1,-2), dw-dw.swapaxes(-1,-2))
            assert np.max(abs(T)) < 1e-14
            assert max(np.max(abs(x)) for x in residual(e, T, F)) < 1e-13
            worst = max(worst, np.linalg.norm(w-limit)+np.linalg.norm(e-E))
        errors.append(worst)
    assert errors[-1] == 0 and np.all(np.diff(errors) < 0)
    print("B8: 15 Kasner samples through rank drop; joint field error decreases to zero")


if __name__ == '__main__':
    algebra()
    pulse()
    kasner()
