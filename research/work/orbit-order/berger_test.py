"""Vacuum Berger sphere. Run with python -B -W error berger_test.py.

[e1,e2] = 2 e3 cyclically. The left invariant lengths are a,a,b.
K = +1/2 Lie_n h, so expansion H = 2 A+B with A=a'/a, B=b'/b.
Time t is Gaussian proper time and V/V0 = a*a*b/2. No cosmological term.

Three different calculations:
  1. Rational Koszul curvature and initial normal derivatives.
  2. Exact rational vacuum identities for a parametric solution.
  3. Independent numerical evolution of all three spatial scale factors.
"""
from fractions import Fraction as F
from itertools import product
from math import sqrt

import numpy as np
from scipy.integrate import quad, solve_ivp


def koszul(a, b):
    """Orthonormal-frame Ricci tensor, not assuming a Ricci formula."""
    axes = range(3)
    lengths = (a, a, b)
    c = np.full((3, 3, 3), F(0), dtype=object)
    for i, j, k in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
        c[i, j, k] = 2*lengths[k]/(lengths[i]*lengths[j])
        c[j, i, k] = -c[i, j, k]
    conn = np.empty_like(c)
    for i, j, k in product(axes, repeat=3):
        conn[i, j, k] = (c[i, j, k] - c[j, k, i] + c[k, i, j])/2
    ric = np.empty((3, 3), dtype=object)
    for j, k in product(axes, repeat=2):
        ric[j, k] = sum(conn[j, k, n]*conn[i, n, i]
                        - conn[i, k, n]*conn[j, n, i]
                        - c[i, j, n]*conn[n, k, i]
                        for i, n in product(axes, repeat=2))
    # Any constant diagonal extrinsic curvature in this frame has zero
    # momentum constraint, since each coefficient with two equal indices
    # vanishes, and the spatial derivatives of the trace vanish.
    assert all(conn[i, i, j] == conn[i, j, i] == 0 for i, j in product(axes, repeat=2))
    return ric


def initial_data():
    for a, b in [(F(1), F(1)), (F(2, 3), F(7, 5)), (F(1), F(2))]:
        ric = koszul(a, b)
        x, z = 4/a**2 - 2*b**2/a**4, 2*b**2/a**4
        assert np.array_equal(ric, np.diag([x, x, z]))
    assert np.trace(ric) == 0 and np.array_equal(ric, np.diag([-4, -4, 8]))
    # K(0)=0, K'(0)=-Ric. Raychaudhuri gives H'=-|K|^2 and V'=H V.
    curvature = sum(v*v for v in ric.flat)
    assert curvature == 96
    ch, cv = -curvature/3, -curvature/12
    assert ch == -32 and cv == -8
    print("Koszul: Ric=(-4,-4,8), R=0, |Ric|^2=96, K(0)=0.")
    print(f"Initial jets: H/t^3 -> {ch}, (V/V0-1)/t^4 -> {cv}.")
    return float(ch), float(cv)


def exact_curve():
    """p=1+4u^2, m=1-4u^2, U=m/p, |u|<1/2. Take
       du/dt=sqrt(U), a=sqrt(p), b=2sqrt(U), u(0)=0.
       A=sqrt(U) f, B=sqrt(U) g and dA/dt=U df/du+f U'/2.
       Therefore H=-32u^3 sqrt(U)/(pm), V/V0=sqrt(1-16u^4).
       Since u=t+O(t^3), these give the two proper-time jets directly.
    """
    # Multiplication by p^3 m clears all denominators in the two evolution
    # residuals and the Hamiltonian constraint below. Their numerators have
    # degree <= 6 in u. Seventeen distinct rational zeros suffice identically.
    for i in range(-8, 9):
        u = F(i, 19)
        p, m = 1+4*u*u, 1-4*u*u
        U, dU = m/p, -16*u/p**2
        f, df = 4*u/p, 4*m/p**2
        g, dg = -8*u/(p*m), -8/(p*m)-512*u**4/(p*m)**2
        h = 2*f+g
        ra, rb = 4/p-8*U/p**2, 8*U/p**2
        assert U*df+f*dU/2 + ra+U*h*f == 0
        assert U*dg+g*dU/2 + rb+U*h*g == 0
        assert 2*ra+rb + U*(h*h-2*f*f-g*g) == 0
        assert h*p*m == -32*u**3 and p*p*U == 1-16*u**4
    print("Rational polynomial identities: evolution and constraints vanish.")


def numerical(ch, cv):
    """Integrate the diagonal SU(2) equations without imposing a1=a2,
    using the frame structure constants and the full mixed K equations.
    """
    def ricci(lengths):
        lambdas = 2*lengths**2/np.prod(lengths)
        x, y, z = lambdas
        differences = np.array([y-z, z-x, x-y])
        return (lambdas**2-differences**2)/2

    def rhs(t, y):
        lengths, rates = y[:3], y[3:]
        return np.concatenate((lengths*rates, -ricci(lengths)-sum(rates)*rates))

    def proper(u):
        return quad(lambda v: sqrt((1+4*v*v)/(1-4*v*v)), 0., u,
                    epsabs=1e-14, epsrel=2e-14)[0]

    u = np.linspace(-.3, .3, 121)
    t = np.array([proper(x) for x in u])
    p, m = 1+4*u**2, 1-4*u**2
    speed = np.sqrt(m/p)
    ref = np.vstack([np.sqrt(p), np.sqrt(p), 2*speed, 4*u*speed/p,
                     4*u*speed/p, -8*u*speed/(p*m)])
    states = np.empty_like(ref)
    solutions = {}
    for sign in [1, -1]:
        sol = solve_ivp(rhs, (0., sign*float(t[-1])), [1., 1., 2., 0., 0., 0.],
                        method="DOP853", dense_output=True, max_step=.002,
                        rtol=4e-14, atol=2e-15)
        assert sol.success, sol.message
        mask = sign*t >= 0
        states[:, mask] = sol.sol(t[mask])
        solutions[sign] = sol.sol
    assert np.max(np.abs(states-ref)) < 2e-11
    assert np.max(np.abs(states[:3]-states[:3, ::-1])) < 2e-11
    assert np.max(np.abs(states[3:]+states[3:, ::-1])) < 2e-11
    lengths, rates = states[:3], states[3:]
    H = rates.sum(axis=0)
    vol = np.prod(lengths, axis=0)/2
    assert np.max(np.abs(vol-np.sqrt(1-16*u**4))) < 2e-11
    assert np.max(np.abs(H+32*u**3*speed/(p*m))) < 2e-11
    scalar = np.array([sum(ricci(v)) for v in lengths.T])
    constraint = scalar+H**2-(rates**2).sum(axis=0)
    assert np.max(np.abs(constraint)) < 5e-11
    print("Independent diagonal ADM: 121 samples on -0.30 <= u <= 0.30.")
    print("Max absolute state error < 2e-11. Max Hamiltonian residual < 5e-11.")
    print("Time reflection verified. Momentum constraint zero by homogeneity and frame.")
    # Even remainders in both ratios. Eliminate t^2 and t^4 separately.
    ts = np.array([.04, .02, .01])
    ys = solutions[1](ts)
    r = np.vstack([ys[3:].sum(axis=0)/ts**3,
                   (ys[:3].prod(axis=0)/2-1)/ts**4])
    ext = r @ np.array([1., -20., 64.])/45
    assert abs(ext[0]-ch) < 2e-6 and abs(ext[1]-cv) < 2e-6, ext
    print("Richardson extrapolation at t=0.04, 0.02, 0.01: %.5f, %.5f." % tuple(ext))


if __name__ == "__main__":
    expected = initial_data()
    exact_curve()
    numerical(*expected)
