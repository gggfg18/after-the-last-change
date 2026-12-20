"""Finite cross-checks for half-sphere.md and one-energy.md.

Run python -B -W error oscillator_test.py. Only B1-B7 and F1-F6 formulas
are sampled. In particular a finite section of a projection is generally
not a projection; the sum-of-squares tests use the finite sections as such.
"""
from math import factorial, gamma, gcd, pi, sqrt

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from scipy.special import eval_genlaguerre, eval_hermite, pbdv, roots_hermite, roots_legendre


DIM = 16
K = np.arange(DIM)
ODD = 2*K + 1


def check_small(a, tol=2e-11):
    residual = np.max(np.abs(a))
    assert residual < tol, residual


def polynomials(a):
    """Hermite basis without exp(-a^2/2), normalized on the half line for odd n."""
    return np.array([sqrt(2/(sqrt(pi)*2**n*factorial(n))) * eval_hermite(n, a)
                     for n in range(2*DIM)])


def rotate(B, theta, indices=K):
    # The diagonal is fixed exactly, even when the off-diagonal is tiny.
    return B*np.exp(1j*(indices[:, None]-indices[None, :])*theta)


def normalize(v):
    return v/np.linalg.norm(v)


def projector(v):
    return np.outer(v, v.conj())


def check_basis():
    # B1-B2. Positive half of Gaussian quadrature. Odd products are even.
    a, weights = roots_hermite(4*DIM)
    pos = a > 0
    values = polynomials(a[pos])[ODD]
    check_small((values*weights[pos]) @ values.T - np.eye(DIM))
    check_small(polynomials(0.)[ODD])
    # The included constraint eigenvalues are integers of magnitude < 2*DIM.
    spectrum = ODD[:, None] - np.arange(2*DIM)[None, :]
    times = np.arange(4*DIM)*2*pi/(4*DIM)
    mean = np.mean(np.exp(-1j*times[:, None, None]*spectrum), axis=0)
    check_small(mean - np.eye(2*DIM)[ODD])
    print("B1-B2: half-line normalization, boundary and group average passed.")


def threshold(r):
    nodes, weights = roots_legendre(96)
    a = r*(nodes+1)/2
    values = polynomials(a)[ODD]
    B = (values*(weights*np.exp(-a*a))) @ values.T * (r/2)
    check_small(B-B.T, 2e-15)
    return (B+B.T)/2


def check_phase(B):
    # B3. Project in the full finite tensor product, including unmatched levels.
    theta = .43
    ket = np.zeros(2*DIM, complex)
    ket[ODD] = np.exp(1j*K*theta)
    rows = 2*DIM*K + ODD
    block = np.ix_(rows, rows)
    R = np.kron(B, projector(ket))[block]
    check_small(R - rotate(B, theta))
    check_small(np.kron(np.eye(DIM), projector(ket))[block] - np.eye(DIM))
    angles = 2*pi*np.arange(DIM+1)/(DIM+1)
    check_small(np.mean([projector(np.exp(1j*K*t)) for t in angles], axis=0)
                - np.eye(DIM))
    psi = normalize(np.exp(.21j*K)/(K+1))
    rho = projector(psi)
    check_small(np.trace(rho @ R) - np.trace(rotate(rho, -theta) @ B))

    # B4, F1-F2. Coherence on 0,3,9,12 has angle period 2pi/3 in B,
    # hence pi/3 in F, which uses the original scalar phase.
    rho = projector(normalize(psi * np.isin(K, [0, 3, 9, 12])))
    check_small(rotate(rho, 2*pi/3) - rho)
    check_small(rotate(rho, pi/3, ODD) - rho)
    assert np.linalg.norm(rotate(rho, pi/6, ODD) - rho) > .1
    check_small(rotate(B, 2*theta) - rotate(B, theta, ODD))
    for levels in ([1, 3, 5, 7], [0, 6, 14], [2, 11, 17], [3]):
        ns = np.asarray(levels)
        g = gcd(*(int(j-ns[0]) for j in ns))
        effect = projector(np.ones(len(ns))/sqrt(len(ns)))
        for j in range(36):
            change = np.linalg.norm(rotate(effect, 2*pi*j/36, ns) - effect)
            assert (change < 1e-12) == (g*j % 36 == 0)
    print("B3-B4, F1-F2: phase compression, conditional trace and 144 period checks passed.")


def check_thresholds():
    # B5. Direct integral vs Wronskian vs positive Laguerre polynomial sum.
    for r in (.13, .75, sqrt(1.5), sqrt(2.5), 2., 3., 4.):
        B = threshold(r)
        b = np.diag(B, -1)
        assert np.all(b < 0)
        H = polynomials(r) * np.exp(-r*r/2)
        u = H[ODD]
        du = np.sqrt(2*ODD)*H[ODD-1] - r*u
        W = du[1:]*u[:-1] - du[:-1]*u[1:]
        check_small(b + W/4)
        squares = [factorial(k)/gamma(k+1.5)*eval_genlaguerre(k, .5, r*r)**2
                   for k in range(DIM-1)]
        j = np.arange(1, DIM)
        d = np.sqrt(j*(j+.5))
        check_small(b + r**3*np.exp(-r*r)*np.cumsum(squares)/d)
        bounds = np.linalg.eigvalsh(B)
        assert bounds[0] > -1e-12 and bounds[-1] < 1+1e-12

        # B6. All occupied k have their k+1 level in the section. Squaring
        # after compression omits a nonnegative tail of the full answer.
        psi = normalize(np.exp(.17j*K)*(K < DIM-1)/(1+K))
        weights = abs(psi)**2
        for theta, eta in [(0., 2*pi), (.06, .92), (2., -1.4), (.2, .23)]:
            delta = theta-eta
            diff = rotate(B, theta) - rotate(B, eta)
            square = diff @ diff
            gram = np.sum(4*weights[None, :]*B**2 *
                          np.sin((K[:, None]-K[None, :])*delta/2)**2)
            check_small(np.dot(weights, np.diag(square)) - gram)
            lower = 4*np.sin(delta/2)**2 * np.dot(weights[:-1], b*b)
            assert lower-1e-12 <= gram <= 1+1e-12
            if theta != 0:
                assert lower > 0 and square[0, 0].real > 0
            # Averaging both labels together removes initial coherences.
            angles = 2*pi*np.arange(DIM+1)/(DIM+1)
            avg = np.mean([np.linalg.norm((rotate(B, theta+a)
                           - rotate(B, eta+a)) @ psi)**2 for a in angles])
            check_small(avg - gram)
            # B7. Reconstruct the short arc and the orientation independently.
            M, N = rotate(B, theta)[:2, :2], rotate(B, eta)[:2, :2]
            ratio = np.linalg.norm(M-N, 2)/(2*abs(b[0]))
            check_small(2*np.arcsin(min(1., ratio)) - abs(np.angle(np.exp(1j*delta))))
            check_small((M @ N)[0, 0].imag - b[0]**2*np.sin(-delta))
    print("B5-B7: 105 adjacent integrals and 28 angle and dephasing checks passed.")


def slope(E):
    val, derivative = pbdv(E-.5, 0.)
    return sqrt(2)*derivative/val


def robin_fd(n, lam):
    # Second-order centered stencil. Eliminate the ghost point by the
    # Robin condition, then symmetrize using trapezoidal endpoint weight 1/2.
    h = 12/n
    diag = 1/h**2 + .5*(h*np.arange(n))**2
    diag[0] += lam/h
    offdiag = np.full(n-1, -.5/h**2)
    offdiag[0] *= sqrt(2)
    return eigh_tridiagonal(diag, offdiag, eigvals_only=True,
                            select="i", select_range=(0, 9))


def check_robin():
    # F3-F5. Direct special-function derivatives vs Gamma ratios and ladder.
    for delta in (.0001, .001, .03, .1, .5, .85, .99):
        E = np.arange(64)+.5+delta
        m = np.array([slope(e) for e in E])
        ratios = np.array([-2*gamma(.75-e/2)/gamma(.25-e/2) for e in E])
        check_small(m/ratios - 1, 5e-9)
        check_small(m[1:]*m[:-1]/(2*E[:-1]+1) + 1, 5e-9)
        check_small(m[2:]/m[:-2] - (2*E[:-2]+3)/(2*E[:-2]+1), 5e-9)
        assert m[0] > 0 and np.all(m[1::2] < 0) and np.all(m[2::2] > m[0])
    for n in range(64):
        value, derivative = pbdv(n, 0.)
        assert (value == 0) == (n % 2 == 1)
        assert (derivative == 0) == (n % 2 == 0)
    check_small(slope(.5+1e-6)/1e-6 - sqrt(pi), 2e-6)
    lam = gamma(.25)/(2*gamma(.75))
    check_small(slope(1.)-lam)

    def boundary(E):
        val, derivative = pbdv(E-.5, 0.)
        return sqrt(2)*derivative - lam*val

    roots = np.array([brentq(boundary, 2*k+.5, 2*k+1.5) for k in range(10)])
    check_small(roots[0]-1.)
    assert np.all(abs(roots[1:]-np.round(roots[1:])) > .1)
    coarse, fine = robin_fd(1500, lam), robin_fd(3000, lam)
    check_small((4*fine-coarse)/3 - roots, 1e-7)
    print("F3-F5: 448 Robin slopes, 64 parity checks and 10 independent stencil energies passed.")


def check_leakage():
    # F6. Geometry has two levels in this section, but only |0,0> is physical.
    P = np.diag([1., 0., 0., 0.])

    def effect(t):
        return np.kron(np.eye(2), projector(np.array([1., np.exp(1j*t)])/sqrt(2)))

    for phi in (0., .8, pi, 5.3):
        A = effect(phi)
        check_small(P @ A @ P - P/2)
        leak = (np.eye(4)-P) @ A @ P
        check_small(P @ A @ A @ P - P @ A @ P @ A @ P - leak.conj().T @ leak)
        check_small(leak.conj().T @ leak - P/4)
        for psi in (0., .35, pi, 4.):
            B = effect(psi)
            check_small(P @ A @ P @ B @ P - P/4)
            check_small(P @ A @ B @ P - (1+np.exp(1j*(psi-phi)))*P/4)
    print("F6: 16 ordered products and the positive leakage identity passed.")


if __name__ == "__main__":
    check_basis()
    check_phase(threshold(1.))
    check_thresholds()
    check_robin()
    check_leakage()
