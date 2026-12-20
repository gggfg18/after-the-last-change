"""Finite checks for C1-C14. The zero set and compactness claims need the text."""
import itertools
import math

import numpy as np
from scipy.integrate import quad

_rng = np.random.default_rng(4260)


def square(v):
    return float(np.vdot(v, v).real)


def proj(v):
    x = np.asarray(v, dtype=complex)
    return np.outer(x, x.conj()) / square(x)


def basis(d):
    e = np.eye(d, dtype=complex)
    return [proj(e[j]) for j in range(d - 1)] + [
        proj(e[j] + z * e[k]) for j, k in itertools.combinations(range(d), 2)
        for z in (1, 1j)
    ]


def random_unitary(n):
    a = _rng.standard_normal((n, n)) + 1j * _rng.standard_normal((n, n))
    return np.linalg.qr(a)[0]


def check_branch():
    d, r = 2, 3
    unity = np.eye(2 * d)
    projectors = [np.kron(A, np.eye(2)) for A in basis(d)]
    omega = random_unitary(2 * d)[:, 0]
    outcomes = [Q for P in projectors for Q in (P, unity-P)]
    count = 0
    for t in (0., .125, 2.816, 15.2):
        V = random_unitary(2*d)
        U = (V * np.exp(-1j*t*np.arange(2*d))) @ V.conj().T
        for size in range(r):
            total = 0.
            for word in itertools.product(outcomes, repeat=size):
                W = unity.copy()
                for Q in word:
                    W = Q @ W
                xi = W @ omega
                total += square(xi)
                for P in projectors:
                    flip = (square((unity-P)@U@P@xi)
                            + square(P@U@(unity-P)@xi))
                    norm = square((P@U - U@P)@xi)
                    assert abs(flip-norm) < 1.e-13
                    assert np.linalg.norm((P@U-U@P)@xi - (
                        P@W@U - U@P@W - P@(W@U-U@W))@omega) < 1.e-13
                    count += 1
            assert abs(total-len(projectors)**size)<1.e-12
    print(f'C2: {count} weighted prefix identities and all outcome sums passed')


def check_questions():
    count = 0
    for d in range(2, 7):
        ps = basis(d)
        I = np.eye(d)
        omega = I.ravel()/np.sqrt(d)
        columns = np.asarray([A.ravel()/np.sqrt(d) for A in [I]+ps]).T
        assert np.linalg.matrix_rank(columns) == d*d
        dual = np.linalg.inv(columns)
        for j in range(d*d-1):
            v = dual[j+1].conj()
            phase = np.eye(d*d)-2*proj(v)
            assert np.linalg.norm(phase@omega-omega) < 1.e-13
            changed = np.linalg.norm(phase@columns-columns, axis=0)
            assert changed[j+1] > 1.e-4
            assert max(np.delete(changed, j+1)) < 1.e-12
            count += 1
    # Only two projections. Their words of length two recover all 2x2 matrices.
    p, q = basis(2)[:2]
    cols = [a.ravel() for a in (np.eye(2), p, q, p@q, q@p)]
    assert np.linalg.matrix_rank(cols[:3]) == 3
    assert np.linalg.matrix_rank(cols) == 4
    print(f'C4: d=2..6, {count} deleted-question obstructions, '
          'word depth 1 vs 2 verified')


def check_hidden():
    # Finite spectral counterpart of C7. The trigonometric polynomial can
    # have additional roots. Only the selected and off-menu points are checked.
    dates = sorted({a+b*np.sqrt(2.) for a in range(4) for b in range(4-a)})
    delta = .74
    g = np.polynomial.polynomial.polyfromroots(np.exp(-1j*delta*np.array(dates)))
    g = g/np.sum(np.abs(g))
    energy = np.arange(len(g))*delta
    psi = np.sqrt(np.abs(g))
    v = np.exp(-1j*np.angle(g))*psi
    assert abs(np.vdot(v, psi)) < 1.e-12
    Q = proj(v)
    I = np.eye(len(g))
    X = np.array([[0., 1.], [1., 0.]])
    G = np.kron(np.eye(2), I-Q) + np.kron(X, Q)
    assert np.linalg.norm(G.conj().T@G-np.eye(len(g)*2)) < 1.e-13
    def unitary(t):
        return (G * np.tile(np.exp(-1j*t*energy), 2))@G
    def pair(t):
        initial = np.kron([1., 0.], psi)
        amp = np.dot(g, np.exp(-1j*t*energy))
        changed = square((unitary(t)@initial)[len(g):])
        assert abs(changed-abs(amp)**2) < 1.e-12
        return changed
    assert max(pair(t) for t in dates) < 1.e-24
    missed = pair(5.5)
    assert missed > .05
    # Arbitrary interleaved rotations on the measured subsystem.
    count = 0
    for waits in itertools.product((1., np.sqrt(2.)), repeat=3):
        b = np.array([1., 0.])
        vector = np.kron(b, psi)
        for d in waits:
            rot = random_unitary(2)
            b = rot @ b
            vector = unitary(d) @ (np.kron(rot, I) @ vector)
        expected = np.kron(b, np.exp(-1j*sum(waits)*energy)*psi)
        assert np.linalg.norm(vector-expected)<1.e-12
        count += 1
    print(f'C7: {len(dates)} sampled sums silent, {count} interleavings, '
          f'off-menu flip probability {missed:.8f}')


def check_dates():
    for a in (.009, .044, .5, 1.):
        val = quad(lambda x: -math.log(x), 0, a/2)[0]*2
        assert abs(val-a*(1+math.log(2/a))) < 1.e-12
    for n in (10, 100, 1000):
        # Multiples of tau at the exact bandwidth threshold.
        assert abs(np.exp(-2j*math.pi*n)-1) < 1.e-11
        assert abs(np.exp(-2j*math.pi*(n+.5))+1) < 1.e-11
    # Countably atomic law, level k draws a uniform dyadic grid (0,1],
    # with weight 2^-k. For lambda=2 pi 2^n all k<=n give zero flips;
    # each k>n contributes exactly half on average by roots of unity.
    for n in range(1, 9):
        cutoff = 14
        observed = 0.
        for k in range(1, cutoff+1):
            phase = (2**n*np.arange(1, 2**k+1)) % 2**k
            avg = np.mean(np.sin(np.pi*phase/2**k)**2)
            assert abs(avg-(.5 if k>n else 0.))<1.e-13
            observed += avg*2**(-k)
        assert abs(observed + .5*2**(-cutoff)-.5*2**(-n)) < 1.e-14
        assert abs(np.sin(np.pi*2**n/2**(n+1))**2-1)<1.e-14
    print('C8-C10: sparse interval integrals, spectral aliases and '
          '8 dyadic ensembles passed')


def check_stability():
    # C11 projection onto scalar time cells in a direct sum of spectral modes.
    for n in (7, 8, 11):
        t = np.linspace(.1, 2., 39)
        mu = _rng.uniform(0,1,len(t))
        mu /= np.sum(mu)
        nu = _rng.uniform(0,1,n)
        nu /= np.sum(nu)
        x = np.sqrt(nu)
        lam = _rng.uniform(0,20,n)
        phase = np.exp(-1j*np.outer(t, lam))
        cells = np.repeat(np.eye(3), 13, axis=0)
        B = np.linalg.qr(np.sqrt(mu)[:, None]*cells)[0]
        V = random_unitary(n)
        wave = (np.sqrt(mu)[:, None]*phase*x)@V.T
        err = square(wave - B@(B.T@wave))
        basis_err = np.sqrt(mu)[:, None]*phase
        residual = basis_err-B@(B.T@basis_err)
        assert abs(err - np.dot(np.sum(abs(residual)**2, axis=0), nu)) < 1.e-13
    # C13: two orthogonal path labels yield one full alarm; a single
    # selected difference output erases it. No registered branch at p=0.
    q = np.array([[1.,1.],[1.,-1.]])/np.sqrt(2.)
    for p in (0., 1.e-8, .3, 1.):
        wave = np.sqrt(p/2)*np.ones(2)
        assert abs(square(q@wave)-p) < 1.e-14
        assert abs((q@wave)[1]) < 1.e-14
    print('C11/C13: spectral projection formula and coherent-port checks passed')


if __name__ == "__main__":
    check_branch()
    check_questions()
    check_hidden()
    check_dates()
    check_stability()
