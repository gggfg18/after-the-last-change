"""Closed autonomous writers. Units hbar=1. No files, network or random input."""
from math import acos, cos, pi, sin, sqrt
import numpy as np
from scipy import sparse
from scipy.linalg import eigh_tridiagonal, expm
from scipy.sparse.linalg import expm_multiply
from scipy.special import comb


ERROR = {}
PRIORS = (0.37, 0.63)


def check(label, got, expected, tol=2.e-11):
    err = float(np.max(np.abs(np.asarray(got) - np.asarray(expected))))
    assert np.isfinite(err) and err < tol, (label, err)
    ERROR[label] = max(ERROR.get(label, 0.), err)


def triangle():
    omega = 1.77
    step = 2 * pi / (3 * omega)
    # Memory digits 0,1 are classical symbols; 2 is blank.
    states = np.array([[9*b+8, 9*b+3*b+2, 9*b+4*b] for b in (0, 1)])
    I = np.eye(18)
    W = I.copy()
    rho = np.zeros((18, 18))
    for b, block in enumerate(states):
        W[block, block] = 0.
        W[np.roll(block, -1), block] = 1.
        rho[block, block] = PRIORS[b] / 3.
    H = omega * (I + 1j * (W-W.T)/sqrt(3))
    check("unitary", W.T@W, I)
    check("positive spectrum", np.linalg.eigvalsh(H)/omega, [0.]*2+[1.]*14+[2.]*2)
    check("trace", np.trace(rho), 1.)
    check("stationarity", H@rho, rho@H)
    check("phase", expm(-1j*H*step), np.exp(-2j*pi/3)*W)
    projectors = [np.diag(np.isin(np.arange(18), indices).astype(float))
                  for indices in states.T]
    P0 = projectors[0]
    p = np.trace(P0@rho).real
    check("entrance", p, 1./3)
    check("orthogonal readout", P0@rho, rho@P0)
    sig = P0@rho@P0/p
    assert np.linalg.norm(H@sig-sig@H) > .5
    for t in np.linspace(-.25, 6., 93)*step:
        U = expm(-1j*H*t)
        check("stationarity", U@rho@U.conj().T, rho)
        branch = U@sig@U.conj().T
        for k, P in enumerate(projectors):
            a = np.exp(-1j*omega*t)*(1.+2*cos(omega*t-2*pi*k/3))/3.
            for block in states:
                check("transfer amplitude", U[np.roll(block, -k), block], a)
            check("conditional probability", np.trace(P@branch), abs(a)**2)
            check("unconditional probability", np.trace(P@U@rho@U.conj().T), 1./3)
            check("H7", np.trace(rho@P0@U.conj().T@P@U@P0)/p, np.trace(P@branch))
    heis = []
    for n in range(5):
        U = expm(-1j*H*step*n)
        for k, P in enumerate(projectors):
            Pt = U.conj().T@P@U
            check("history", Pt, projectors[(k-n) % 3])
            for earlier in heis:
                check("compatible steps", earlier@Pt, Pt@earlier)
            heis.append(Pt)
    for b, block in enumerate(states):
        proj = np.diag(I[block[0]])
        U = expm(-1j*H*step)
        for loc in block[1:]:
            out = np.diag(I[loc])
            proj = out@U@proj
        check("two copies", np.trace(proj@rho@proj.conj().T), PRIORS[b]/3)
    for gen, target in [(omega*I, 0), (H, 1), (2*omega*I-H, 2)]:
        U = expm(-1j*gen*step)
        check("changed law", U@rho@U.conj().T, rho)
        check("changed law", np.trace(projectors[target]@U@sig@U.conj().T), 1.)
    print("H2-H4,H7: 18 states, 93 offsets, 15 compatible history projectors, 3 laws")


def rates(N):
    om = 2./(N+1)
    bonds = om*.5*np.sqrt(np.arange(1, N+1)*np.arange(N, 0, -1))
    diagonal = np.r_[bonds, 0.] + np.r_[0., bonds]
    c = diagonal.max()
    assert c <= 1.+1.e-14 and 2*bonds.max() <= 1.+1.e-14
    return om, bonds, c, c-diagonal


def full_chain(N):
    # Local digits are blank=0, mobile=1+b, retained=3+b.
    M = np.diag([0., 1., 1., 0., 0.])
    block = np.kron(M, np.eye(5))+np.kron(np.eye(5), M)
    for b in range(2):
        a, d = (1+b)*5, (3+b)*5+1+b
        block[a, d] = block[d, a] = 1.
    ev = np.linalg.eigvalsh(block)
    assert ev.min() >= -1.e-15 and ev.max() <= 2.+1.e-15
    om, bonds, c, site = rates(N)
    length = N+1
    dim = 5**length
    H = sparse.csr_matrix((dim, dim))

    def embed(small, j, width):
        tail = sparse.kron(sparse.csr_matrix(small), sparse.eye(5**(length-j-width)),
                           format="csr")
        return sparse.kron(sparse.eye(5**j), tail, format="csr")

    for j in range(length):
        H += site[j]*embed(M, j, 1)
        if j < N:
            H += bonds[j]*embed(block, j, 2)
    if N == 2:
        assert np.linalg.eigvalsh(H.toarray()).min() > -2.e-14
    hx = c*np.eye(length) + np.diag(bonds, 1) + np.diag(bonds, -1)
    for b in range(2):
        states = np.array([np.ravel_multi_index(
            [3+b]*j+[1+b]+[0]*(N-j), (5,)*length) for j in range(length)])
        legal = np.zeros((dim, length))
        legal[states, np.arange(length)] = 1.
        check("legal subspace", H@legal, legal@hx)
        check("local entrance", embed(M, 0, 1)@legal, legal@np.diag([1.]+[0.]*N))
        branch_state = sparse.diags(legal.sum(axis=1)/length,format="csr")
        check("stationary orbit",(H@branch_state-branch_state@H).toarray(),0.)
        for a in (0., .27, .5, 1., 1.45, 2.):
            t = a*pi/om
            # Exponentiate the full nearest-neighbour Hamiltonian.
            result = expm_multiply((-1j*t)*H, legal)
            check("full evolution", result, legal@expm(-1j*t*hx))
            if a == 1.:
                check("reflection", abs(result), legal[:, ::-1])
                digits = np.unravel_index(int(abs(result[:, 0]).argmax()), (5,)*length)
                assert digits == tuple([3+b]*N+[1+b])
    print("H5,H6: full tensor product dimension",dim,"N",N,"positive local terms, both source symbols")


def long_chains():
    npoints = 0
    for N in (2, 3, 4, 7, 12, 21, 36, 63):
        om, bonds, c, site = rates(N)
        assert min(site) >= 0.
        E, V = eigh_tridiagonal(np.full(N+1, c), bonds)
        check("spectrum", E, c+om*(np.arange(N+1)-N/2.))
        assert E[0] >= -1.e-14
        ns = np.arange(N+1)
        for t in np.linspace(0., 2*pi/om, 65):
            npoints += 1
            s = sin(om*t/2)**2
            dist = comb(N, ns)*s**ns*(1.-s)**(N-ns)
            psi = V@(np.exp(-1j*t*E)*V[0])
            check("binomial", abs(psi)**2, dist)
            check("return", abs(psi[0])**2, cos(om*t/2)**(2*N))
        for eps in (0., 1.e-4, .03, .25, .8):
            u = 2./om*acos((1.-eps)**(1./(2*N)))
            for sign in (-1., 1.):
                t = pi/om+sign*u
                psi = V@(np.exp(-1j*t*E)*V[0])
                check("window", abs(psi[-1])**2, 1.-eps)
    print("H6,H7: 8 chains, %d times, 80 window boundaries" % npoints)


if __name__ == "__main__":
    triangle()
    full_chain(2)
    full_chain(3)
    long_chains()
    print("absolute max", "%.3g" % max(ERROR.values()))
    print("Finite tests only. No branch sampled or time control supplied to the model.")
