"""Numerical cross-checks for D1–D6. The proofs cover arbitrary depth."""
import numpy as np

EPS = 2e-10


def adj(a):
    return a.conj().T


def proj(v):
    return np.outer(v, v.conj())


def basis(arrays):
    u, s, _ = np.linalg.svd(np.hstack(arrays), full_matrices=False)
    return u[:, s > EPS]


def model(n):
    d = 2*(n+1)
    kets = np.eye(d, dtype=complex)
    levels = {0: proj(kets[0]), 1: proj(kets[-1])}
    if n:
        for e, sign in ((2, 1), (4, -1)):
            levels[e] = sum(proj((kets[2*j-1] + sign*kets[2*j])/np.sqrt(2))
                            for j in range(1, n+1))
    H = sum(e*p for e, p in levels.items())
    assert np.allclose(sum(levels.values()), np.eye(d))
    assert all(np.allclose(H@p, e*p) for e, p in levels.items())
    def unitary(t):
        return sum(np.exp(-1j*e*t)*p for e, p in levels.items())
    def local(x):
        return np.kron(np.eye(n+1), np.asarray(x, dtype=complex))
    return kets, levels, unitary, local


def check(n):
    kets, levels, U, local = model(n)
    X = local([[0, 1], [1, 0]])
    Hgate = local([[1, 1], [1, -1]])/np.sqrt(2)
    P = local([[1, 1], [1, 1]])/2
    I = np.eye(len(P))
    T = U(np.pi)
    alg = [local(e.reshape(2, 2)) for e in np.eye(4)]
    Z = kets[:1].T
    for j in range(n+1):
        V = basis([a@Z for a in alg])
        assert Z.shape[1] == 2*j+1 and V.shape[1] == 2*j+2
        assert np.allclose(V@adj(V), np.diag([1]*(2*j+2) + [0]*(2*n-2*j)))
        for values in (Z, V):
            witness = max(np.linalg.norm((T@a-a@T)@values) for a in alg)
            assert bool(witness > EPS) == (j == n)
        Z = basis([q@V for q in levels.values()])

    circuit = Hgate @ np.linalg.matrix_power(U(np.pi/2)@X, n)
    def contrast(rho):
        pre = circuit@rho@adj(circuit)
        return np.trace(P@(pre-T@pre@adj(T))).real
    assert abs(contrast(levels[0])-1) < EPS

    if n:
        # A known wait pi/2 is detectable at two positions by itself.
        y = U(np.pi/2)@X@kets[0]
        assert np.linalg.norm(y+kets[2]) < EPS
        for beta in (0., .1, 1., 4., 12.):
            x = np.exp(-beta)
            rho = sum((x**e)*p for e, p in levels.items())
            Zbeta = np.trace(rho).real
            rho /= Zbeta
            assert abs(Zbeta-(1+x+n*(x**2+x**4))) < EPS
            assert np.allclose(T@rho@adj(T), rho)
            assert contrast(rho) >= 2/Zbeta-1-EPS
            reset = [local([[1, 0], [1, 0]])/np.sqrt(2),
                     local([[0, 1], [0, 1]])/np.sqrt(2)]
            touched = sum(k@rho@adj(k) for k in reset)
            tv = np.trace(P@(touched-T@touched@adj(T))).real
            assert abs(tv-(x+(x**2+x**4)/2)/Zbeta) < EPS
            assert abs(tv-np.trace(rho[-2:,-2:])) < EPS

    # Equation D1 with a nonstationary state and unrelated gap.
    R = np.random.default_rng(123+n)
    m = R.normal(size=P.shape) + 1j*R.normal(size=P.shape)
    rho = m@adj(m)
    rho /= np.trace(rho)
    u = U(.712)
    mismatch = sum(np.trace(a@u@b@rho@b@adj(u)@a) for a,b in ((I-P,P),(P,I-P)))
    comm = u@P-P@u
    assert abs(mismatch-np.trace(comm@rho@adj(comm))) < EPS
    return len(P), n+2


if __name__ == "__main__":
    pairs = [check(n) for n in range(10)]
    print("dimension and first detectable depth:", pairs)
    print("D1–D6: support, commutator, protocol and thermal checks passed.")

