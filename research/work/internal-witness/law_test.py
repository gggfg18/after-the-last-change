"""Finite checks of B2-B7 in unchanged-law.md. No outside data or writes.

A finite mesh of the absorbing flow is tested only at grid-aligned times.
It is not a continuous-time example with a unital moving ideal. Numerical
cases test identities, not the universal quantifiers or asymptotic proofs.
"""
import numpy as np


rng = np.random.default_rng(400217)
eye = lambda n: np.eye(n, dtype=complex)
I = eye(2)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.diag([1., -1.]).astype(complex)
pauli = [X, Y, Z]
maxerr = {}


def adj(x):
    return x.conj().T


def sample(n, m):
    return rng.normal(size=(n, m)) + 1j*rng.normal(size=(n, m))


def isometry(n, m):
    return np.linalg.qr(sample(n, m))[0]


def density(n, r):
    a = sample(n, r)
    z = a @ adj(a)
    return z / np.trace(z).real


def projector(x):
    return x @ adj(x)


def check(tag, a, b, tol=2.e-11):
    e = np.max(np.abs(a-b)) / (1. + np.max(np.abs(b)))
    assert np.isfinite(e) and e < tol, (tag, e)
    maxerr[tag] = max(maxerr.get(tag, 0.), float(e))


def w(channel, a):
    a2 = adj(a) @ a
    m = channel(a)
    return channel(a2) + a2 - adj(m) @ a - adj(a) @ m


def family(n):
    """n^2 rank-one projections whose linear span includes all matrices."""
    result = []
    for k, ket in enumerate(eye(n).T):
        result.append(np.outer(ket, ket))
        for j in range(k):
            for c in (1., 1j):
                v = (ket + c*eye(n)[j])/np.sqrt(2.)
                result.append(np.outer(v, v.conj()))
    assert len(result) == n**2
    assert np.linalg.matrix_rank(np.array(result).reshape(n*n, n*n)) == n*n
    return result


def dilation():
    cases = 0
    certificate = 1.
    for n in (2, 4, 8):
        basis = family(n)
        for multiplicity in (1, 2, 4):
            v = isometry(n*multiplicity, n)

            def sigma(a):
                return np.kron(a, eye(multiplicity))

            def p(a):
                return adj(v) @ sigma(a) @ v

            def d(a):
                return sigma(a) @ v - v @ a

            check("unital", p(eye(n)), eye(n))
            # A certificate valid simultaneously for all input states of
            # this particular finite channel. The smallest eigenvalue is
            # a lower bound for the average, hence also for the maximum.
            avg = sum(w(p, a) for a in basis)/len(basis)
            lam = np.linalg.eigvalsh(avg)[0]
            assert lam > 1.e-6
            certificate = min(certificate, lam)
            for rank in (1, n):
                for _ in range(10):
                    a, b = sample(n, n), sample(n, n)
                    check("gram", w(p, a), adj(d(a)) @ d(a))
                    check("product", d(a@b), sigma(a) @ d(b)+d(a) @ b)
                    check("compression", adj(v) @ d(a), p(a)-a)
                    h = p(a)-a
                    assert np.linalg.eigvalsh(w(p, a)-adj(h)@h)[0] > -2.e-12
                    rho = density(n, rank)
                    q = projector(isometry(n, int(rng.integers(1, n))))
                    r = eye(n)-q
                    actual = np.trace(q@rho@q@p(r)) + np.trace(r@rho@r@p(q))
                    check("sequential", actual, np.trace(rho@w(p, q)))
                    assert abs(actual.imag) < 1.e-12 and -1.e-12 < actual.real < 1.+1.e-12
                    lhs = np.trace(rho@adj(b)@w(p,a)@b).real**.5
                    rhs = np.trace(rho@w(p,a@b)).real**.5
                    rhs += np.linalg.norm(a,2)*np.trace(rho@w(p,b)).real**.5
                    assert lhs <= rhs + 1.e-11
                    cases += 1
    print("B2/B5: %d dilation and flip checks, 9 finite channels, "
          "minimum common certificate %.6g" % (cases, certificate))


def arrival():
    # The restriction to the grid is exact at these discrete steps.
    m = 32
    x = np.arange(m+1)
    e = x[:, None, None]*I/m
    a = np.array([sample(2, 2) for _ in x])
    static = np.repeat(a[:1], len(x), axis=0)
    live = a-static
    f = lambda h: np.maximum(0, x-h)
    assert np.all(live[0] == 0.)
    count = 0
    for t in range(m+1):
        for h in range(m+1):
            assert np.array_equal(f(h)[f(t)], f(h+t))
            now = a[f(t)]
            future = a[f(t+h)]
            frozen = f(t) == 0
            assert np.all(now[frozen] == future[frozen])
            assert np.array_equal(frozen, e[f(t),0,0]==0.)
            assert np.all(live[f(t)][frozen]==0.)
            if h:
                assert np.all(e[f(t+h)][~frozen,0,0] != e[f(t)][~frozen,0,0])
            count += len(x)
    print("B3/B4: %d grid cases of absorption and persistence" % count)


def short_steps():
    q = (I+X)/2
    for h in np.geomspace(1.e-4,.5,32):
        u = np.diag(np.exp(1j*np.array([-1.,1.])*h/2))
        rotation = lambda a: adj(u) @ a @ u
        weight = -np.expm1(-h)/2
        phase_noise = lambda a: (1.-weight)*a + weight*Z@a@Z
        check("rotation", w(rotation, q), np.sin(h/2)**2*I)
        check("phase", w(phase_noise, q), weight*I)
        assert .24*h**2 < np.linalg.eigvalsh(w(rotation, q))[0] < .251*h**2
        assert .39*h < np.linalg.eigvalsh(w(phase_noise,q))[0] < .501*h
    print("B6: 32 steps, spin rotation and dephasing bounds")


def two_branches():
    def tr(x,y,z):
        return np.kron(np.kron(x,y),z)
    b = [tr(a,I,eye(3)) for a in pauli]
    c = [tr(I,a,eye(3)) for a in pauli]
    j = [u+v for u,v in zip(b,c)]
    triplet = np.array([[1.,0.,0.,0.], [0.,2.**-.5,2.**-.5,0.],
                        [0.,0.,0.,1.]]).T
    swap = np.kron(2.*projector(triplet)-eye(4),eye(3))
    check("swap", sum(a@a for a in j), 4*(eye(12)+swap))
    omega = triplet.reshape(-1)/np.sqrt(3.)
    bell = np.kron(np.array([1.,0.,0.,1.])/np.sqrt(2.),eye(3)[0])
    src = np.column_stack([bell]+[a@bell for a in b])
    dst = np.column_stack([omega]+[np.sqrt(3./8.)*(a@omega) for a in j])

    def complete(frame):
        check("orthogonal", adj(frame)@frame,eye(4))
        qmat = np.linalg.qr(frame,mode='complete')[0]
        return np.column_stack((frame,qmat[:,4:]))

    u = complete(dst) @ adj(complete(src))
    check("unitary", adj(u)@u,eye(12))
    lower = .5-1/np.sqrt(6.)

    def rates(v):
        early = [v@a@adj(v) for a in b]
        return [(.5*eye(12)-.25*(a@z+z@a))
                for late in (b,c) for a,z in zip(early,late)]

    exact = rates(u)
    for q in exact:
        check("sharp", np.vdot(omega,q@omega), lower)
    check("optimal", np.linalg.eigvalsh(sum(exact)/6)[0],lower)
    for _ in range(150):
        v = isometry(12,12)
        # Operator bound checks the chosen triple for every state.
        assert np.linalg.eigvalsh(sum(rates(v))/6)[0] >= lower-1.e-12
    print("B7: 150 random operator inequalities and all 6 sharp "
          "rates %.12f" % lower)


if __name__ == '__main__':
    dilation()
    arrival()
    short_steps()
    two_branches()
    print("max |delta|/(1+max|reference|):", " ".join(
        "%s=%.3g" % (k,v) for k,v in sorted(maxerr.items())))
