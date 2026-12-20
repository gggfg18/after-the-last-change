"""Finite deterministic checks for C2-C5, C7 and C9-C11 (not proofs of the limits)."""
from math import asin, exp, pi, sqrt
from itertools import product

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply
from scipy.special import jv


def check_local(lam):
    """Local PSD, Bell witnesses and actual infinite-chain matrix elements."""
    I = np.eye(8)
    b, a, h, m, oo, oi, io, ii = I
    e = (oo+ii)/sqrt(2)
    B, P = np.outer(b, b), np.outer(a, a)+np.outer(h, h)
    mu = .25
    K = np.kron(I, P)+np.kron(P, B)
    off = (lam*np.outer(np.kron(m, h), np.kron(a, b))
           + np.outer(np.kron(e, h), np.kron(h, b)))
    H = K-off-off.T+mu*np.kron(B, I-B)
    assert np.linalg.eigvalsh(H).min() > -1e-13
    assert np.linalg.eigvalsh(K+off+off.T).min() > -1e-13
    X = np.array([[0, 1], [1, 0]])
    Z = np.diag([1, -1])
    for M in (X, Z):
        assert np.allclose(np.kron(M, M)@e[4:], e[4:])
    # Pad to the left and right with vacuum.  Include the outgoing edge
    # one step beyond the set of starting head positions.
    states = [[b, a]+[b]*6]
    for n in range(1, 6):
        states.append([b, m]+[e]*(n-1)+[h]+[b]*(6-n))
    def elements(x, y):
        dots = [i@j for i, j in zip(x, y)]
        return sum(np.prod(dots[:i]+dots[i+2:]) *
                   (np.kron(x[i], x[i+1])@H@np.kron(y[i], y[i+1]))
                   for i in range(len(x)-1))
    reduced = np.array([[elements(x, y) for y in states] for x in states])
    assert np.allclose(np.diag(reduced), 2+mu)
    assert np.allclose(np.diag(reduced, 1), [-lam, -1, -1, -1, -1])
    assert np.allclose(np.triu(reduced, 2), 0)


def evolve(lam, s):
    size = int(2*s)+70
    d = .5*np.ones(size-1)
    d[0] *= lam
    H = diags([d, d], offsets=[-1, 1], format='csr')
    v = np.zeros(size)
    v[0] = 1
    a = expm_multiply(1j*s*H, v, traceA=0)
    assert abs(np.linalg.norm(a)-1) < 2e-11
    return a


def check_spectrum(lam):
    s = 13.3
    c = evolve(lam, s)
    def density(x):
        return 2*lam**2*np.sin(x)**2/(pi*(
            (2-lam**2)**2*np.cos(x)**2+lam**4*np.sin(x)**2))
    def poly(n, x):
        if n == 0:
            return 1.
        return ((np.sin((n+1)*x)+(1-lam**2)*np.sin((n-1)*x))
                /(lam*np.sin(x)))
    assert abs(quad(density, 0, pi)[0]-1) < 1e-11
    for n in (0, 1, 2, 7, 14):
        value = quad(lambda x: density(x)*poly(n,x)*np.exp(1j*s*np.cos(x)),
                     0, pi, complex_func=True, epsabs=1e-11)[0]
        assert abs(value-c[n]) < 1e-10


def check_limits():
    s = 800.
    c = evolve(1., s)
    n = np.arange(len(c))
    assert np.max(abs(c-1j**n*2*(n+1)*jv(n+1, s)/s)) < 1e-10
    for v in (.25, .5, .75):
        F = 2*(asin(v)-v*sqrt(1-v**2))/pi
        p = np.sum(abs(c[n<=v*s])**2)
        assert abs(p-F) < .006
    for tau in (1., 2.):
        errors = []
        for lam in (.25, .125, .0625):
            amp = evolve(lam, tau/lam**2)[0]
            errors.append(abs(abs(amp)**2-exp(-tau)))
        assert errors[-1] < .002 and errors[-1] < errors[0]


def check_extraction():
    """Moving-boundary identity with an arbitrary finite vector and detector."""
    k, N = 3, 16
    j = np.arange(N)
    f = np.exp(.13j*j**2)*np.sin(2+j)
    f /= np.linalg.norm(f)
    # Last layer of the inaccessible prefix has dimension one; append |e>.
    e = np.array([1, 0, 0, 1])/sqrt(2)
    u = np.arange((N-k)*4*2).reshape(N-k, 4, 2)
    z = np.cos(u**2)+1j*np.sin(u)
    z /= 1.3*np.linalg.norm(z)
    incoming = np.outer(e, [.1, .2j])
    F = np.diag(np.ones(N-1), 1)
    gen = .5j*(F+F.T)
    dz = np.einsum('ij,jab->iab', gen[k:, k:], z)
    dz[0] += .5j*incoming
    chi = np.einsum('i,iab->ab', f[k:].conj(), z)
    dchi = (np.einsum('i,iab->ab', (gen@f)[k:].conj(), z)
            + np.einsum('i,iab->ab', f[k:].conj(), dz))
    assert np.allclose(dchi, .5j*(f[k].conj()*incoming-f[k-1].conj()*z[0]))
    lower = np.einsum('iab,iac->bc', z, z.conj())-chi.T@chi.conj()
    assert np.linalg.eigvalsh(lower).min() > -1e-13


def check_exact(N=6):
    """Finite Bernoulli convolution, tridiagonalization and literal evolution."""
    E = np.array(list(product([-1,1], repeat=N))) @ (
        pi/(2*3.**np.arange(1,N+1)))
    E -= E.min()
    # QR of the low-degree Krylov block suffices for forbidden amplitudes.
    Q = np.linalg.qr(np.vander(E, N+1, increasing=True))[0]
    for k in range(1,N+1):
        forbidden = Q[:,:k].T @ (np.exp(-1j*3**k*E)*Q[:,0])
        assert np.linalg.norm(forbidden) < 1e-9
    # Build the full Jacobi matrix by reorthogonalized Lanczos.
    U = np.zeros((len(E),len(E)))
    U[:,0] = 1/sqrt(len(E))
    for j in range(1,len(E)):
        x = E*U[:,j-1]
        for _ in range(2):
            x -= U[:,:j]@(U[:,:j].T@x)
        U[:,j] = x/np.linalg.norm(x)
    A = U.T@(E[:,None]*U)
    assert np.max(abs(np.triu(A, 2))) < 1e-11
    assert np.min(np.diag(A, 1)) > 0
    w, v = eigh_tridiagonal(np.diag(A), np.diag(A, 1))
    assert w.min() > -1e-12
    for k in range(1,N+1):
        forbidden = v[:k]@(np.exp(-1j*3**k*w)*v[0])
        assert np.linalg.norm(forbidden) < 1e-9


def check_product():
    # N(r) integral and imaginary-axis growth. These checks evaluate only
    # the canonical product, not the existence of the positive correction.
    n = 10000
    j = np.arange(1., n+1)
    assert abs(2*np.sum(j*np.log((n/j)**2))/n**2-1) < 1e-6
    y = 10000.
    F = np.sum(j*np.log1p(y**2/j**4))
    assert abs(F/y-pi/2) < .001


def check_walsh():
    # In the 00/11 sector one logical value denotes a matching pair.
    # Layers n=0,1,2,3,4 with 0,0,1,2,3 pairs. Let the head really
    # backtrack between repeated checks; do not dephase the record bits.
    labels = [(n,x) for n in range(5)
              for x in product((0,1),repeat=max(0,n-1))]
    N = len(labels)
    H = np.zeros((N,N))
    for i,(n,x) in enumerate(labels):
        for j,(m,y) in enumerate(labels):
            if m == n+1 and y[:len(x)] == x:
                H[i,j] = H[j,i] = .5 if n==0 else .5/sqrt(2)
    E,V = np.linalg.eigh(H)
    times = [4.1,.23,.51,.36]
    steps = [(V*np.exp(1j*t*E))@V.T for t in times]
    cells = (0,1,0,1)
    words = list(product((0,1),repeat=2))
    histories = []
    for word in words:
        state = np.eye(N)[0]
        for j,U in zip(cells,steps):
            state = (U@state)*np.array([len(x)>j and x[j]==word[j]
                                        for n,x in labels])
        histories.append(state)
    W = (-1.)**(np.array(words)@np.array(words).T)
    sums = W@np.array(histories)
    gram = sums@sums.conj().T
    assert np.allclose(gram,np.diag(np.diag(gram)))
    assert np.max(gram.diagonal().real) <= 1+1e-12
    for i,S in enumerate(words):
        # Independent circuit implementing sign, store, compare, uncompute.
        state = np.zeros((N,4),complex)
        state[0,0] = 1
        for r,(j,U) in enumerate(zip(cells,steps)):
            out = np.zeros_like(state)
            for k,(_,x) in enumerate(labels):
                if len(x) <= j:
                    continue
                for a,z in enumerate((U@state)[k]):
                    if r<2 or ((a>>j)&1)==x[j]:
                        sign = (-1)**(int(r<2)*S[j]*x[j])
                        out[k,a^(x[j]<<j)] += sign*z
            state = out
        assert np.allclose(state[:,1:],0)
        assert np.allclose(state[:,0],sums[i])


if __name__ == "__main__":
    for coupling in (1., .5, .15):
        check_local(coupling)
        check_spectrum(coupling)
    check_limits()
    check_extraction()
    check_exact()
    check_product()
    check_walsh()
    print("C2-C5, C7, C9-C11, C13 finite checks passed.")

