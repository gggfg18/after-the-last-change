"""Independent finite checks for grid-past.md. No random seed or outside data needed."""
from itertools import product

import numpy as np
from scipy.integrate import quad

PI = np.pi


def close(a, b):
    np.testing.assert_allclose(a, b, atol=4e-11, rtol=4e-11)


def classical(n):
    # Canonical row coordinates in the original (q,p), with tau=beta=1.
    i = np.arange(1, n + 1)
    w = 2 * PI * i / n
    a = np.sqrt(2 * (n - i) / n)
    a[-1] = 1
    arg = np.outer(np.arange(n), w)
    c, s = np.cos(arg), np.sin(arg)
    U = np.block([[a*w*c, -a*s], [s/a, c/(a*w)]]) / np.sqrt(n)
    E, D = np.eye(n), np.zeros((n, n))
    J = np.block([[D, E], [-E, D]])
    close(U @ J @ U.T, J)
    cov = np.diag(np.r_[w**-2, np.ones(n)])
    close(U[:n] @ cov @ U[:n].T, E)
    C, S = np.diag(np.cos(w)), np.diag(np.sin(w))
    T = np.block([[C, S/w], [-S*w, C]])
    close(U @ T, np.vstack([np.roll(B, 1, axis=0) for B in (U[:n], U[n:])]))
    R = np.diag(np.r_[np.ones(n), -np.ones(n)])
    close(U[:n] @ R, U[(-np.arange(n)) % n])


def decoding():
    for n in [2, 4, 8, 16, 32]:
        u, v = np.indices((n, n))
        for m in range(1, n+1):
            # Lexicographic optimum with I={0,...,m-1}, fallback to zero.
            g = np.minimum(u, v)
            g = np.where(g < m, g, 0)
            close(g, g.T)
            close((g == u).mean(), m/n - (m/n)**2/2 + m/(2*n*n))
        for rate in [.01, 1/n, .6, 1.]:
            prob = np.where(u == v, min(rate*n, 1.), max(0., (n*rate-1)/(n-1)))
            close(prob.mean(), rate)
            close(np.mean(prob*(np.minimum(u,v)==u))/rate, .5 + min(1.,1/(n*rate))/2)


def bias(k, x):
    j = np.arange(k)
    w = np.exp(-j*x)
    return (k-1)*.5 - w @ j / w.sum()


def kernel(x, b):
    # Equivalent exponential form remains finite when b is large.
    return 2*PI*(-np.expm1(-b*x))*(-np.expm1(-b*(2*PI-x)))/(-2*np.expm1(-2*PI*b))


def phase_limit(L, beta):
    u = np.exp(-beta * np.arange(L) * 2*PI/L)
    return np.sqrt(u).sum()**2 / (L * u.sum())


def branch_test(L):
    # Two inequivalent U**L sectors, with arbitrary holes, winding and degeneracy.
    levels = np.r_[np.arange(L), L+np.arange(L)[::2], .31+np.arange(L)[1:], .31+2*L]
    n = len(levels)
    k = np.arange(n)
    # e^{-i E_j t} for t=0,...,L-1, tau=hbar=1.
    u = np.exp(-2j*PI*np.outer(np.arange(L), levels)/L)
    code = np.roll(np.eye(n, dtype=complex), 2, axis=0)
    alt = np.exp(2j*PI*np.outer(k,k)/n)/np.sqrt(n)
    close(alt.conj().T@alt, np.eye(n))
    flags = np.isclose(levels, np.rint(levels))
    # Project seeds to the two sectors, translate, and check completeness.
    def test_povm(seed):
        col = (u[:,None,:]*seed[None,:,:])/np.sqrt(L)
        M = col[:,:,:,None]*col[:,:,None,:].conj()
        M *= (flags[:,None] == flags)
        close(M.sum(axis=(0,1)), np.eye(n))
        close(u[1,:,None]*M[-1]*u[1,None,:].conj(), M[0])
        return M
    D = test_povm(alt)
    M = test_povm((code+0j))
    for b in [.05,.8,12.]:
        lam = np.exp(-b*levels*2*PI/L)
        lam /= lam.sum()
        root = np.sqrt(lam)
        mid = 0.
        seed = np.zeros((n,n))
        for flag in [flags, ~flags]:
            S = np.zeros(n)
            v = np.zeros((n,n))
            for ell in range(L):
                mask = flag & (np.floor(levels).astype(int)%L == ell)
                weights = np.where(mask, root, 0.)
                S += np.sort(weights)[::-1]
                indices = k[mask][np.argsort(-root[mask])]
                v[indices,np.arange(len(indices))] = 1/np.sqrt(L)
            seed += v @ v.T
            mid += S@S/L
        single = u[:,:,None]*seed*u[:,None,:].conj()
        close(single.sum(axis=0),np.eye(n))
        close(np.einsum('aij,aji,i,j->',single,single,root,root),mid)
        for read in (D,M):
            p = np.einsum('abij,abji,i,j->',D,read,root,root).real
            assert p <= mid+1e-11
        assert mid <= phase_limit(L,b)+1e-11
        exact = np.tanh(PI*b/2)/(L*np.tanh(PI*b/(2*L)))
        close(phase_limit(L,b),exact)


def ring(n):
    dim, L = 2**n, 2*n
    states = list(product([-1, 1], repeat=n))
    lookup = {x:i for i,x in enumerate(states)}
    x = np.array(states)
    one = np.array([lookup[(-row[-1],) + row[:-1]] for row in states])
    idx = np.arange(dim)
    powers = [idx]
    for _ in range(L):
        powers.append(one[powers[-1]])
    close(powers[-1], idx)
    assert all(np.all(p != idx) for p in powers[1:-1])
    R = np.array([lookup[(row[0],) + tuple(-v for v in row[:0:-1])] for row in states])
    close(R[R], idx)
    close(R[one[R]], powers[-2])
    powers = np.array(powers[:-1])
    close(x[one], np.column_stack((-x[:, -1], x[:, :-1])))
    # Rows of projs are obtained from explicit permutation matrices.
    projs = np.fft.ifft(np.eye(dim)[powers].transpose(0,2,1), axis=0)
    levels = 2*PI*np.arange(L)/L
    H = np.einsum("i,ijk->jk", levels, projs)
    close(H.conj()[np.ix_(R,R)], H)
    close(np.diagonal(projs, axis1=1, axis2=2), np.ones((L,dim))/L)
    close(np.einsum("i,ijk->jk", np.exp(-1j*levels), projs), np.eye(dim)[one].T)
    # Explicit XOR labels for the surviving coherences after nonselective readout.
    delta = idx[:, None] ^ idx[None, :]
    masks = {}
    for mask in range(1, dim):
        subset = [j for j in range(n) if mask & (1 << j)]
        m = len(subset)
        g = 1
        while not any(all(i in subset for i in range(j, n, g)) for j in range(g)):
            g *= 2
        K = L//g
        C = (((powers ^ idx) & mask) == 0).mean(axis=1)
        r = np.arange(L)
        close(C, (r == 0).astype(float) + 2.**(-m)*(r % g != 0))
        mu = np.fft.ifft(C)
        assert mu.real.min() > -1e-11 and np.max(abs(mu.imag)) < 1e-11
        masks[mask] = (m, K, mu.real)

    for b in [.05, .7, 5., 200.]:
        w = np.exp(-b*levels)
        w /= w.sum()
        gamma = np.einsum("i,ijk->jk", w, projs)*L/dim
        close(np.diag(gamma), np.ones(dim)/dim)
        root = np.einsum('i,ijk->jk',np.sqrt(w*L/dim),projs)
        close(root @ root, gamma)
        close(np.linalg.norm(np.diag(root))**2, phase_limit(L,b))
        overlap = dim*gamma[idx,one]
        close(abs(overlap), np.full(dim,abs(w @ np.exp(-1j*levels))))
        E = w @ levels
        principal = kernel(levels, b)
        grouped = np.bincount(delta.ravel(), weights=(gamma*H.T).real.ravel())
        costs = []
        for mask,(m,K,mu) in masks.items():
            # Sum matrix elements from the independently constructed Hamiltonian.
            actual = grouped[(idx & mask) == 0].sum() - E
            a = levels[1]
            target = a*((1-2.**(-m))*bias(L,b*a) + 2.**(-m)*bias(K,b*a))
            close(actual, target)
            close(actual, principal @ mu)
            costs.append((m, actual))
            if m == 1:
                close(actual, (levels.mean()-E)/2+a*np.tanh(b*a/2)/4)
            if mask in (1,dim//2-1,dim-1,dim//3):
                dephased = gamma*((delta & mask) == 0)
                post = np.einsum('ijk,kj->i', projs, dephased)
                g = L//K
                close(post, 1/L+2.**(-m)*(w-np.tile(w.reshape(g,K).mean(axis=0),g)))
        for m in range(1,n+1):
            close(costs[2**m-2][1], min(c for count,c in costs if count==m))

        # Lift one phase by 2*pi. Dynamics on the grid and all equalities survive.
        high = levels.copy()
        high[-1] += 2*PI
        new_w = np.exp(-b*high)
        new_w /= new_w.sum()
        new_H = np.einsum("i,ijk->jk",high,projs)
        new_g = np.einsum("i,ijk->jk",new_w,projs)*L/dim
        changed = ((new_g*new_H.T)*((delta & 1)==0)).sum().real - high @ new_w
        assert changed > principal @ masks[1][2] + 1e-9

    if n <= 4:
        # Three operator checks, with no postulated classical history.
        z = np.diag(x[:,0])
        eig = lambda t: np.einsum("i,ijk->jk",np.exp(-1j*t*levels),projs)
        for r in range(1,L):
            U = eig(r)
            close(U.conj().T @ z @ U, np.diag(x[powers[r],0]))
        p = (np.eye(dim)+z)/2
        def flip(steps):
            U = eig(n/steps)
            state = p @ gamma @ p
            for _ in range(steps):
                state = U @ state @ U.conj().T
                state = (state + z @ state @ z)/2
            return np.trace((np.eye(dim)-p) @ state).real/.5
        close(flip(1),1.)
        assert flip(400) < .12

    return len(masks)*4


def kernels():
    for b in [.05,.75,4.,10.]:
        for r in [1,2,5,10]:
            c = quad(lambda x:kernel(x,b)*np.cos(r*x)/PI,0,2*PI,
                     epsabs=1e-12,epsrel=1e-12,limit=120)[0]
            close(c, -2*b/(b*b+r*r))
        # Non-real first moment of a two-level projection. Check the weaker bound.
        for gap in [.01,.7,PI,2*PI+.2,13.]:
            p0 = 1/(1+np.exp(-b*gap))
            C1 = .5*(1+p0*np.exp(1j*gap)+(1-p0)*np.exp(-1j*gap))
            delta = gap*(p0-.5)
            assert delta >= 2*np.tanh(b*PI/2)*(1-C1.real)/PI - 1e-12


if __name__ == "__main__":
    for n in range(2,14):
        classical(n)
    decoding()
    print("A1,A4,A5: 12 canonical maps and reverse-pair decoding checks passed.")
    total = sum(ring(n) for n in (2,4,8))
    print(f"A2,A3,A6,A7: {total} temperature/subset cases; lifted spectra and grid deletion passed.")
    kernels()
    print("A7,A8: 16 Fourier coefficients and 20 complex-moment bounds passed.")
    for L in range(2,9):
        branch_test(L)
    print("A10: cyclic optimum, 21 inhomogeneous spectral tests and branch overlaps passed.")
