"""Finite checks of reflecting ASEP. Run with python -B -W error.

Time is continuous, p+q=1, and Euler time s=(p-q)*t/N. No particles
enter or leave. Small sectors use the full generator, not a projection.
Later runs are deterministic-seeded sanity checks, not limit proofs.
No assertion about total variation exactly on the Euler transition.
"""
from itertools import combinations
from math import comb, cos, exp, lgamma, log, pi, sqrt

import numpy as np
from scipy.linalg import eigvalsh, expm
from scipy.special import rel_entr
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply


def close(x, y, atol=2e-11):
    np.testing.assert_allclose(x, y, rtol=2e-11, atol=atol)


def equilibrium(n, k, theta):
    """log partition function and mean number of particle-hole inversions."""
    h = np.arange(1, k+1, dtype=float)
    b = n-k+h
    # exp(-theta*j) avoids overflow from exp(+theta*j).
    a1, a2 = np.exp(-theta*h), np.exp(-theta*b)
    lz = (np.log1p(-a2) - np.log1p(-a1)).sum()
    mean = (h*a1/(1-a1) - b*a2/(1-a2)).sum()
    return lz, mean


def generator(n, k, p):
    occupied = np.array(list(combinations(range(n), k)))
    bits = np.zeros((len(occupied), n), dtype=np.int8)
    bits[np.arange(len(bits))[:, None], occupied] = 1
    encoding = {bytes(row): j for j, row in enumerate(bits)}
    Q = np.zeros((len(bits), len(bits)))
    for a, row in enumerate(bits):
        for i in range(n-1):
            if row[i] == row[i+1]:
                continue
            new = row.copy()
            new[i:i+2] = row[i:i+2][::-1]
            b = encoding[bytes(new)]
            Q[a, b] = p if row[i] else 1-p
            Q[a, a] -= Q[a, b]
    A = k*(2*n-k-1)//2 - occupied.sum(axis=1)
    close(A, (bits*np.cumsum(1-bits[:, ::-1], axis=1)[:, ::-1]).sum(axis=1))
    return bits, A, Q


def exact(n, k, p):
    q = 1-p
    theta = log(p/q)
    bits, A, Q = generator(n, k, p)
    U = np.full(len(bits), 1./len(bits))
    lz, mean = equilibrium(n, k, theta)
    eq = np.exp(-theta*A-lz)
    close(eq.sum(), 1)
    close(Q.sum(axis=1), 0)
    close(eq@Q, 0)
    flux = eq[:, None]*Q
    close(flux, flux.T)
    close(np.dot(eq, A), mean)
    close(np.dot(U, A), k*(n-k)/2)
    close(A.var(), k*(n-k)*(n+1)/12)
    close(rel_entr(U, eq).sum(), theta*k*(n-k)/2+lz-log(comb(n,k)))
    close(rel_entr(eq, U).sum(), log(comb(n,k))-lz-theta*mean)
    # Every site is initially exchangeable, but equilibrium is spatially tilted.
    close(U@bits, k/n)
    stationary_profile = eq@bits
    assert np.all(np.diff(stationary_profile)>0)
    u10 = (bits[:, :-1]*(1-bits[:, 1:])).sum(axis=1)
    u01 = ((1-bits[:, :-1])*bits[:, 1:]).sum(axis=1)
    close(Q@A, q*u01-p*u10)
    rates = -np.diag(Q)
    close(rates, p*u10+q*u01)
    close(U@rates, k*(n-k)/n)
    close(eq@rates, 2*p*q/(p-q)*(stationary_profile[-1]-stationary_profile[0]))
    # Uniform lower bound is on *real* jumps, not attempted moves.
    assert rates.min() >= q-1e-14
    j = n-k
    cam = bits[:, j].astype(float)
    full, = np.flatnonzero(A==0)
    one, = np.flatnonzero(A==1)
    close(eq[one]/eq[full], q/p)
    close([Q[full, one], Q[one, full]], [q, p])
    close([cam[full], cam[one]], [1,0])
    sym = Q*np.sqrt(eq[:, None]/eq[None, :])
    close(sym, sym.T)
    gap = 1-2*sqrt(p*q)*cos(pi/n)
    close(eigvalsh(-sym, subset_by_index=[0, 1]), [0, gap])
    P = expm(Q)
    close(P.sum(axis=1), 1)
    close(eq@P, eq)
    # Equilibrium is invariant at one time, but the interface can flip.
    avg = eq@cam
    flip = ((eq[:,None]*P)*(cam[:, None]!=cam[None, :])).sum()
    assert flip >= 2*avg*(1-avg)*(1-exp(-gap))-1e-11
    assert flip <= 1-np.dot(eq, np.exp(-rates))+1e-11
    assert 1-np.dot(eq, np.exp(-rates)) >= 1-exp(-q)-1e-11
    # Same semigroup for all starting laws. Relative entropy is nonincreasing.
    T = n/(p-q)
    laws = expm_multiply(csr_matrix(Q.T), U, start=0., stop=2*T, num=9)
    assert laws.min()>0
    close(laws.sum(axis=1), 1)
    D = rel_entr(laws, eq).sum(axis=1)
    tv = abs(laws-eq).sum(axis=1)/2
    assert np.all(np.diff(D)<1e-12) and np.all(np.diff(tv)<1e-12)
    for law in laws[::2]:
        pair = law[:,None]*Q
        a, b = np.where(np.triu(Q,1)>0)
        out, back = pair[a,b], pair[b,a]
        sigma = np.dot(out-back, np.log(out/back))
        close(sigma, -(law@Q)@np.log(law/eq))
    print('N=%d k=%d p=%.2f D(U||pi)=%.6f stationary jumps/unit=%.6f '
          'interface flip(1)=%.6f TV(s=.5,1,1.5)=%.5f,%.5f,%.5f' %
          (n,k,p,D[0],eq@rates,flip,tv[2],tv[4],tv[6]))


def scales():
    # Fixed field per bond costs order N^2 for uniform initial data.
    # Keeping total potential drop bounded is a different scaling.
    fixed = []
    weak = []
    for n in (90,900,9000):
        k=n//3
        ldim = lgamma(n+1)-lgamma(k+1)-lgamma(n-k+1)
        for arr, theta in ((fixed, log(4.)), (weak, log(4.)/n)):
            lz, mean = equilibrium(n,k,theta)
            D = lz + theta*k*(n-k)/2 - ldim
            H = lz + theta*mean
            assert 0 < D < theta*k*(n-k)/2
            assert 0 < H < ldim
            arr.append((D,H,exp(-lz)))
        print('N=%d fixed D/N^2=%.8f H(pi)=%.8f pi(A=0)=%.8f; '
              'bounded drop D/N=%.8f H(pi)/N=%.8f' %
              (n,fixed[-1][0]/n**2,fixed[-1][1],fixed[-1][2],
               weak[-1][0]/n,weak[-1][1]/n))
    close(fixed[-1][0]/n**2, log(4.)/9, 8.e-5)
    close(fixed[-1][1:],fixed[-2][1:])
    close(np.array(weak[-1][:2])/n, np.array(weak[-2][:2])/(n//10),.005)


def euler(x,s,a):
    """Integral of the shock profile up to x. Covers front collisions."""
    u=min(s,1.)
    return a*np.maximum(x-(1-a)*u,0.)+(1-a)*np.maximum(x-(1-a*u),0.)


def sample(n,replicas):
    # Exact continuous-time uniformization: Poisson rate 1 per bond,
    # independent direction, blocked attempts counted as no-ops.
    p, q = .8, .2
    k=n//3
    a=k/n
    rng=np.random.Generator(np.random.PCG64(20261217+n))
    rows=np.arange(replicas)
    state=np.zeros((replicas,n),np.int8)
    state[rows[:,None], np.argsort(rng.random((replicas,n)),axis=1)[:,:k]]=1
    previous=0.
    errors=[]
    masses=[]
    for s in (0.,.25,.50,.75,1.,1.25,1.50,2.):
        num=rng.poisson((n-1)*n*(s-previous)/(p-q),replicas)
        for base in range(0,int(num.max()),500):
            batch=min(500,int(num.max())-base)
            bonds=rng.integers(n-1,size=(batch,replicas))
            right=rng.random((batch,replicas))<p
            for t,i in enumerate(bonds):
                left_occ=state[rows,i]
                right_occ=state[rows,i+1]
                swap=(num>base+t) & (left_occ!=right_occ) & (left_occ==right[t])
                state[rows,i] ^= swap
                state[rows,i+1] ^= swap
        previous=s
        assert np.all(state.sum(axis=1)==k)
        empirical=state.cumsum(axis=1).mean(axis=0)/n
        target=euler(np.arange(1,n+1)/n,s,a)
        errors.append(abs(empirical-target).max())
        masses.append(empirical[n-k-1])
    late_jumps = (p*(state[:,:-1]*(1-state[:,1:])).sum(axis=1)
                  +q*((1-state[:,:-1])*state[:,1:]).sum(axis=1))
    # Deliberately loose finite-size checks; no fitted exponents.
    assert max(errors)<.04 and masses[2]>.07 and masses[-1]<.025
    assert abs(late_jumps.mean()-2*p*q/(p-q))<.20
    print('N=%d samples=%d: left mass/N s=0,.5,1,1.5,2: %s; '
          'max mean CDF error=%.6f, s=2 jumps/unit=%.6f' %
          (n,replicas,','.join('%.5f'%v for v in masses[::2]+[masses[-1]]),
           max(errors),late_jumps.mean()))


if __name__=='__main__':
    for args in [(4,1,.7),(6,4,.75),(8,4,.8),(10,4,.8)]:
        exact(*args)
    scales()
    for size in (48,96):
        sample(size,256)
    print('Exact finite checks and seeded samples passed. '
          'Euler and cutoff limits are analytical results, not sample inferences.')
