"""Algebra checks of three.md. Run python -B -W error three.py."""
from itertools import product

import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import expm


def smooth(x, lo, hi):
    z = min(1., max(0., (x-lo)/(hi-lo)))
    return z*z*(3.-2.*z), 6.*z*(1.-z)/(hi-lo)


def potential(Y, d):
    # Row order C,D,U. Columns p,q,Q.
    p, q, Q = Y.T
    r, rho = q/p, Q/p
    H, Hp = smooth(Q[0], 4*d, 8*d)
    chi, chip = np.array([smooth(y, d, 2*d) for y in rho]).T
    chi, chip = 1.-chi, -chip
    Z = q*chi
    grad = np.column_stack((-r*rho*chip, chi, r*chip))
    grad[0] = [0., 0., Hp*Z[2]]
    grad[2] *= H
    return Z[1]+H*Z[2], grad, H, Hp, chi, chip


def check_algebra():
    rng = np.random.default_rng(793)
    d = 1./64
    cases = set()
    trials = 0
    for bands in product((.4*d, 1.5*d, .8), repeat=3):
        for _ in range(120):
            p = rng.dirichlet([2., 2., 2.])
            rho = np.array(bands)*rng.uniform(.9, 1.1, 3)
            if p@rho < 16*d:
                continue
            r = rho*rng.uniform(-1., 1., 3)
            Y = np.column_stack((p, p*r, p*rho))
            _, grad, H, Hp, ch, cp = potential(Y, d)
            for i, j in [(0, 1), (2, 0), (2, 1)]:
                a, b = rng.uniform(.05, 1., 2)
                flow = np.array([a-b, a*r[i]-b*r[j], a*rho[i]-b*rho[j]])
                change = np.zeros_like(Y)
                change[i], change[j] = -flow, flow
                # Derivatives of both quadratic potentials along this edge.
                for col, z in [(1, r), (2, rho)]:
                    value = 2*z@change[:, col] - (z*z)@change[:, 0]
                    assert abs(value+(a+b)*(z[i]-z[j])**2) < 3e-15
                value = np.sum(grad*change)
                h = 1e-7*min(p)
                numerical = (potential(Y+h*change, d)[0]
                             - potential(Y-h*change, d)[0])/(2*h)
                assert abs(value-numerical) < 5e-7
                trials += 1
                if (i, j) == (0, 1):
                    exact = (ch[j]*flow[1] + r[j]*cp[j]*a*(rho[i]-rho[j])
                             - Hp*Y[2, 1]*ch[2]*flow[2])
                    assert abs(value-exact) < 2e-15
                    if max(rho[i], rho[j]) < d:
                        cases.add("low counted")
                        assert abs(value-flow[1]) < 2e-15
                    if 0 < H < 1 and ch[2] > 0:
                        cases.add("transition")
                elif (i, j) == (2, 0):
                    if value != 0:
                        cases.add("UC gap")
                        assert rho[j]-rho[i] >= 2*d
                elif H < 1:
                    if value != 0:
                        cases.add("UD gap")
                        assert abs(rho[i]-rho[j]) >= 4*d
                else:
                    cases.add("UD cancellation")

                    def remainder(u, v):
                        return (r[v]*ch[v]+ch[v]*(r[u]-r[v])
                                + r[v]*cp[v]*(rho[u]-rho[v])-r[u]*ch[u])
                    assert abs(value-a*remainder(i, j)-b*remainder(j, i)) < 2e-15
                    sq = (r[i]-r[j])**2 + (rho[i]-rho[j])**2
                    assert abs(value) <= 8*(a+b)*sq/d + 2e-15
    assert len(cases) == 5
    print(f"{trials} edge checks passed: {', '.join(sorted(cases))}.")


def check_stop():
    # Exact lifted finite generator: (U,C,D labels encoded by i=2,0,1),
    # count k, score s. The kth jump reaching n moves to a sink labelled s.
    n, T = 4, 3.7
    lam = n**.75
    rates = np.array([[0., 1.6, .8], [.7, 0., .9], [1., 1.3, 0.]])
    L = rates.T - np.diag(rates.sum(axis=1))
    g = lambda s: max(-1., min(1., s/lam))
    F = lambda s: .5*s*s/lam if abs(s) <= lam else abs(s)-.5*lam
    keys = [(i, k, s) for k in range(n+1) for s in range(-k, k+1, 2)
            for i in (range(3) if k < n else [-1])]
    size = len(keys)
    proj = np.zeros((3, size))
    weight = np.zeros_like(proj)
    U, V = np.zeros_like(proj), np.zeros_like(proj)
    G = np.zeros((size, size))
    init = np.zeros(size)
    for z, (i, k, s) in enumerate(keys):
        if k == n:
            continue
        if k == 0:
            init[z] = [0.5, 0.2, 0.3][i]
        proj[i, z], weight[i, z] = 1., g(s)
        for j in range(3):
            rate = rates[i, j]
            if not rate:
                continue
            f = (j-i) if {i, j} == {0, 1} else 0
            kk = k+abs(f)
            target = keys.index((j if kk < n else -1, kk, s+f))
            G[target, z] += rate
            G[z, z] -= rate
            V[j, z] -= rate*(kk == n)
            U[j, z] += rate*((g(s+f) if kk < n else 0.)-g(s))
    assert_allclose(proj@G, L@proj+V, atol=1e-14)
    assert_allclose(weight@G, L@weight+U, atol=1e-14)
    # Integrate all state masses using a single block matrix exponential.
    block = np.zeros((2*size, 2*size))
    block[:size, :size] = G
    block[size:, :size] = np.eye(size)
    end, integrals = np.split(expm(T*block) @ np.r_[init, np.zeros(size)], 2)
    assert abs(end.sum()-1) < 1e-13
    assert np.linalg.norm(V@integrals, 1) <= 1+1e-12
    assert (abs(U)@integrals).sum() <= 1+n/lam+1e-12
    current = (weight@integrals) @ [rates[0,1], -rates[1,0], 0.]
    ES = end @ [abs(s) for i,k,s in keys]
    EF = end @ [F(s) for i,k,s in keys]
    assert ES-lam/2 <= EF+1e-12 and EF <= current+n/(2*lam)+1e-12
    print(f"Stopped chain: E|S|={ES:.9f}, E[F]={EF:.9f}, signed integral={current:.9f}.")


if __name__ == "__main__":
    check_algebra()
    check_stop()
    print("All finite checks passed.")

