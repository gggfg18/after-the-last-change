"""Finite-dimensional cross-checks of B1--B10, including singular inputs."""
from math import exp, log, sqrt
import numpy as np

rng = np.random.default_rng(240816)
tol = 3e-10
kappa = 1 + sqrt(2)


def adj(x):
    return x.conj().T


def unitary(n):
    z = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    return np.linalg.qr(z)[0]


def weights(n):
    w = np.exp(rng.normal(size=n))
    return w / w.sum()


def entropy(w):
    v = w[w > 0]
    return -v @ np.log(v)


def realtrace(x):
    return np.trace(x).real


def verify(case):
    n, m = 3 + case % 3, 3 + case % 2
    h = np.sort(rng.uniform(0, 4, n))
    g = np.exp(-h)
    g /= g.sum()
    gap = h[:, None] - h[None, :]
    gam = np.diag(g)
    # Columns are the occupied eigenvectors, including rank-deficient cases.
    thermal = case % 4 < 2
    r = n if thermal else 1 + (case // 2) % n
    F = np.eye(n) if thermal else unitary(n)[:, :r]
    z = g if thermal else weights(r)
    rho = (F * z) @ adj(F)
    sr = (F * np.sqrt(z)) @ adj(F)
    zeta = np.sum(abs(np.linalg.eigvalsh(rho - gam))) / 2
    a = 1 if case % 3 == 0 else m
    lam = weights(a)
    U = unitary(n * m).reshape(n, m, n, m)
    labels = np.arange(m) % 2
    if case % 6 == 0:
        # Perfect, non-disturbing readout of an energy partition.
        U *= 0
        for j in range(n):
            U[j, :, j, :] = np.roll(np.eye(m), j % 2, axis=0)
    mat = U.reshape(n * m, n * m)
    out = mat @ np.kron(rho, np.diag(np.pad(lam, (0, m-a)))) @ adj(mat)
    joint = out.reshape(n, m, n, m)
    field = np.einsum("ibjb->ij", joint)
    dev = np.einsum("ibic->bc", joint)
    T = np.zeros((m, m), complex)
    t = np.zeros(m)
    for i in (0, 1):
        ix = np.flatnonzero(labels == i)
        t[ix], T[np.ix_(ix, ix)] = np.linalg.eigh(dev[np.ix_(ix, ix)])
    t[abs(t) < 1e-14] = 0
    assert t.min() >= 0
    A = [np.zeros((n, n), complex) for _ in (0, 1)]
    ops, ys, probs = [], [], []
    cin = -entropy(z) - np.log(g) @ rho.diagonal().real
    cout = cin + h @ (field-rho).diagonal().real + entropy(t) - entropy(lam)
    ck = 0.
    for b in range(m):
        for j in range(a):
            v = np.einsum("b,ibk->ik", T[:, b].conj(), U[:, :, :, j]) * sqrt(lam[j])
            i = labels[b]
            A[i] += adj(v) @ v
            if t[b] == 0:
                assert np.linalg.norm(v @ sr) < tol
                continue
            offset = log(lam[j] / t[b])
            ops.append((v, offset))
            mass = abs(v @ F)**2 * z
            y = np.log(z)[None, :] - np.log(g)[:, None] + offset
            ys.extend(y.ravel())
            probs.extend(mass.ravel())
            if thermal and mass.sum() > 0:
                p = mass.sum()
                rev = realtrace(gam @ v @ adj(v))
                assert abs((mass * np.exp(-gap)).sum() - rev) < tol
                ck += (mass * gap).sum() + p * log(rev / p)
    Y, P = np.array(ys), np.array(probs)
    yi = np.log(z)[None, :] - np.log(g)[:, None]
    pi = abs(F)**2 * z
    assert abs(P.sum()-1) < tol and abs(P @ Y - cout) < tol
    assert abs((pi * yi).sum() - cin) < tol
    assert P @ np.exp(-Y) <= 1 + tol and (pi*np.exp(-yi)).sum() <= 1 + tol
    assert np.max(abs(sum(A)-np.eye(n))) < tol
    if thermal:
        assert -tol <= ck <= cout + tol
    branch = [sr @ E @ sr for E in A]
    err = max(0., 1-sum(realtrace(E @ f) for E, f in zip(A, branch)))
    spec = sum(abs(E)**2 * g for E in A)
    for s in (.05, .73, 3.5):
        phase = np.exp(1j*s*gap)
        q = sum(realtrace((phase*E) @ f) for E, f in zip(A, branch))
        diff2 = sum(np.linalg.norm((np.exp(1j*s*b)*phase*v-v) @ sr)**2
                    for v, b in ops)
        din2 = 2 * (pi * (1-np.cos(s*yi))).sum()
        dout2 = 2 * P @ (1-np.cos(s*Y))
        assert sqrt(max(0., 1-q)) <= sqrt(err) + sqrt(diff2) + tol
        assert sqrt(diff2) <= sqrt(din2) + sqrt(dout2) + tol
        if thermal:
            assert abs(diff2 - dout2) < tol
            L = (spec * (1-phase.real)).sum()
            assert sqrt(L) <= sqrt(err) + sqrt(max(0., 1-q)) + tol
    for W in (1., 2., 3.):
        cutoff = sqrt(spec[abs(gap) > W].sum()/2)
        bound = 2*(sqrt(err)+sqrt(2*zeta))
        bound += sqrt(2*kappa/W)*(sqrt(max(0.,cin))+sqrt(max(0.,cout)))
        assert cutoff <= bound + tol
        if thermal:
            assert cutoff <= 2*sqrt(err)+sqrt(2*kappa*max(0.,ck)/W)+tol
        assert P @ (Y**2/(W**2+Y**2)) <= kappa*cout/W+tol


for i in range(72):
    verify(i)

# B8 and B9 use different switches. Keep the switch as part of the device.
occ = 1/(1+exp(1))
for w in (1., 12., 10000.):
    N = int(1e4*w/occ)+1
    accept = w/(N*occ)
    assert accept < 1e-4 and abs(w-accept*N*occ) < tol
    assert accept*N*entropy(np.array([occ, 1-occ])) > w
    distribution = weights(4)
    coin = np.array([accept, 1-accept])
    delta = entropy(np.r_[accept*distribution, 1-accept])-entropy(coin)
    assert abs(delta - accept*entropy(distribution)) < tol

print("B1-B10: 72 finite models, 216 displacements, 216 cutoffs, 3 switches OK")
