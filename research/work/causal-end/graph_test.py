"""Local successor predictions. Finite identities and exact geometric tails.

No event of an infinite past is chosen uniformly. Finite DAGs here check
transport only, including what is lost at a finite truncation of the past.
"""
from fractions import Fraction as F
from itertools import product
import numpy as np

rng = np.random.default_rng(510825)


def close(a, b, tol=6e-11):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)


def haar(d):
    z = rng.normal(size=(d, d)) + 1j*rng.normal(size=(d, d))
    return np.linalg.qr(z)[0]


def check_support(d, alive, kind):
    """Rotate both a deterministic shift and channels with two active Kraus
    operators; allow a dark reducing block. A has rank one."""
    I = np.eye(d)
    A = np.zeros_like(I)
    A[0, 0] = 1
    if kind == 'shift':
        K = np.zeros_like(I)
        K[np.arange(alive-1), np.arange(1, alive)] = 1
        kraus = [K]
    else:
        # A rank-one loss, with small nonzero loss probability.
        A[0, 0] = .3
        iso = haar(2*alive)[:, :alive] @ np.diag(np.sqrt(1-np.diag(A)[:alive]))
        kraus = []
        for k in np.vsplit(iso, 2):
            K = np.zeros((d, d), complex)
            K[:alive, :alive] = k
            kraus.append(K)
    kraus[0][alive:, alive:] = np.eye(d-alive)
    U = haar(d)
    kraus = [U@k@U.conj().T for k in kraus]
    A = U@A@U.conj().T
    P = U[:, :alive]@U[:, :alive].conj().T

    def T(b):
        return sum(k.conj().T@b@k for k in kraus)

    close(T(I)+A, I)
    R, Q, survival = A, 0, I
    ranks = [0]
    for n in range(1, 3*d+2):
        Q = Q + R
        survival, R = T(survival), T(R)
        close(Q, I-survival)
        close(P@Q@P, Q)
        ranks.append(np.linalg.matrix_rank(Q, tol=1e-10))
        if kind == 'shift':
            assert ranks[-1] == min(n, alive)
        if n == d:
            assert ranks[-1] == alive
            lo = np.linalg.eigvalsh(U[:, :alive].conj().T@Q@U[:, :alive])[0]
            assert lo > 0
            assert np.linalg.eigvalsh(Q-lo*P).min() > -1e-11
    stop = next(i for i in range(d+1) if ranks[i] == ranks[i+1])
    assert all(r == alive for r in ranks[stop:])
    if kind == 'shift':
        assert stop == alive


for dim, case in product((1, 2, 5, 10, 19), ('shift', 'two')):
    for size in sorted({dim, (dim+1)//2}):
        check_support(dim, size, case)
print('Support: d steps, sharp shift, two Kraus operators and a dark block')


def transport(adj):
    """Input already topologically ordered. No time coordinate is used."""
    n = len(adj)
    assert not np.any(np.tril(adj))
    deg = adj.sum(axis=0)
    roots = deg == 0
    D = int(deg.max())
    ends = ~adj.any(axis=1)
    M = ends.sum()
    P = (rng.random((n, n))+.1)*adj
    P /= np.where(ends, 1, P.sum(axis=1))[:, None]
    back = adj / np.maximum(1, deg)
    close(back.sum(axis=0), ~roots)
    close(P.sum(axis=1), ~ends)
    # Flow conserved at all nonsources.
    budget = rng.random(n)*roots
    for i in range(n):
        budget += budget[i]*P[i]
    close(budget@P, budget*(~roots))
    close(budget[roots].sum(), budget[ends].sum())
    f = rng.random(n)
    for W in (P, back):
        # Direct DFS over actual paths is independent of matrix multiplication.
        H = np.zeros((n, n))
        children = [np.flatnonzero(row) for row in adj]
        for start in range(n):
            todo = [(start, 0, 1.)]
            while todo:
                node, j, mass = todo.pop()
                if ends[node]:
                    H[start, j] += mass
                for child in children[node]:
                    todo.append((child, j+1, mass*W[node, child]))
        h = ends.astype(float)
        dual = f
        for j in range(1+max(np.where(H > 0)[1])):
            close(h, H[:, j])
            close(f@h, dual@ends)
            if W is P:
                assert h.sum() <= M*D**int(j)+1e-9
                assert budget@h <= budget[ends].sum()+1e-9
            else:
                # At a lower boundary, the lost mass is exactly the mass on
                # minimal points. A true past-infinite order has no such term.
                close((W@h).sum(), h.sum()-h[roots].sum())
            h, dual = W@h, dual@W
        close(h, 0.)
        if W is P:
            close(H.sum(axis=1), 1.)


def hasse(n):
    rel = np.triu(rng.random((n, n)) < .17, k=1)
    for i in range(n):
        rel |= rel[:, i, None] & rel[None, i, :]
    return rel & ~(rel@rel)


for N in (10, 16, 23, 32, 41):
    transport(hasse(N))
print('Transport: forward and backward path sums, budgets, source correction')


def power(j):
    return F(2)**j


def lanes(k):
    return 1 if k >= 1 else (2 if k == 0 else 2*4**(-k))


def prob(k):
    return power(-k-1)/lanes(k)


def right_tail(n):
    """Sum over K>=n of m_K P(K), using the exact right geometric tail."""
    hi = max(10, n+2)
    return sum(lanes(k)*prob(k) for k in range(n, hi))+power(-hi)


for R in (1, 5, 21, 80):
    # Probabilities beyond the left and right cuts, respectively.
    lower, upper = power(-R-2), power(-R-1)
    assert sum(prob(k) for k in range(-R, R+1))+lower+upper == 1
    assert sum(prob(k) for k in range(1, R+1))+upper == F(1, 2)
    # E[m_K] diverges even though each realised m_K is finite.
    assert sum(lanes(k)*prob(k) for k in range(-R, R+1))+upper == power(R)


def collector_adj(m, form):
    # Two ordinary layers, then single/balanced-ring/arm-ring collectors.
    L = 1 if form == 'one' else (m if form == 'ring' else 3*m)
    adj = np.zeros((2*m+L, 2*m+L), bool)
    for i in range(m):
        adj[i, i+m] = True
        j = (i+1) % m
        if form == 'one':
            adj[i+m, 2*m] = True
        elif form == 'ring':
            adj[i+m, [2*m+i, 2*m+j]] = True
        else:
            adj[i+m, [2*m+i, 3*m+i]] = True
            adj[2*m+i, 4*m+i] = True
            adj[3*m+i, 4*m+j] = True
    return adj


for m, form in product((1, 2, 8, 32), ('one', 'ring', 'arms')):
    G = collector_adj(m, form)
    transport(G)
    assert (~G.any(axis=1)).sum() == (1 if form == 'one' else m)
    assert G.sum(axis=0).max() == (m if form == 'one' else
                                  (1 if form == 'ring' and m == 1 else 2))
    # Every member of this finite window is connected in the unoriented graph.
    seen = np.zeros(len(G), bool)
    seen[0] = True
    for _ in range(len(G)):
        seen |= (G|G.T)@seen
    assert seen.all()
    if form == 'ring':
        close(G/np.maximum(1, G.sum(axis=0)),
              G/np.maximum(1, G.sum(axis=1))[:, None])


# The phase is part of the local state. Test non-diagonal effects as well.
U = np.diag([1., np.exp(2j*np.pi*np.sqrt(2))])
v = np.array([1., 1.])/np.sqrt(2)
for arm in (False, True):
    dim = 5 if arm else 3
    V = haar(dim)
    B = V@np.diag(rng.random(dim))@V.conj().T
    post = (B[2, 2]+B[3, 3])/2 if arm else B[2, 2]
    trial = (U.conj().T@B[:2, :2]@U + post*np.eye(2))/2
    for n in range(-64, 65):
        occurrence = right_tail(n)
        ordinary, collect = right_tail(n+1), lanes(n)*prob(n)
        assert ordinary == collect == occurrence/2 == power(-n-1)
        psi = np.linalg.matrix_power(U, n)@v
        val = psi.conj()@trial@psi
        ordinary_val = (U@psi).conj()@B[:2, :2]@(U@psi)
        close(val, float(ordinary/occurrence)*ordinary_val
              + float(collect/occurrence)*post)
print('Lanes: exact heavy tails and phase predictions, one collector and two ring variants')


# One active level (an ancillary past mark n may distinguish roots); at K
# all m_K lanes feed the same d-1 vertices, the last of which is terminal.
for dim in (2, 3, 7, 18):
    P = np.zeros((dim, dim))
    P[0, 0:2] = .5
    for j in range(1, dim-1):
        P[j, j+1] = 1.
    sink = np.eye(dim)[-1]
    close(P.sum(axis=1)+sink, 1.)
    q = np.zeros(dim)
    for j in range(dim+6):
        h = np.linalg.matrix_power(P, j)@sink
        if j < dim-1:
            close(h[0], 0.)
            close(h[1:].sum(), 1.)
        else:
            close(h[1:], 0.)
            for n in (-9, -1, 0, 3, 10):
                k = n+j-(dim-1)
                close(h[0], float(prob(k)*lanes(k)/right_tail(n)))
        q += h
        if j == dim-2:
            close(q[0], 0.)
            close(q[1:], 1.)
        if j == dim-1:
            close(q[0], .5)
            close(q[1:], 1.)
    for R in (1, 6, 40):
        # Counts from the d-1 common positions are exactly one per distance.
        # At distance d-1 the count suddenly equals m_K.
        truncated = sum(prob(k)*lanes(k) for k in range(-R, R+1))
        assert truncated+power(-R-1) == power(R)
print('Sharp window: distances 0 through d-2 cost one vertex each, d-1 has divergent mean')


# A constant-width example for *unweighted* linear offspring predictions.
T = np.array([[1., 0., 0.], [0., 2., 1/3], [0., 0., 0.]])
A = np.array([0., 0., 1.])
assert (T@np.ones(3)+A)[1] > 1
for n in range(-32, 33):
    x = power(n)/(1+power(n))
    y = power(n+1)/(1+power(n+1))
    direct, all_three, last = 1-x, 2*x/3, x/3
    assert direct+all_three+last == 1
    mass = direct+3*all_three
    assert mass*(1-y) == 1-x and mass*y == 2*x and last == x/3
    total = float(mass)*np.array([1-float(y), float(y), 0.])+float(last)*A
    close(total, np.array([1-float(x), float(x), 0.])@T)
for j in range(1, 21):
    close((np.linalg.matrix_power(T, j)@A)[1], 2**(j-1)/3)
# Dividing by the number of outgoing edges changes this expectation:
# the second component (1-x/3)*2*x/(1+x) is not affine in x.
xs = np.array([1/3, 1/2, 2/3])
assert np.linalg.matrix_rank(np.column_stack(
    (1-xs, xs, (1-xs/3)*2*xs/(1+xs)))) == 3
for mask in range(16):
    G = np.zeros((16, 16), bool)
    for j in range(4):
        G[3*j:3*j+3, 3*j+3:3*j+6] = True if mask & 2**j else np.eye(3, dtype=bool)
    G[12:15, 15] = True
    assert G.sum(axis=0).max() <= 3 and (~G.any(axis=1)).sum() == 1
    assert all(G[i, i+3] for i in range(12))  # three covering chains before the sink
    transport(G)
print('Width three: unweighted CP transport, exponential powers, failure of affine row normalisation')
