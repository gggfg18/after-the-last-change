"""Independent finite checks of U2--U6, including an inactive component."""
import numpy as np
from scipy.linalg import expm, solve
from scipy.optimize import brentq


def check(seed, n, T):
    rng = np.random.default_rng(seed)
    m = 9
    pi = rng.uniform(.1, 1, m+1)
    pi /= pi.sum()
    # The last state has no jumps. Work on the active block without
    # renormalizing its probability, and add the inert mass explicitly.
    idle, pi = pi[-1], pi[:-1]
    flow = rng.uniform(.01, 1, (m, m))
    i, j = np.indices(flow.shape)
    pos = flow * ((j-i) % 3 == 1)
    hidden = (flow+flow.T) * (((j-i) % 3 == 0) & (i != j))
    scale = ((pos+pos.T+hidden).sum(axis=1)/pi).max()
    C, R, L = [f / (pi*scale)[:, None] for f in (pos, pos.T, hidden)]
    L -= np.diag(L.sum(axis=1))
    a, b = C.sum(axis=1), R.sum(axis=1)
    H = np.diag(a+b) - L
    A = pi @ (a+b)
    one = np.ones(m)
    assert np.allclose(pi @ C, pi*b)
    assert np.allclose(pi @ R, pi*a)
    # Work in an enlarged chain that keeps the number of positive jumps.
    # A negative jump goes to a cemetery. Positive step n is absorbing.
    Q = np.zeros((n*m+1, n*m+1))
    for h in range(n):
        rows = slice(h*m, (h+1)*m)
        Q[rows, rows] = -H
        if h == n-1:
            Q[rows, -1] = a
        else:
            Q[rows, (h+1)*m:(h+2)*m] = C
    P = pi @ expm(T*Q)[:m, -1]
    w = expm(-T*H) @ one
    d = pi @ w + idle
    g = solve(H, one-w)
    M = (pi*a) @ g
    assert M <= 1-d-A/4+1e-12
    assert abs((pi*(a+b)) @ g - (1-d)) < 1e-11
    assert pi @ g + idle*T <= T*(1-d)/np.log(1/d) + 1e-10
    qform = (pi*g) @ (H@g)
    assert (pi*(a+b)) @ (g*g) <= qform+1e-10
    assert qform <= T*(1-d)**2/np.log(1/d) + 1e-10
    u = [one]
    for h in range(n-1):
        u.append(solve(H, C @ u[-1]))
    Q1 = (pi*g) @ (C @ u[-1])
    assert 0 < P <= Q1*(1+1e-12)
    for alpha in (2., 4., 5.7, 9., 17.):
        eps = 1/(alpha-1)
        lc = (alpha-1)*np.log1p(-1/alpha)-np.log(alpha)
        Y = np.array([(pi*b) @ v**alpha for v in u])
        assert (np.diff(np.log(Y)) <= lc+1e-10).all()
        lm = np.log((pi*a) @ g**(1+eps)) / eps
        assert alpha*np.log(Q1) <= np.log(Y[-1])+lm+1e-10
        assert lm <= (alpha-2)*np.log(M)+np.log(pi@g + idle*T)+1e-10
        if alpha >= 4.:
            assert alpha*np.log(Q1) <= np.log(A*T)+(n-1)*lc-np.log(np.log(alpha))-(alpha-2)*A/4+1e-10
        root = brentq(lambda x: np.expm1(x)-alpha*x, 1e-4, 20)
        def lm_at(x):
            return alpha*np.log1p(-np.exp(-x))-np.log(x)
        assert alpha*np.log(Q1) <= np.log(A*T/2)+(n-1)*lc+lm_at(-np.log(d))+1e-10
        assert lm_at(-np.log(d)) <= lm_at(root)+1e-10


for seed in range(8):
    for n in (1, 3, 6):
        for T in (1., 4., 25.):
            check(seed, n, T)
print("U2-U8: 72 hidden-channel systems/deadlines, 360 power tests passed.")
