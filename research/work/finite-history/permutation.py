"""E、F 有限复核。python -B -W error permutation.py"""
from itertools import combinations, permutations
from math import comb, exp, factorial, gcd, log, sinh, tanh

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import rel_entr, softmax, logsumexp


def close(x, y, tol=2e-11):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


def divergence(p, q=None):
    return rel_entr(p, np.full_like(p, 1/p.size) if q is None else q).sum()


def shortlist():
    # 独立枚举排列、名单和真值，不以排名平均替代每一侧的成功率。
    for m, k in [(4, 2), (5, 3), (6, 5), (6, 6)]:
        w = np.array([comb(j, k-1)/comb(m-1, k-1) for j in range(m)])
        lam = brentq(lambda t: softmax(t*w) @ w-.9, 0, 100)
        capacity = .9*lam - logsumexp(lam*w) + log(m)
        orders = np.array(list(permutations(range(m))))
        P = (m*softmax(lam*w)[orders]/factorial(m)).T
        close(P.sum(axis=1), 1)
        close(P.mean(axis=0), 1/factorial(m))
        for row in P:
            close(divergence(row), capacity)
        for names in combinations(range(m), k):
            winner = orders[:, names].argmax(axis=1)
            for a, true in enumerate(names):
                close(P[true, winner == a].sum(), .9)
        prior = np.arange(1, m+1, dtype=float)
        prior /= prior.sum()
        avg = prior @ P
        info = prior @ rel_entr(P, avg).sum(axis=1)
        close(info + divergence(avg), capacity)
        assert info <= capacity+1e-12
        print(f"E1 m={m} k={k} capacity={capacity:.8f} nats")
    # E3 用积分独立求参数。E4 验证同时对应两种名单的指数和。
    def Z(t, b=0, i=0):
        return quad(lambda u: u**i*exp(t*u+b*u*u), 0, 1)[0]

    t = brentq(lambda t: Z(t, i=1)/Z(t)-.9, 1, 20)
    a = t/2
    C = .9*t-log(Z(t))
    close(.8, 1/tanh(a)-1/a)
    close(C, .8*a-log(sinh(a)/a))
    close([a, C, C/log(2)], [4.99772057, 1.30263060, 1.87930], 2e-6)
    p2, p3 = [Z(2, 3, j)/Z(2, 3) for j in (1, 2)]
    dual = 2*p2+3*p3-log(Z(2, 3))
    for x, y in [(0, 0), (2, 2), (1, 3), (2, 3.5), (3, 1)]:
        assert x*p2+y*p3-log(Z(x, y)) < dual
    assert Z(t, i=384)/Z(t) < exp(t)/Z(t)/385
    print(f"E3 alpha={a:.9f}, C={C:.9f} nats, {C/log(2):.9f} bits")
    return a, C


def tvshift(p, b):
    return abs(p-np.roll(p, b)).sum()/2


def subcycles():
    rng = np.random.default_rng(911)
    examples = 0
    for n in range(2, 28):
        p = rng.dirichlet(np.ones(n))
        g = np.mean([tvshift(p, b) for b in range(n)])
        close(g, np.sort(p) @ ((2*np.arange(n)+1)/n-1))
        for h in range(1, n+1):
            d = gcd(n, h)
            actual = np.mean([tvshift(p, b*h) for b in range(n//d)])
            # 各子循环的 CDF 方差积分应恰好等于下降量。
            samples = n*p.reshape(-1, d)
            z = np.sort(n*p)
            cdf = (samples[:, :, None] <= z[None, None, :]).mean(axis=0)
            close(g-actual, cdf.var(axis=0)[:-1] @ np.diff(z))
            assert actual <= g+1e-13
            examples += 1
    # F3 人为选取带共同小因子的组合，验证花费、组收益与余项。
    primes = np.array([23, 29, 31, 37])
    lengths = np.array([6, 46, 58, 93, 74])
    D = lengths.sum()
    assert (primes**2 > D).all() and 6*23 < D
    dist = [rng.dirichlet(np.ones(n)) for n in lengths]
    weights = rng.dirichlet(np.ones(len(lengths)))
    gains = weights*np.array([np.mean([tvshift(p, b) for b in range(len(p))]) for p in dist])
    eta = .42
    H, taken = 6, 0.
    for i in np.argsort(-gains[1:]/np.log(primes)):
        H *= int(primes[i])
        taken += gains[i+1]
        if taken >= eta*gains[1:].sum():
            break
    assert log(H/6) <= eta*np.log(primes).sum()+log(D)
    B = 499
    scores = [sum(w*tvshift(p, b*H) for w, p in zip(weights, dist)) for b in range(1, B+1)]
    rem = sum(w*n for w,n in zip(weights, lengths) if H % n)/B
    assert np.mean(scores) <= (1-eta)*gains.sum()+rem <= (1-eta)*gains.sum()+D/B
    print(f"F2-F3 {examples} subgroup averages, H={H}, actual mean TV={np.mean(scores):.7f}")


def random_cycle(alpha):
    rng = np.random.default_rng(1912)
    n = 3001
    U = rng.uniform(-1, 1, n)
    W = np.exp(alpha*U)/(sinh(alpha)/alpha)
    p = W/W.sum()
    hit = np.array([p[p > np.roll(p, b)].sum() for b in range(1, n)])
    tv = np.array([tvshift(p, b) for b in range(1, n)])
    close(hit+hit[::-1], 1+tv)
    assert np.max(abs(hit-.9)) < n**(-.25)
    assert abs(divergence(p)-(.8*alpha-log(sinh(alpha)/alpha))) < n**(-.25)
    print(f"F4 {n-1} shifts, both sides range [{min(hit):.6f}, {max(hit):.6f}]")


def integer_example():
    lengths = [5, 7, 11]
    a = np.log(lengths)/log(385)
    T = np.zeros((23, 23))
    p = np.zeros(23)
    start = 0
    for r, w in zip(lengths, a):
        p[start] = w
        T[start:start+r, start:start+r] = np.roll(np.eye(r), 1, axis=1)
        start += r
    P = [p]
    for _ in range(384):
        P.append(P[-1] @ T)
    P = np.array(P)
    close(P[-1] @ T, p)
    assert np.unique(P, axis=0).shape[0] == 385
    both = (P > p)+.5*(P == p)
    hits = (both*P).sum(axis=1)
    close(hits, (1-both) @ p)
    close(hits, [1-log(gcd(385, b))/(2*log(385)) for b in range(385)])
    global_hit = P.max(axis=0).sum()/len(P)
    close(global_hit, a @ lengths/385)
    print(f"F5 b=35 {hits[35]:.8%}, 385 days {global_hit:.8%}")
    # F6 上界中的余项恒等式。只选每隔五天的一组日期。
    chosen = P[::5]
    m = len(chosen)
    chosen = chosen[:, chosen.sum(axis=0)>0]
    avg = chosen.mean(axis=0)
    f = np.sort(chosen/avg, axis=0)
    rank = (2*np.arange(m)+1)/m-1
    g = (rank @ f)/m
    D = rel_entr(f, np.ones_like(f)).mean(axis=0)
    avg_tv = np.mean([abs(chosen-p0).sum(axis=1).mean()/2 for p0 in chosen])
    close(g @ avg, avg_tv)
    info = rel_entr(chosen, avg).sum()/m
    t = 2.
    logZ = log(sinh(t)/t)
    residual = D-t*g+logZ
    close(info, t*avg_tv-logZ+residual @ avg)
    assert min(residual) > 0
    close(residual[avg == avg.max()], logZ)
    assert residual @ avg >= a[0]*logZ


def equality(alpha, C):
    v = 1/tanh(alpha)-1/alpha
    for q in (2, 3, 11, 31, 101):
        x, y = np.repeat(np.arange(q), q-1), np.tile(np.arange(1, q), q)
        p = softmax(alpha*(1-(2*x+1)/q))
        a = alpha/q
        va = 1/tanh(a)-1/a
        close(divergence(p), C-(a*va-log(sinh(a)/a)))
        assert divergence(p) < C
        idx = ((x+y)%q)*(q-1)+y-1
        assert np.array_equal(np.sort(idx), np.arange(q*(q-1)))
        r = p.copy()
        for _ in range(1, q):
            r = r[idx]
            tv = abs(r-p).sum()/2
            close(tv, v+(v-va)/(q-1))
            assert tv > v
            close(p[p>r].sum(), (1+tv)/2)
            close(r[r>p].sum(), (1+tv)/2)
        close(r[idx], p)
    print(f"threshold alpha={alpha:.7f} q={q} TV={tv:.9f}, C_used={divergence(p):.9f}")


if __name__ == "__main__":
    alpha, C = shortlist()
    subcycles()
    random_cycle(alpha)
    integer_example()
    for a in (.3, 1., alpha):
        equality(a, a/tanh(a)-1-log(sinh(a)/a))
