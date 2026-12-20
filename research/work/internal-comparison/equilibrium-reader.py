"""A 篇有限复核。numpy + scipy。时间和信息均用无量纲值及自然对数。
python -B -W error equilibrium-reader.py
"""
from itertools import combinations
from math import cos, exp, log, pi, sin
import numpy as np
from scipy.linalg import expm


def close(a, b):
    np.testing.assert_allclose(a, b, atol=3e-10, rtol=3e-9)


def generator(rates):
    return rates - np.diag(rates.sum(axis=1))


def snapshot():
    # A1、A2。先固定一条源历史，接着直接解六态链的两次首达。
    lam, gamma = 1.6, .75
    q = np.zeros((6, 6))
    for x in (0, 1):
        for j in range(3):
            q[3*x+j, 3*(1-x)+j] = lam
        i = 3*x
        q[i, i+x+1] = q[i+x+1, i] = gamma
    close(q, q.T)
    conditional = np.ones(3)/3
    for i, t in zip((0, 3, 0, 3), (.7, 1.9, .01, 2.)):
        conditional = conditional @ expm(t*generator(q[i:i+3, i:i+3]))
        close(conditional, np.ones(3)/3)
    Q = generator(q)
    def hit(free, end):
        return np.linalg.solve(-Q[np.ix_(free, free)], Q[np.ix_(free, end)])
    leaves, centers = [1, 2, 4, 5], [0, 3]
    move = hit(leaves, centers) @ hit(centers, leaves)
    change = move[0, 1]+move[0, 3]
    close(change, lam/(gamma+2*lam))
    close(change/(1-2*change), lam/gamma)
    print("A1-A2  leaf switch probability", change)


def forest():
    # 五条内部边和三条不同出口。枚举非退化子阵，独立对照调和方程。
    m = 4
    C = np.array([[1,-1,0,0], [1,0,-1,0], [0,1,-1,0], [0,0,1,-1],
                  [1,0,0,-1], [1,0,0,0], [0,1,0,0], [0,0,0,1]]).T
    rates = np.array([2., 3, 5, 7, 11, 13, 17, 19])
    powers = np.array([1, 0, 1, 1, 0, 0, 1, 0])
    L = (C*rates) @ C.T
    total = np.linalg.det(L)
    law = np.zeros(m+1)
    by_tree = np.zeros((m, 3))
    g = np.eye(8)[:, -3:]
    for subset in combinations(range(8), m):
        idx = list(subset)
        A = C[:, idx]
        det = round(np.linalg.det(A))
        if not det:
            continue
        prob = det**2 * np.prod(rates[idx])/total
        law[sum(powers[idx])] += prob
        by_tree += prob*np.linalg.solve(A.T, g[idx])
    close(by_tree, np.linalg.solve(L, (C*rates) @ g))
    W = np.linalg.inv(np.linalg.cholesky(L))
    r = np.linalg.eigvalsh(W @ ((C*(rates*powers)) @ C.T) @ W.T)
    independent = [1.]
    for p in r:
        independent = np.convolve(independent, [1-p, p])
    close(law, independent)
    print("A5  trees and Bernoulli count law", law.round(6))


def cylinder(t, n=3, w=5, R=2., kappa=3., eta=.15):
    # A6。显式构造两个源比特乘全部读者状态。单次物理跳动只改其中一个部分。
    N = (n+1)*w
    D = N+4*n*w
    weights = np.full(D, eta/(2*N))
    matrices = np.zeros((4*D, 4*D))
    rho = eta/(16*N*R**(n-1))
    gates = []
    for u in range(n*w):
        k, j = divmod(u, w)
        for bit, sign in enumerate((1, -1)):
            v = (k+1)*w + (j+sign) % w
            g = N+2*len(gates)
            weights[g:g+2] = rho*R**k
            gates.append((u, v, g, bit))
    weights[0] = 1-weights[1:].sum()
    source = np.zeros_like(matrices)
    for z in range(4):
        off = z*D
        for i in range(D):
            matrices[off+i, (z^2)*D+i] = 1
            source[off+i, (z^1)*D+i] = exp(t)
        for u, v, g, bit in gates:
            b = (z >> bit) & 1
            for point, gate in ((u, g+b), (v, g+1-b)):
                matrices[off+gate, off+point] = kappa
                matrices[off+point, off+gate] = kappa * weights[gate]/weights[point]
    Q, dQ = generator(matrices+source), generator(source)
    prob = np.tile(weights/4, 4)
    flow = prob[:, None]*Q
    close(flow, flow.T)
    assert max(-np.diag(Q)) <= 1 + exp(t) + kappa + 1e-9
    j = np.arange(4*D) % D
    H = (j >= n*w) & (j < N)
    E = ~H
    M = prob[E].sum()
    K = -Q[np.ix_(E, E)]
    exits = Q[np.ix_(E, H)]
    initial = prob[E]/M
    u = np.linalg.solve(K, np.ones(sum(E)))
    tau = initial @ u
    F = prob[E] @ exits.sum(axis=1)
    cost = tau*F/M
    close(F, 2*w*kappa*rho*R**(n-1))
    # A3 将正向占用时间法与可逆网络公式作对照。
    visits = np.linalg.solve(K.T, initial)
    close(visits, u*initial)
    hitting = np.linalg.solve(K, exits)
    P = initial @ hitting
    close(P, visits @ exits)
    close(P.sum(), 1)
    close(prob[E] @ exits/F, np.ones(4*w)/(4*w))
    deriv = initial @ np.linalg.solve(K, dQ[np.ix_(E, E)] @ hitting)
    info = sum(deriv**2/P)
    assert info <= .25 + log(cost)/8
    # A4 信息界还可按相对熵收紧，此处入口边都不随 t 直接改变。
    du = np.linalg.solve(K, dQ[np.ix_(E, E)] @ u)
    mass = initial*u*exits.sum(axis=1)
    boundary_info = mass @ ((du/u)**2)
    correction = mass @ np.log(u*F/M) + initial @ np.log(tau/u)
    assert info <= boundary_info+1e-9
    assert boundary_info <= .25+(log(cost)-correction)/8+1e-9
    # A6 独立地消去每个闸门，用普通顶点上的导纳矩阵求首报和物理等候。
    c = np.zeros((N, N))
    load = weights[:N].copy()
    for u0, v0, g, bit in gates:
        lam = 1 if bit else exp(t)
        c[u0, v0] = c[v0, u0] = kappa*weights[g]*lam/(kappa+2*lam)
        load[u0] += weights[g]
        load[v0] += weights[g]
    split = n*w
    L = -generator(c)[:split, :split]
    short = np.linalg.solve(L, c[:split, split:])
    short_p = (load[:split] @ short + load[split:]-weights[split:N])/M
    close(short_p, P.reshape(4, w).sum(axis=0))
    short_u = np.linalg.solve(L, load[:split])
    short_tau = (load[:split] @ short_u + weights[N:].sum()/kappa)/M
    close(short_tau, tau)
    # A8 当前例 H 内部还有两只钟在跳，求整个报告区的吸收半群。
    for delay in (.1, 2., 10.):
        survive = P @ expm(delay*Q[np.ix_(H, H)]) @ np.ones(sum(H))
        assert survive**2 <= tau*(1-M)/(2*exp(1)*M*delay)
    return short_p, cost, info, boundary_info


def coefficient(n, R, kappa):
    # A7。用吸收步数 J 的生成函数计算有限圆柱上的正弦得分。
    # 各层从 k 到 k+1 的生成函数递推，不模拟极长的物理等待。
    w = n if n % 2 else n+1
    xi = 2*pi/w
    def pgf(z):
        f = val = z
        for _ in range(1, n):
            f = z*R/(R+1-z*f)
            val *= f
        return val
    eta = n**-3
    N = (n+1)*w
    M = 1 - eta*w/(2*N)
    gates = eta*w/(4*N)*(1-R**(-n))/(1-1/R)
    weight = (1 - eta/2 - gates)/M
    slope = weight*kappa/(2*(kappa+2))*n*sin(xi)/xi*pgf(cos(xi))/cos(xi)
    variance = (1-weight*pgf(cos(2*xi)))/(2*xi**2)
    info_lower = slope**2/variance
    log_cost_upper = (n-1)*log(R)+log(2*w/M*(1+R*(kappa+2)/(R-1)))
    assert 0 < info_lower <= .25 + log_cost_upper/8
    return info_lower/log_cost_upper


if __name__ == "__main__":
    snapshot()
    forest()
    for t in (-.7, 0., .7):
        probs, B, I, I_edge = cylinder(t)
        print("A3-A6  t, first labels, B, I, I_edge", t, probs.round(5),
              round(B, 5), round(I, 6), round(I_edge, 6))
    report = [coefficient(n, 1.04, 1000.) for n in (1000, 10000, 100000)]
    assert report[-1] > .12
    print("A7  lower bounds for information / log B", report)
    # A8 由两态速率直接计算取等情况。
    s, leave_E = 2., .7
    leave_H = 1/(2*s)
    M = leave_H/(leave_E+leave_H)
    close(exp(-2*leave_H*s), (1-M)/(leave_E*2*exp(1)*M*s))
    print("A8  two-state equality", exp(-2*leave_H*s))
