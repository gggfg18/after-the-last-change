"""G、H 的有限例子。运行 python -B -W error entropy-tests.py。"""
from math import asinh, ceil, cosh, exp, expm1, log, sinh, sqrt

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import expm
from scipy.special import entr, rel_entr


def kl(p, q):
    return float(rel_entr(p, q).sum())


def close(a, b, atol=2e-10):
    np.testing.assert_allclose(a, b, atol=atol, rtol=2e-9)


def generator(off):
    return off - np.diag(off.sum(axis=1))


def epr(p, Q):
    i, j = np.where(np.triu(Q, 1) > 0)
    x, y = p[i] * Q[i, j], p[j] * Q[j, i]
    return float((x - y) @ np.log(x / y))


def future():
    # 两个连通分量。用对称边通量给定速率，再核对最优混合权重。
    pi = np.array([.07, .21, .42, .18, .12])
    p0 = np.array([.63, .02, .05, .05, .25])
    C = np.zeros((5, 5))
    C[[0, 1, 0, 3], [1, 2, 2, 4]] = [.08, .12, .03, .17]
    Q = generator((C + C.T) / pi[:, None])
    close(pi @ Q, 0)
    for w in (.1, .4, .7, .9):
        rho = pi * np.repeat([w / .7, (1-w) / .3], [3, 2])
        close(rho @ Q, 0)
        close(kl(p0, rho) - kl(p0, pi), kl([.7, .3], [w, 1-w]))
    dates = [0, .03, .4, 1.2, 4, 40]
    ps = np.array([p0 @ expm(t * Q) for t in dates])
    for k, p in enumerate(ps):
        R = kl(p, pi)
        close(kl(p, ps[-1]), R)
        for t in dates[k+1:]:
            v = (t - dates[k]) / 2
            P = expm(v * Q)
            middle = p @ P
            # 独立积分，再以两端联合分布检验可逆链的路径熵产。
            cost = quad(lambda u: epr(p @ expm(u * Q), Q), 0, v)[0]
            close(cost, R - kl(middle, pi))
            close(cost, kl(p[:, None] * P, (middle[:, None] * P).T))
            future_p = middle @ P
            assert kl(p, future_p) <= cost + 1e-10 <= R + 2e-10
            assert abs(p - future_p).sum() / 4 <= sqrt(max(0, R) / 8) + 1e-8
    mixture = ps.mean(axis=0)
    info = np.mean([kl(p, mixture) for p in ps])
    close(info, np.mean([kl(p, pi) for p in ps]) - kl(mixture, pi))
    m = len(ps)
    err = 1 - ps.max(axis=0).sum() / m
    assert log(m) - entr([err, 1-err]).sum() - err*log(m-1) <= info <= kl(p0, pi)
    assert p0[0] >= .9 * .7 and ps[-1, 0] <= .101 * .7
    assert kl(p0[:3]/.7, pi[:3]/.7) >= .8*log(9) - 1e-12
    print(f"G2-G5  reversible tail {kl(p0, pi):.9f}, date information {info:.9f}")

    bit = np.array([[-.73, .73], [.73, -.73]])
    for u in (.01, 1, 6):
        P = expm(bit * u)
        close([.5, .5] @ P, [.5, .5])
        close(P[0, 1], -expm1(-1.46 * u) / 2)
        assert kl(P[0], [1, 0]) == np.inf
    cycle = generator(np.array([[0., 3, 1], [1, 0, 3], [3, 1, 0]]))
    p = np.full(3, 1/3)
    close(epr(p, cycle), 2 * log(3))
    for t in (.01, .4, 5):
        P = expm(t * cycle)
        close(kl(p, p @ P), 0)
        assert kl(P/3, P.T/3) < t * epr(p, cycle)
    print(f"G6-G7  stationary cycle, zero snapshot KL, path KL rate {epr(p, cycle):.9f}")


def rates_bound(t, p, q, i, j, f, g, a):
    # 边 i->j 正向率 f、逆向率 g。a 同乘两向。节点势用末坐标接地。
    n = len(p)
    B = (np.eye(n)[j] - np.eye(n)[i]).T
    x, y = p[i] * f, p[j] * g
    J, u = x-y, .5 * np.log1p((x-y)/y)
    dp, dq = B @ J, B @ (a * (q[i]*f - q[j]*g))
    dz = dp @ np.log(p/q) - dq @ (p/q)
    v = B.T @ np.log(p/q)

    def edge(z):
        return J*z - a*(x*np.expm1(z) + y*np.expm1(-z))

    close(dz, edge(v).sum())
    optimum = np.arcsinh(np.sinh(u)/a) - u
    close(J, a*(x*np.exp(optimum) - y*np.exp(-optimum)))
    best = edge(optimum)
    roots = (a-1)**2/a * (np.sqrt(x)-np.sqrt(y))**2
    budget = (a-1)**2/(4*a) * J * (2*u)
    assert np.all(np.diff([edge(v), best, roots, budget], axis=0) >= -2e-12), t
    # 用流的加权投影检验含环网络改进，另以最小二乘独立核对。
    w = 4*a*np.divide(J, 2*u, out=x.copy(), where=(u != 0))
    b = B @ ((1-a) * J)
    L = (B * w) @ B.T
    graph = b[:-1] @ np.linalg.solve(L[:-1, :-1], b[:-1])
    z = np.linalg.lstsq(B * np.sqrt(w), b, rcond=None)[0]
    close(graph, z @ z)
    assert dz <= graph + 1e-11 <= budget.sum() + 2e-11, t
    return np.r_[dp, dq, dz, best.sum(), roots.sum(), graph, budget.sum()]


def varying():
    i = np.array([0, 1, 2, 3, 0, 1])
    j = np.array([1, 2, 3, 0, 2, 3])
    phase = np.arange(len(i))
    p0 = np.array([.5, .24, .09, .17])

    def rhs(t, y):
        f = np.exp(.6*np.sin(1.7*t + phase))
        g = np.exp(.4*np.cos(2.9*t - phase))
        a = np.exp(.2 + .8*np.sin(3*t + .7*phase))
        return rates_bound(t, y[:4], y[4:8], i, j, f, g, a)

    sol = solve_ivp(rhs, (0, 2), np.r_[p0, p0, np.zeros(5)],
                    method="DOP853", rtol=1e-10, atol=2e-13)
    assert sol.success
    for row in sol.y.T:
        D, exact, roots, graph, bound = row[8:]
        close(D, kl(row[:4], row[4:8]))
        assert D <= min(exact, graph) + 1e-10 and max(roots, graph) <= bound + 1e-10
    assert graph < bound - .001
    print(f"H  time-varying KL {D:.9f}, edge {exact:.9f}, roots {roots:.9f}, "
          f"graph {graph:.9f}, entropy {bound:.9f}")
    p, o = np.full(3, 1/3), np.ones(3)
    vals = rates_bound(0, p, p, np.arange(3), np.array([1, 2, 0]), 3*o, o, 2*o)
    close(vals[-2], 0)
    assert vals[-1] > .1
    close(rates_bound(0, p, p, np.arange(3), np.array([1, 2, 0]), o, o, 2*o), 0)


def two_state(a):
    T, eps = 6/a, 1e-4

    def rhs(t, y):
        r = eps*exp(a*(t-T))
        f = .5 - (r-eps*exp(-a*T))/a - r
        p, q, _ = y
        assert 0 < f < 1
        return f-p, a*(f-q), (p-f)*log(p*(1-f)/((1-p)*f))

    sol = solve_ivp(rhs, (0, T), [.5, .5, 0], method="DOP853", rtol=1e-12,
                    atol=1e-16, max_step=T/100)
    assert sol.success
    p, q, cost = sol.y[:, -1]
    close(p-q, (a-1)*eps*(-expm1(-2*a*T))/(2*a), 1e-12)
    ratio = kl([p, 1-p], [q, 1-q]) / cost
    sharp = (a-1)**2/(4*a)
    assert abs(ratio/sharp + expm1(-2*a*T)) < 3e-6 and ratio <= sharp
    print(f"H  two states a={a:g}, KL/cost {ratio:.9f}, sharp {sharp:.9f}")


def reflection(a, h, T, K, direct=False):
    # 耦合同一批正、逆跳尝试。若 N<K 就没有反射，差值至多 N。
    # 用 1_{N>=K} <= exp(N-K) 控制漂移与矩母函数的有限边界误差。
    f, g = exp(h/2), exp(-h/2)
    lam, mean = (f+g)*T, (f-g)*T
    z = asinh(sinh(h/2)/a) - h/2
    delta = exp(max(-500., log(lam)+1 + lam*expm1(1)-K))
    mgf = a*T*(f*expm1(z) + g*expm1(-z))
    upper = np.logaddexp(mgf, a*lam*expm1(1+abs(z))-K)
    lower = (z*mean - abs(z)*delta - upper)/(h*(mean+delta) + log(2*K+1))
    sharp = (a-1)**2/(4*a)
    assert 0 < lower <= sharp
    if direct:
        # 小链直接算两个转移矩阵，检查变分下界和完整 KL。
        grid = np.arange(-K, K+1)
        Q = generator(np.diag(np.full(2*K, f), 1) + np.diag(np.full(2*K, g), -1))
        p, q = expm(T*Q)[K], expm(a*T*Q)[K]
        cost = h*(p @ grid) + entr(p).sum()
        pi = np.exp(h*grid)
        pi /= pi.sum()
        close(cost, -log(pi[K]) - kl(p, pi))
        variational = z*(p @ grid) - log(q @ np.exp(z*grid))
        assert lower*cost <= variational <= kl(p, q) <= sharp*cost
        print(f"H  reflected a={a:g}, finite bound {lower:.9f}, KL/cost {kl(p,q)/cost:.9f}")
    else:
        # 另核 H4 采用的线性试探斜率，本程序主值用最优斜率。
        b = (1-a)*h/(2*a)
        ub = np.logaddexp(a*T*(f*expm1(b) + g*expm1(-b)),
                          a*lam*expm1(1+abs(b))-K)
        trial = (b*mean - abs(b)*delta - ub)/(h*(mean+delta) + log(2*K+1))
        assert sharp*.9999 < trial <= lower + 1e-12
        assert lower/sharp > .9999
        print(f"H  reflected a={a:g}, K={K}, finite bound/sharp {lower/sharp:.9f}")


def two_readers():
    # 无墙时两位置之差由四个独立泊松计数组成，平局也计错。
    from scipy.stats import skellam
    h = 1.
    for d in (.8, .4, .2):
        T = 500/d**2
        K = ceil(6*T)
        f, g, a = exp(h/2), exp(-h/2), exp(d/4)
        plus, minus = T*(a*f + g/a), T*(a*g + f/a)
        err = skellam.cdf(0, plus, minus)
        cheb = (plus + minus)/(plus - minus)**2
        wall = 2*exp(max(-500., a*T*(f+g)*expm1(1) - K))
        assert 0 < err < cheb < .05 and cheb + wall < .1
        # 平衡归一化常数用有限几何级数，提取最大项以免溢出。
        cost = 2*(h*K + log(-expm1(-h*(2*K+1))) - log(-expm1(-h)))
        assert cost >= .8*log(9)/sinh(d/4)**2
        assert 6000 <= cost*d*d < 6002
        print(f"H5  d={d:g}, error upper {cheb+wall:.6f}, cost*d^2 {cost*d*d:.6f}")


if __name__ == "__main__":
    future()
    varying()
    for scale in (.5, 2.):
        two_state(scale)
        reflection(scale, .5, 6, 80, True)
        reflection(scale, .01, 1e11, ceil(8*max(1., scale)*2*cosh(.005)*1e11))
    two_readers()
