"""附录 C，有限链和有限前缀复核。运行 python -B -W error cooling.py。"""
from math import exp, log
import numpy as np
from scipy.linalg import expm, expm_frechet
from scipy.special import entr, rel_entr


def chain(rate, gaps, theta):
    up = rate*np.exp(-gaps/theta)
    Q = np.diag(rate, 1)+np.diag(up, -1)
    Q -= np.diag(Q.sum(axis=1))
    return Q


def close(x, y, tol=2e-10):
    np.testing.assert_allclose(x, y, atol=tol, rtol=1e-9)


def conditioned():
    # 确定四组旧日、中点和后段日期，用前向、后向递推求全程条件分布。
    m, a, n = 4, 1.4, 37
    dates = [0, 1, 2, 3, 4, 6, 8, 12, 16, 24]
    s = [2**j for j in range(m)]
    masks, transition, marked = [], [], []
    rates = np.ones(n-1)
    gaps = np.linspace(.37, .09, n-1)
    read = 1+np.arange(n)
    temp = lambda t: 2/(1+t)**.6
    for t in dates:
        accepted = (read >= t/a) & (read <= t*a)
        if t not in s and t not in [3*u for u in s]:
            accepted[:] = True
        masks.append(accepted)
    for left, right in zip(dates, dates[1:]):
        h = right-left
        Q = chain(rates, gaps, temp(left))
        # 给下坡跳动附一个标记，矩阵指数的一阶导数给出按终点分组的放热。
        P, M = expm_frechet(h*Q, h*np.diag(rates*gaps, 1))
        close(P.sum(axis=1), 1)
        transition.append(P)
        marked.append(M)
    f = [np.eye(n)[0]]
    for j, P in enumerate(transition):
        f.append((f[-1] @ P)*masks[j+1])
    b = [None]*len(dates)
    b[-1] = np.ones(n)
    for j in reversed(range(len(transition))):
        b[j] = transition[j] @ (masks[j+1]*b[j+1])
    p = f[-1].sum()
    assert 0 < p < 1
    mu = [x*y/p for x, y in zip(f, b)]
    close([row.sum() for row in mu], 1)
    cost = [f[j] @ M @ (masks[j+1]*b[j+1])/p for j, M in enumerate(marked)]
    H = [entr(x).sum() for x in mu]
    first, second, forward, reverse, scaled = np.zeros(5)
    for t in s:
        i, j, k = [dates.index(u) for u in (t, 2*t, 3*t)]
        A = np.linalg.multi_dot([np.eye(n)] + transition[i:j])
        B = np.linalg.multi_dot([np.eye(n)] + transition[j:k])
        q = B @ masks[i]
        old = (f[i][:, None]*transition[i]) * (masks[i+1]*b[i+1])[None, :]/p
        if j > i+1:
            # 只有一个中间查询，保留其筛选。分母仍为无筛选的参考路径。
            old = ((f[i][:, None]*transition[i]*masks[i+1]) @ transition[i+1])
            old *= (masks[j]*b[j])[None, :]/p
        close(old.sum(axis=1), mu[i])
        close(old.sum(axis=0), mu[j])
        use = mu[j] > 0
        first -= mu[j][use] @ np.log1p(-q[use])
        second -= mu[j][use] @ np.log(q[use])
        forward += rel_entr(old, mu[i][:, None]*A).sum()
        reverse += rel_entr(old.T, mu[j][:, None]*B).sum()
        scaled += sum(cost[i:j])/temp(3*t)
    lower = -m*log(1-p**(1/m))
    assert first <= -log(p)+1e-10 and forward <= -log(p)+1e-10
    assert lower <= second+1e-10 <= reverse+2e-10
    assert reverse <= -log(p)+H[dates.index(16)]-H[1]+scaled+1e-10
    print(f"C2  p={p:.7f} lower={lower:.6f} conditional={second:.6f} "
          f"reverse endpoints={reverse:.6f} scaled heat={scaled:.6f}")


def ladder():
    blocks = np.arange(3, 9)
    counts = np.ceil(np.log(blocks+2)**2).astype(int)
    k = np.repeat(blocks, counts)
    rate = np.repeat(counts/2.**blocks, counts)
    assert max(rate[:-1]/rate[1:]) <= 2 and max(np.diff(rate)) <= 0
    gaps = np.log(k+2)/np.sqrt(2.**(k-1))
    R = np.r_[0, np.cumsum(1/rate)]
    starts = np.r_[0, np.cumsum(counts)]
    close(R[starts], 2.**np.arange(3, 10)-8)
    n = len(R)
    p = np.eye(n)[0]
    U, V = np.zeros(n-1), np.zeros(n-1)
    early = np.zeros(n-1)
    for left, right in zip([0, 4, 8, 16, 32, 64, 128], [4, 8, 16, 32, 64, 128, 256]):
        theta = 1/np.sqrt(max(1, left))
        Q = chain(rate, gaps, theta)
        close((Q@R)[:-1], np.r_[1, 1-np.exp(-gaps[:-1]/theta)])
        squares = Q@(R*R)-2*R*(Q@R)
        assert np.all(squares[:-1] <= 2/rate+1e-10)
        # 提取各状态总驻留时间，再计算实际跨边次数，保留最末端的反射边界。
        T = np.zeros((n+1, n+1))
        T[:n, :n], T[n, :n] = Q, p
        residence = expm(T*(right-left))[n, :n]
        close(residence.sum(), right-left)
        U += residence[:-1]*rate
        back = residence[1:]*np.diag(Q, -1)
        V += back
        early += back*(right <= 2.**(k-1))
        p = p @ expm((right-left)*Q)
        close(U-V, np.cumsum(p[::-1])[-2::-1])
    close((U-V) @ gaps, p @ np.r_[0, np.cumsum(gaps)])
    assert np.all((V-early)[:-1] <= 2*U[1:]/(k[:-1]+2)+1e-12)
    print(f"C3-C4  levels={n} net={(U-V)@gaps:.6f} absolute={(U+V)@gaps:.6f} "
          f"mean backwards={V.sum():.6f}")

    # 固定温度，把首个逆跳和抵达末级都视为吸收，独立解首达概率。
    Q = chain(rate, gaps, .22)
    killed = np.triu(Q[:-1, :-1])
    reach = np.linalg.solve(-killed, Q[:-1, -1])[0]
    product = np.prod(1/(1+rate[:-1]*np.exp(-gaps[:-1]/.22)/rate[1:]))
    close(reach, product, 1e-16)
    print(f"C5  no reverse before last level, finite chain {reach:.10g}")
    # C5 下坡率不必单调，前缀乘积中速率比仅剩两个端点。
    mixed = rate.copy()
    mixed[1::2] *= .003
    scaled = gaps[:-1]/np.linspace(.22, .05, n-2)
    weights = mixed[:-1]/mixed[1:]*np.exp(-scaled)
    for j in range(1, len(mixed)):
        edge = log(mixed[0]/mixed[j])
        close(np.log(weights[:j]).sum(), edge-scaled[:j].sum())
        assert scaled[:j].sum()+1e-10 >= j*log(j/weights[:j].sum())+edge


def series():
    k = np.arange(8, 100001, dtype=float)
    for r in (2., 2.5, 4.):
        out = []
        for power in (1, 2):
            d = power-r
            partial = np.sum(np.log(k)**d/k)
            def integral(x):
                return log(log(x)) if d == -1 else log(x)**(d+1)/(d+1)
            assert integral(100001)-integral(8) < partial < integral(100000)-integral(7)
            out.append(float(partial))
        print(f"C6  r={r:g}, partial sums {out[0]:.7f}, {out[1]:.7f}")


if __name__ == "__main__":
    conditioned()
    ladder()
    series()
