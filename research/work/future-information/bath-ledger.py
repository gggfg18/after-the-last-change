"""附录 D 的有限交叉检验。运行 python -B -W error bath-ledger.py。"""
from itertools import product
from math import exp, log, sqrt

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import expm
from scipy.special import entr, logsumexp, rel_entr


def affinity():
    # D3 离散核逐条路径求和，含不相同的初态。
    rng = np.random.default_rng(679)
    ks = rng.uniform(0.25, 1, (2, 5, 3, 3))
    ks /= ks.sum(-1, keepdims=True)
    priors = np.array([[1, 0, 0], [0.4, 0.3, 0.3]])
    exact = 0
    for path in product(range(3), repeat=6):
        pair = priors[:, path[0]].copy()
        for n, (x, y) in enumerate(zip(path, path[1:])):
            pair *= ks[:, n, x, y]
        exact += sqrt(pair.prod())
    transfer = np.sqrt(priors.prod(0))
    for step in np.sqrt(ks.prod(0)):
        transfer = transfer @ step
    np.testing.assert_allclose(transfer.sum(), exact, rtol=1e-13)
    assert exact <= exp(-ks.min() * np.square(ks[0, 1:] - ks[1, 1:]).sum()/8)
    # D4 每天两半的跳率不同。日末转移完全相同，跳跃记录可区分。
    def gen(lam):
        return np.array([[-lam, lam], [lam, -lam]])
    vec = np.array([0.5, 0.5])
    log_aff = 0
    for n in range(1, 100):
        z = 0.5/sqrt(1+n)
        day = np.eye(2)
        for lam in [1+z, 1-z]:
            day = day @ expm(gen(lam)/2)
            h = np.array([[-(lam+1)/2, sqrt(lam)], [sqrt(lam), -(lam+1)/2]])
            vec = vec @ expm(h/2)
            log_aff -= (sqrt(lam)-1)**2/4
        np.testing.assert_allclose(day[0, 1], (1-exp(-2))/2, atol=2e-15)
    np.testing.assert_allclose(log(vec.sum()), log_aff, atol=2e-13)
    print(f"D3-D4  finite affinity {exact:.7f}, path vs constant {vec.sum():.7f}")


def monotone():
    # D5 两种单调降温。逐日算从暗出发日末亮的概率，检验首次命中尾。
    for g in (1, 2):
        survival = 1.0
        for n in range(1, 513):
            def mass(t):
                return log((n+1)/(n+t)) if g == 1 else 1/(n+t)-1/(n+1)
            p = quad(lambda t: exp(t-1-mass(t))/(n+t)**g, 0, 1)[0]
            assert exp(-2)*mass(0) <= p <= mass(0)
            survival *= 1-p
        integral = log(513) if g == 1 else 1-1/513
        assert exp(-integral) <= survival <= exp(-exp(-2)*integral)
        print(f"D5  gamma={g}, no sampled light through day 512: {survival:.7f}")


def pulse():
    # D6 终点后的日程不参与计算。每段独立积分，核对逐日精确核。
    times = [0, 4, 16, 64, 256, 320]
    beta = np.array([1.2, 1.4, 1.8, 2.2, 2.6])
    b = np.exp(-beta)
    day_beta = np.concatenate([v+np.arange(d) for v, d in zip(beta, np.diff(times))])
    a = np.exp(-day_beta)*(1-exp(-1))
    # 一日末态激发概率。上跃源项 l*exp(-s) 乘 s 至日末的衰减。
    up = np.array([quad(lambda s: l*exp(-s)*exp(s-1-l*(exp(-s)-exp(-1))), 0, 1)[0]
                   for l in np.exp(-day_beta)])
    stay = up + np.exp(-1-a)
    assert np.all((exp(-2)*a <= up) & (up <= a))
    assert np.all(np.abs(stay-exp(-1)) <= a+1e-15)
    x = [0.0]
    for p, q in zip(up, stay):
        x.append((1-x[-1])*p+x[-1]*q)
    x = np.asarray(x)
    ledger = np.zeros(5)
    for B, lo, hi in zip(beta, times, times[1:]):
        def rhs(t, y):
            v = y[0]
            u = (1-v)*exp(-B-t)
            return u-v, u, v, (B+t)*u, (B+t)*v
        sol = solve_ivp(rhs, (0, hi-lo), ledger, t_eval=np.arange(hi-lo+1),
                        rtol=1e-11, atol=1e-14, max_step=0.2)
        assert sol.success
        p, qa, qr, sa, sr = sol.y
        np.testing.assert_allclose(p, x[lo:hi+1], atol=1e-11)
        np.testing.assert_allclose(qa-qr, p, atol=1e-12)
        sigma = entr(p)+entr(1-p)+sr-sa
        assert min(np.diff(sigma)) >= -2e-12
        ledger = sol.y[:, -1]
    assert a.sum()/2 <= ledger[1] <= a.sum() <= b.sum()
    assert ledger[3]+ledger[4] <= (2*beta+3) @ b
    print(f"D6  heat exchanged {ledger[1]+ledger[2]:.7f}, entropy production {sigma[-1]:.7f}")
    # 所有候选用同一相对窗长 257。首次亮包括起始日、窗内、未命中。
    m, horizon = 3, 257
    dates = np.arange(times[m]//2, times[m])
    c = exp(-b.sum()-1)/2
    laws, success = [], []
    for j in dates:
        rows = slice(j, j+horizon)
        dark = (1-x[j])*np.cumprod(np.r_[1., 1-up[rows]])
        first = np.r_[x[j], dark[:-1]*up[rows], dark[-1]]
        np.testing.assert_allclose(first.sum(), 1, atol=1e-14)
        assert np.all(first[1:-1] >= c*a[rows])
        laws.append(first)
        success.append(first[np.array(times[m:-1])+1-j].sum())
    laws = np.array(laws)
    information = rel_entr(laws, laws.mean(0)).sum()/len(dates)
    assert min(success) >= c*(1-exp(-1))*b[m:].sum()
    assert information >= np.mean(success)*log(len(dates))-log(2)
    assert 0 < information <= log(len(dates))
    print(f"D6  first-light MI {information:.7f} nat, guaranteed-target hits {np.mean(success):.7f}")
    # 不构造双指数日历，计算 ln(A_m ln N_m)，截断尾小于几何尾。
    for f in [1, 2]:
        scores = []
        for k in [1, 4, 8, 16]:
            L = logsumexp(-1.-np.arange(k+1, k+31)**2)
            score = L + f*(k+1)**2
            assert abs(score - ((f-1)*(k+1)**2-1)) <= 2*exp(-2*k-3)+1e-12
            scores.append(round(float(score), 4))
        print(f"D6  log tail scores, exponent {f}: {scores}")


def tape():
    # D7 逐个列出五对比特，对各单元的均匀边缘与整带的散度分别核算。
    u = np.array(list(product((0, 1), repeat=5)))
    bits = np.array([1, 0, 1, 1, 0])
    pairs = np.stack([u, u ^ bits], axis=-1)
    assert np.all(pairs.mean(0) == 0.5)
    assert np.all(np.bitwise_xor.reduce(pairs, -1) == bits)
    states = pairs.reshape(len(u), -1) @ (2**np.arange(10))
    kl = rel_entr(np.bincount(states, minlength=1024)/len(u), 1/1024).sum()
    np.testing.assert_allclose(kl, 5*log(2))
    print(f"D7  zero marginal KL, joint KL {kl:.7f} nat")


if __name__ == "__main__":
    affinity()
    monotone()
    pulse()
    tape()
