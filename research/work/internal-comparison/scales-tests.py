"""平衡星形链。python -B -W error scales-tests.py"""
from math import ceil, exp, expm1, fsum, log, pi

import numpy as np
from scipy.linalg import expm
from scipy.stats import binom


def star(start, end):
    # 保留到 end，把剩余概率合成第 end+1 对叶，中心质量仍为 1/2。
    C = .5/(pi*pi/6-start)   # start=0 或 1
    b = [C/(k+1)**2 for k in range(start, end+1)]
    tail = .5-fsum(b)
    assert C/(end+2) < tail < C/(end+1)
    B = np.repeat(b+[tail], 2)
    rates = np.repeat(2.**(-np.arange(start, end+2)), 2)
    n = 1+len(B)
    Q = np.zeros((n, n))
    Q[0, 1:] = B*rates
    Q[1:, 0] = rates
    Q -= np.diag(Q.sum(axis=1))
    rho = np.r_[.5, B/2]
    flux = rho[:, None]*Q
    assert np.max(abs(flux-flux.T)) < 1e-15 and abs(rho.sum()-1) < 1e-15
    read = np.vstack(([.5, .5], np.tile(np.eye(2), (len(b)+1, 1))))

    def joint(t):
        P = expm(t*Q)
        assert P.min() >= 0 and np.max(abs(P.sum(axis=1)-1)) < 2e-12
        assert np.max(abs(rho @ P-rho)) < 2e-12
        # 独立抽取两次读头随机数，包括两端都在中心的情形。
        pair = read.T @ (rho[:, None]*P) @ read
        corr = (B @ np.exp(-rates*t))/2
        target = (1+corr*np.array([[1., -1.], [-1., 1.]]))/4
        assert np.max(abs(pair-target)) < 2e-12
        return pair, P
    return C, tail, joint


def series(C, start, j, end):
    # 用 1/2 减去已衰减部分，避免慢模态剩余质量被误当作零。
    loss = fsum(C/(k+1)**2 * -expm1(-2.**(j-k)) for k in range(start, end+1))
    return .5-loss


def optimal(p, q):
    # 同号次数 K。大间隔下误判率固定为 0.1，按似然比从 K 最大处给足拒绝概率。
    def power(n):
        k = int(binom.isf(.1, n, q))
        r = (.1-binom.sf(k, n, q))/binom.pmf(k, n, q)
        assert -1e-7 <= r <= 1+1e-7
        return binom.sf(k, n, p)+r*binom.pmf(k, n, p), k, r

    gap = p-q
    lo, hi = 0, ceil(2*log(10)/gap**2)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if power(mid)[0] >= .9:
            hi = mid
        else:
            lo = mid
    hit, k, r = power(hi)
    assert power(hi-1)[0] < .9 <= hit
    assert .8*log(9)*3/16 <= hi*gap**2 <= 2*log(10)+gap**2
    return hi, k, r, hit


def verify(start, end=22):
    C, tail, joint = star(start, end)
    rng = np.random.default_rng(2410 + start)
    for j in (start, 4, 10):
        A, P = joint(2**j)
        B, P2 = joint(2**(j+1))
        assert np.max(abs(P @ P-P2)) < 2e-12
        p, q = A.trace(), B.trace()
        assert p-q >= C/(j+1)**2*(exp(-1)-exp(-2))/2
        refs = []
        for s, same in ((j, p), (j+1, q)):
            # 合并尾项低估相关，直接舍弃尾项衰减则高估相关。
            coarse = series(C, start, s, end)
            ref = series(C, start, s, end+60)
            refs.append((1+ref)/2)
            slack = tail*(-expm1(-2.**(s-end-1)))
            assert abs(2*same-1-(coarse-slack)) < 3e-12
            assert coarse-slack <= ref <= coarse
            assert C/(end+61)*2.**(s-end-61) < 1e-21
        n, k, r, hit = optimal(p, q)
        ref_n = optimal(*refs)[0]
        # 直接对四种联合结果作多项抽样，检验二项最优规则。
        errors = []
        for pair, prob in ((A, hit), (B, .1)):
            counts = rng.multinomial(n, pair.ravel()/pair.sum(), size=60000)
            same = counts[:, 0]+counts[:, 3]
            vote = (same > k) | ((same == k) & (rng.random(len(same)) < r))
            assert abs(vote.mean()-prob) < .007
            errors.append(vote.mean())
        print(f"start={start} j={j} gap={p-q:.8f} N={n} ref_N~{ref_n} N*gap^2={n*(p-q)**2:.6f} "
              f"sample errors={1-errors[0]:.4f},{errors[1]:.4f} max tail slack={slack:.3g}")
        # I2-I4。另测每档内部的非整数时刻及固定差一单位的任务。
        a = 2**j
        t = 1.5*a
        base = joint(t)[0]
        for h in (1, t/3, t):
            other = joint(t+h)[0]
            diff = base-other
            gap = diff.trace()
            assert np.linalg.eigvalsh(diff).min() > -2e-12
            kl = np.sum(base*np.log(base/other))
            assert kl <= gap**2/other.min()+3e-12
            scaled = gap*t/h
            assert scaled >= .5*C/(j+1)**2*exp(-2)*(1-exp(-1))
            assert scaled <= 4*(joint(a/2)[0].trace()-p)
            assert scaled <= (1+h/t)**(-1-t/h) <= exp(-1)


if __name__ == "__main__":
    for start_index in (0, 1):
        verify(start_index)
