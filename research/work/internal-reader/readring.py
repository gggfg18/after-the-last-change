"""数值检查 readring.md。运行 python -B -W error work/internal-reader/readring.py。

需 NumPy、SciPy。I19 用整数不等式认证，其他数值用浮点数交叉核对。
一般情形的精确公式及极限由文中的证明保证。
"""
from math import exp, log, sqrt

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.special import ai_zeros, airy, digamma, polygamma


K = (-ai_zeros(1)[0][0])**3 / 27
RNG = np.random.default_rng(61713)


def q_ring(d, x):
    averages = np.convolve(x, np.ones(d) / d)
    return float(averages @ averages)


def autocorrelation(x, lag):
    return float(x[:-lag] @ x[lag:]) if lag < len(x) else 0.0


def check_block_measurement(d, x):
    """按所有输入、所有答案直接累积总能量分块的 Born 概率。"""
    assert d % 2 == 0
    n = d // 2
    prob = np.zeros((d, d))
    for b in range(len(x) + d - 1):
        k = np.arange(max(0, b - len(x) + 1), min(b + 1, d))
        w = np.exp((-2j * np.pi / d) * np.outer(k, np.arange(d))) / sqrt(d)
        assert np.max(np.abs(w @ w.conj().T - np.eye(len(k)))) < 2e-12
        psi = x[b - k, None] * w
        prob += np.abs(w.conj().T @ psi) ** 2
    assert np.max(np.abs(prob.sum(axis=0) - 1)) < 1e-12
    exact = q_ring(d, x)
    by_lags = 1 / d + sum(2 * (d - j) * autocorrelation(x, j) / d**2
                          for j in range(1, d))
    assert abs(exact - by_lags) < 2e-12
    assert np.max(np.abs(np.diag(prob) - exact)) < 2e-12
    only_slot = q_ring(n, x[::2]) + q_ring(n, x[1::2])
    assert np.max(np.abs(np.diag(prob) + np.diag(np.roll(prob, n, axis=0))
                         - only_slot)) < 2e-12
    y = np.linalg.norm(x.reshape(-1, 2), axis=1)
    assert q_ring(n, y) >= only_slot - 1e-13
    if np.all(x[1::2] == 0):
        assert abs(only_slot - 2 * exact) < 2e-12


def check_blindness_and_readout():
    for d in [2, 4, 6, 10]:
        # 多份共同位移后，总能量相同的谱分量仍只有共同相位。
        for copies in (1, 2, 3):
            multiplicity = np.ones(1)
            for _ in range(copies):
                multiplicity = np.convolve(multiplicity, np.ones(d))
            idx = np.repeat(np.arange(len(multiplicity)), multiplicity.astype(int))
            j = np.arange(d)[:, None]
            phases = np.exp((-2j * np.pi / d) * j * idx)
            for b in range(len(multiplicity)):
                block = phases[:, idx == b]
                assert np.max(np.abs(block - block[:, :1])) < 1e-13
        for _ in range(8):
            x = RNG.uniform(0, 1, 20)
            check_block_measurement(d, x / np.linalg.norm(x))
            x[1::2] = 0
            check_block_measurement(d, x / np.linalg.norm(x))
    print("I1-I3: common shifts, 64 Fourier block measurements and slot tests passed.")


def optimize(d, m, length):
    """有限可行解与 (I18) 的无限梯子上界。"""
    index = np.arange(length)
    distance = np.abs(index[:, None] - index[None, :])
    mat = np.maximum(d - distance, 0) / d**2
    overlap = np.maximum(d - (length - index), 0)
    correction = overlap * (overlap + 1) / (2 * d**2)

    def top(lam, extended=False):
        block = mat + np.diag(-lam * index + (correction if extended else 0))
        vals, vec = eigh(block, subset_by_index=[length - 1, length - 1])
        return float(vals[0]), np.abs(vec[:, 0])

    def mismatch(u):
        x = top(exp(u))[1]
        return float(index @ x**2) - m

    lam = exp(brentq(mismatch, -28, 16, xtol=1e-13))
    val, x = top(lam)
    x /= np.linalg.norm(x)
    actual = float(index @ x**2)
    if actual > m:
        ratio = m / actual
        x *= sqrt(ratio)
        x[0] = sqrt(x[0]**2 + 1 - ratio)
    p = q_ring(d, x)
    assert abs(val + lam * m - p) < 1e-10
    upper = lam * m + max(top(lam, extended=True)[0], 1 - lam * length)
    assert p <= upper + 1e-11
    assert upper <= p + 1e-7
    assert 1 - p >= K * (d**2-1) / (3*((m+d-1)**2 + 2*K*(d-1)**2)) - 1e-10
    assert 1 - upper <= K * (d**2-1) / (3*m**2) + 1e-10
    return p, upper


def check_finite():
    print("I3/I6/I17-I18: d, m, full, slot, largest absolute dual gap")
    for d, m in [(4, 0.1), (6, 2.0), (8, 1.0), (8, 6.0), (16, 3.0)]:
        p, u = optimize(d, m, 96)
        s, w = optimize(d // 2, m / 2, 96)
        assert u < s and w < 2 * p
        print(f"{d:2d} {m:4.1f} {p:.9f} {s:.9f} {max(abs(p-u), abs(s-w)):.2e}")


def check_large():
    """用同一近最优艾里参照，同时猜全串和合并后的切换格。"""
    a = -ai_zeros(1)[0][0]
    print("I4: d, m/d, full error / leading term, slot error / leading term")
    for d in [4, 12, 48]:
        for ratio in [4, 16, 64]:
            m = d * ratio
            t = np.arange(1, 9*m + 1) / m
            x = np.maximum(0, airy(2 * a * t / 3 - a)[0])
            x /= np.linalg.norm(x)
            assert float((t*m-1) @ x**2) <= m
            full = q_ring(d, x)
            slot = q_ring(d//2, x[::2]) + q_ring(d//2, x[1::2])
            full_ratio = (1-full)*3*m*m / (K*(d*d-1))
            slot_ratio = (1-slot)*3*m*m / (K*(d*d-4))
            assert full <= slot + 1e-12
            assert min(full_ratio, slot_ratio) >= m*m / ((m+d-1)**2 + 2*K*(d-1)**2)
            if ratio == 64:
                assert max(abs(full_ratio-1), abs(slot_ratio-1)) < 0.01
            print(f"{d:2d} {ratio:2d} {full_ratio:.8f} {slot_ratio:.8f}")


def check_small():
    """用调和和式直接算 1/j 参照的增益，允许 d 大于机器可显式存储的长度。"""
    print("I5: log2(d), m, gain / leading term, upper bound / leading term")
    for power in (24, 128, 512):
        d = 2.0**power
        for m in (1e-8, 1.0, d**0.4):
            ell = log(d / (1 + m))
            a, b = max(1.0, float(np.ceil(m))), np.floor(d / sqrt(ell))
            count = b - a + 1
            harmonic = digamma(b+1) - digamma(a)
            scale = sqrt(m / harmonic)
            q = scale**2 * (polygamma(1, a) - polygamma(1, b + 1))
            assert 0 < q < 1
            # sum_{a<=i,j<=b} |i-j|/(ij) = 2[(a+b)H - 2(b-a+1)].
            gain = (-q + 2 * sqrt(1-q) * scale * (harmonic - count/d)
                    + scale**2 * (harmonic**2 - 2*((b+a)*harmonic-2*count)/d))
            lower = -q + (1-b/d) * (2*sqrt(1-q)*scale*harmonic + m*harmonic)
            rest = sqrt(a-1) + sqrt(m * (digamma(d)-digamma(a))) + sqrt(m)
            upper = 2*rest + rest**2
            leading = 2*sqrt(m*ell) + m*ell
            assert lower <= gain <= upper
            if power == 512:
                assert abs(gain / leading - 1) < 0.04
            print(f"{power:3d} {m:.2e} {gain/leading:.7f} {upper/leading:.7f}")


def check_continuum():
    """直接用分段常数函数计算三角核积分，核对 (I14) 两方向。"""
    for d in (2, 3, 6, 10):
        for _ in range(10):
            refinement = 5
            fine = d * refinement
            x = RNG.random(4 * d)
            x /= np.linalg.norm(x)
            w = np.repeat(x, refinement) / sqrt(refinement)
            coarse_value = q_ring(d, x) - (1-autocorrelation(x, d))/(3*d*d)
            fine_value = q_ring(fine, w) - (1-autocorrelation(w, fine))/(3*fine*fine)
            assert abs(coarse_value - fine_value) < 1e-12
            w = RNG.random(len(w))
            w /= np.linalg.norm(w)
            mass = np.linalg.norm(w.reshape(-1, refinement), axis=1)
            fine_value = q_ring(fine, w) - (1-autocorrelation(w, fine))/(3*fine*fine)
            assert fine_value <= q_ring(d, mass) + 1e-12
    print("I6: 40 exact step-function identities and coarsening inequalities passed.")


def certify_continuum_threshold():
    """(I19) 的整数证书。浮点计算只负责提出候选，判定仅用 Python 整数。"""
    from itertools import accumulate
    from scipy.sparse.linalg import LinearOperator, eigsh

    d = 16384
    length = 7*d
    c_num, c_den = 151566, 10**6
    lo, hi, unit = 97485, 97489, 10**5
    idx = np.arange(length, dtype=np.float64)
    overlap = np.maximum(d - length + idx, 0)
    diagonal = overlap*(overlap+1)/(2*d*d) - (c_num/c_den)*idx/d

    def action(x):
        w = np.cumsum(np.pad(x, (d, d-1)))
        sums = np.r_[0.0, np.cumsum(w[d:] - w[:-d])]
        return (sums[d:] - sums[:-d])/(d*d) + diagonal*x

    operator = LinearOperator((length, length), matvec=action, dtype=float)
    _, guess = eigsh(operator, k=1, which="LA", v0=np.ones(length), tol=1e-12)
    v = [int(round(float(abs(y))*10**18)) for y in guess[:, 0]]
    assert min(v) > 0
    # 自此仅用精确整数。两次滑动求和得 d^2 B v。
    prefix = list(accumulate([0]*d + v + [0]*(d-1)))
    second = list(accumulate((prefix[k+d]-prefix[k] for k in range(len(prefix)-d)),
                             initial=0))
    mult = [second[i+d]-second[i] for i in range(length)]
    norm = sum(y*y for y in v)
    moment = sum((2*i+1)*y*y for i, y in enumerate(v))
    overlap_d = sum(y*w for y, w in zip(v, v[d:]))
    value = sum(y*w for y, w in zip(v, mult))
    # 上端。阶梯函数均值和分数准确落在目标两侧。
    assert moment*unit < 2*d*norm*hi
    assert 10*(3*value - norm + overlap_d) > 27*d*d*norm
    # 下端。校正矩阵每行严格不等式和截断尾界。
    for i, (y, w) in enumerate(zip(v, mult)):
        r = max(0, d-length+i)
        corrected = w + r*(r+1)//2*y
        lhs = c_den*unit*corrected + c_num*d*(d*lo-unit*i)*y
        assert 10*lhs < 9*c_den*unit*d*d*y
    assert 10*(c_den*unit*d+c_num*(lo*d-unit*length)) < 9*c_den*unit*d
    print("I19: integer certificate passed; 0.97485 < inverse F(0.90) < 0.97489.")


if __name__ == "__main__":
    check_blindness_and_readout()
    check_finite()
    check_large()
    check_small()
    check_continuum()
    certify_continuum_threshold()
