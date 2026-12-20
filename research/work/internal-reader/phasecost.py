"""独立检查 phasecost.md 的相位判别、均能优化与参照归还。

运行 python -B -W error work/internal-reader/phasecost.py
需要 NumPy 和 SciPy。浮点检查不替代正文证明，不作区间算术认证。
"""
from math import cos, exp, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from scipy.special import ai_zeros, airy


RNG = np.random.default_rng(261216)
AIRY_ZERO = -ai_zeros(1)[0][0]
K = AIRY_ZERO**3 / 27


def complex_normal(*shape):
    return RNG.standard_normal(shape) + 1j * RNG.standard_normal(shape)


def coherence(x):
    return float(x[1:] @ x[:-1])


def eta(v):
    v = min(abs(float(v)), 1.0)
    return v * v / (1 + sqrt(1 - v * v))


def check_phases():
    """按总能量去相位后直接算矩阵迹范数，含简并和不等间距。"""
    for j in range(70):
        d = int(RNG.integers(2, 13))
        levels = np.arange(d) if j % 2 else RNG.integers(0, 3 * d, d) / 3
        a = complex_normal(d, d)
        sigma = a @ a.conj().T
        sigma /= np.trace(sigma)
        phi, chi = RNG.uniform(-pi, pi, 2)
        h = np.r_[levels, levels + 1]
        mask = np.isclose(h[:, None], h[None, :], atol=1e-10, rtol=0)

        def state(t):
            signal = np.array([1, np.exp(1j * t)]) / sqrt(2)
            return np.kron(np.outer(signal, signal.conj()), sigma)

        diff = mask * (state(phi) - state(chi))
        visibility = np.abs(np.linalg.eigvalsh(diff)).sum() / 2
        s = abs(np.sin((phi - chi) / 2))
        x = np.sqrt(np.bincount(np.floor(levels).astype(int),
                               weights=np.diag(sigma).real))
        assert visibility <= s * coherence(x) + 1e-12
        if j % 2:
            assert abs(visibility - s * np.abs(np.diag(sigma, 1)).sum()) < 1e-12
        phase = np.exp(-1j * h * RNG.random())
        assert np.max(np.abs(diff * phase[:, None] * phase.conj() - diff)) < 1e-12
    print("A1-A2: 70 aligned or irregular spectra, phase invariance and bounds passed.")


def finite_optimum(m, d):
    """三对角矩阵的最大特征向量，返回可行向量与额外半格上界。"""
    n = np.arange(d, dtype=float)
    off = np.full(d - 1, 0.5)

    def top(lam, correct=False):
        diagonal = -lam * n
        if correct:
            diagonal[-1] += 0.5
        eigen, vec = eigh_tridiagonal(diagonal, off, select="i",
                                      select_range=(d - 1, d - 1))
        return float(eigen[0]), np.abs(vec[:, 0])

    if m == 0:
        return np.eye(1, d)[0], 0.0
    if m >= (d - 1) / 2:
        lam = 0.0
    else:
        def excess(y):
            x = top(exp(y))[1]
            return n @ (x * x) - m

        lam = exp(brentq(excess, -32.0, 18.0, xtol=2e-14))
    largest, x = top(lam)
    x /= np.linalg.norm(x)
    mean = float(n @ (x * x))
    assert mean <= m + 2e-8 * (1 + m)
    assert abs(coherence(x) - lam * mean - largest) < 1e-11
    # 以轻微混入第零级修正数值解中可能的均能正偏差。
    if mean > m:
        w = m / mean
        x *= sqrt(w)
        x[0] = sqrt(x[0] ** 2 + (1 - w))
    upper = lam * m + max(top(lam, correct=True)[0], 1 - lam * d)
    return x, upper


def check_airy():
    """半轴极小函数的范数、均值、梯度平方积分。"""
    b = 2 * AIRY_ZERO / 3
    norm = sqrt(b) / abs(airy(-AIRY_ZERO)[1])

    def f(t, derivative=0):
        return norm * b**derivative * airy(b * t - AIRY_ZERO)[derivative]

    for fun, expected in [(lambda t: f(t)**2, 1),
                          (lambda t: t * f(t)**2, 1),
                          (lambda t: f(t, 1)**2, 4 * K)]:
        actual = quad(fun, 0, 40, epsabs=1e-11, epsrel=1e-11)[0]
        assert abs(actual - expected) < 1e-10
    print(f"A3: a={AIRY_ZERO:.10f}, K={K:.10f}, Airy integrals passed.")


def check_energy():
    for d in [2, 3, 9, 25]:
        x, _ = finite_optimum(d, d)
        assert abs(coherence(x) - cos(pi / (d + 1))) < 1e-13
    for m in [1e-5, 1e-4, 0.001, 0.01, 0.1, 0.5]:
        x, hi = finite_optimum(m, 40)
        c = coherence(x)
        assert c <= hi + 2e-13 and hi - c < 1e-10
        assert c / sqrt(m) <= 1 - m / 2 + m / (4 * (1 - m)) + 1e-12
        if m < 0.01:
            assert abs((1 - c / sqrt(m)) / m - 0.25) < 0.01
    print("A2-A3: finite sine solution and low-energy coefficient passed.")


def verify_return_bound(x, out0, out1):
    """out[i] 为输入能级 i 的完整输出，轴顺序是信号、参照、记忆。"""
    assert abs(np.vdot(out0, out1)) < 1e-11
    v = float(np.vdot(out0, out1[:, :, ::-1]).real)
    zsum = 0.0
    losses = []
    d = len(x)
    xx = (np.r_[x, 0.0], np.r_[0.0, x])
    total = np.arange(2)[:, None] + np.arange(d)[None, :]
    for i, state in enumerate([out0, out1]):
        bins = np.bincount(total.ravel(), (np.abs(state)**2).sum(axis=2).ravel())
        assert np.max(np.abs(bins - xx[i] ** 2)) < 1e-11
        projected = np.einsum("r,srp->sp", x, state)
        residual = state - projected[:, None, :] * x[None, :, None]
        loss = float(np.vdot(residual, residual).real)
        losses.append(loss)
        z = float(np.sum(np.abs(projected[1 - i])**2) / np.sum(np.abs(projected)**2))
        zsum += z
        y = np.hypot(sqrt(1 - z) * xx[i], sqrt(z) * xx[1 - i])
        distance = np.sum((xx[i] - y)**2)
        assert loss + 1e-11 >= (1 + sqrt(max(0, 1 - loss))) * distance / 2
    eps = sum(losses) / 2
    assert zsum + 2 * eps >= eta(v) - 1e-11
    assert eps + 1e-11 >= (1 - coherence(x)) * max(0, eta(v) - 2 * eps)**2 / 16
    return v, eps


def check_random_isometries():
    for _ in range(60):
        d = int(RNG.integers(2, 12))
        x = RNG.random(d)
        x /= np.linalg.norm(x)
        out = np.zeros((2, 2, d, 2), dtype=complex)
        for n in range(d + 1):
            labels = [i for i in (0, 1) if 0 <= n - i < d]
            size = len(labels)
            q = np.linalg.qr(complex_normal(2 * size, size))[0]
            for k, i in enumerate(labels):
                for j, signal in enumerate(labels):
                    out[i, signal, n - signal, :] = x[n - i] * q[2*j:2*j+2, k]
        verify_return_bound(x, *out)
    print("A4: 60 block-conserving random isometries passed.")


def matched_reader(x, target):
    """A13 的实际输出，逐能块构造，直接计算损失。"""
    z = eta(target) / 2
    d = len(x)
    outputs = np.zeros((2, 2, d, 2))
    for i in range(2):
        base = np.pad(x, (i, 1 - i))
        other = np.pad(x, (1 - i, i))
        length = np.hypot(sqrt(1 - z) * base, sqrt(z) * other)
        factor = np.divide(base, length, out=np.zeros_like(base), where=length > 0)
        for signal in (0, 1):
            amp = sqrt(1 - z) * base if i == signal else sqrt(z) * other
            outputs[i, signal, :, i] = (factor * amp)[signal:signal+d]
    v, eps = verify_return_bound(x, *outputs)
    if target == 1:
        marginal = (outputs**2).sum(axis=(0, 1, 3)) / 2
        assert np.max(np.abs(marginal - x**2)) < 5e-13
        assert abs(v - coherence(x)) < 1e-11
    return v, eps


def check_large_budgets():
    print("A5-A6: m, C, dual gap, (m+1)^2 P_err, m^2 eps(v=0.8), m^2 eps(v=1)")
    for m in [1, 4, 16, 64, 256, 512]:
        x, upper = finite_optimum(m, 14 * (m + 1))
        c = coherence(x)
        assert -1e-11 <= upper - c <= 1e-10
        assert 1 - c >= 2 * K / ((m + 1)**2 + 2 * K) - 1e-11
        assert 1 - c <= 2 * K / m**2 + 1e-11
        err_scaled = (m + 1)**2 * (1 - c) / 2
        v_mid, e_mid = matched_reader(x, 0.8)
        _, e_max = matched_reader(x, 1.0)
        if c >= 0.8:
            control = brentq(lambda u: matched_reader(x, u)[0] - 0.8, 0, 1)
            v_exact, e_exact = matched_reader(x, control)
            assert abs(v_exact - 0.8) < 1e-10
        print(f"{m:4d} {c:.10f} {upper-c:.1e} {err_scaled:.9f} "
              f"{m*m*e_mid:.9f} {m*m*e_max:.9f}")
    assert abs(err_scaled - K) < 1e-5
    assert abs(v_mid - 0.8) < 1e-4
    assert abs(m*m*e_mid / (0.16 * K) - 1) < 0.02
    assert abs(m*m*e_max / K - 1) < 0.02
    assert abs(m*m*e_exact / (0.16 * K) - 1) < 0.02
    print(f"Targets: K={K:.9f}, 0.16 K={0.16*K:.9f}, K={K:.9f}")
    print(f"A14: m={m}, exact V={v_exact:.10f}, m^2 eps={m*m*e_exact:.9f}")


if __name__ == "__main__":
    check_phases()
    check_airy()
    check_energy()
    check_random_isometries()
    check_large_budgets()
