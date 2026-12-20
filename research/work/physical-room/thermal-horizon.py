"""无墙静态区的数值核对。只用 Python 标准库，不写文件、不联网。"""

from math import cos, exp, expm1, floor, fsum, isclose, log, log1p, pi, sin, sqrt, tanh

BETA = 2 * pi


def log_partition(s):
    """返回 log Z 的正项部分和、截断尾上界。未包含浮点舍入误差。"""
    nmax = max(1, int(55 / s))
    value = fsum(-n * n * log1p(-exp(-s * n)) for n in range(1, nmax + 1))
    # 对 n >= m，-ln(1-q^n) <= q^n/(1-q^m)。再精确求和 n^2 q^n。
    m = nmax + 1
    q = exp(-s)
    a = -expm1(-s)
    tail = exp(-s * m) / (-expm1(-s * m)) * (
        m * m / a + 2 * m * q / a**2 + q * (1 + q) / a**3
    )
    return value, tail


def bounds(u, energy):
    ell = log1p(2 / expm1(u))
    assert isclose(ell, -log(tanh(u / 2)), rel_tol=1e-10)
    aa, bb = BETA * energy / 2, 2 * pi**4 / (45 * ell**3)
    a = 1 if aa <= 3 * bb else (3 * bb / aa) ** 0.25
    simple = aa * a + bb / a**3
    expected = aa + bb if a == 1 else 4 * (aa / 3) ** 0.75 * bb**0.25
    assert isclose(simple, expected, rel_tol=1e-12)
    part, tail = log_partition(a * ell)
    tested = aa * a + 2 * (part + tail)
    assert tested <= simple * (1 + 1e-11)
    return a, tested, simple


def spectrum(u):
    # 数值例用六个宽度 1/4 的方窗的卷积，向两边各移 1 后相加。
    # 有限阶光滑，实空间支撑 1/4 <= |x| <= 7/4，足以检查本文所列积分。
    # 正文的全阶快降证明用光滑紧支撑函数，不能靠此例代替。
    return (sin(u / 8) / (u / 8) if u else 1.0) ** 6 * cos(u)


def pulse(k, bins):
    # 按周期等距中点求积。每周期一列应严格归一。积分只保留载频两侧 16π。
    tau = 4.0
    q = 2 * pi / tau
    dk = q / bins
    width = sqrt(k)
    assert width < 32 * q < k
    norm2 = q * fsum(spectrum(j * q) ** 2 for j in range(-100, 101))
    norm = sqrt(norm2)
    alias_error = band_error = energy = distance = positive = 0.0
    orth = [0.0] * 5
    for i in range(bins):
        u0 = q * ((i + 0.5) / bins - 0.5)
        us = [u0 + q * j for j in range(-32, 33)]
        vals = [spectrum(u) / norm for u in us]
        alias_error = max(alias_error, abs(q * fsum(v * v for v in vals) - 1))
        period = q * fsum(v * v for u, v in zip(us, vals) if abs(u) <= width)
        band_error = max(band_error, abs(period - 1))
        assert period > 0
        for u, v in zip(us, vals):
            nu = k + u
            b = v / sqrt(period) if abs(u) <= width else 0.0
            alpha = k * (v - spectrum(nu + k) / norm) / sqrt(nu)
            energy += dk * nu * alpha**2
            positive += dk * nu * alpha**2 / tanh(BETA * nu / 2)
            distance += dk * (alpha - sqrt(k) * b) ** 2 / tanh(BETA * nu / 2)
            for j in range(len(orth)):
                orth[j] += dk * b * b * cos(tau * u * j)
    assert alias_error < 1e-8
    assert abs(orth[0] - 1) < 1e-10 and max(map(abs, orth[1:])) < 1e-10
    assert abs(energy / k**2 - 1) < 1e-7
    # 假阳性用并集界。用 log M 的上端点，避免实际构造巨大指数。
    m = floor(k - k**0.75)
    lam = BETA * (k - width)
    log_m_upper = lam * m - k
    n = exp(-lam) / (-expm1(-lam))
    miss = (k * (1 + 2 * n) + n * (1 + n)) / (k + n - m) ** 2
    assert isclose(log_m_upper - lam * m, -k, abs_tol=1e-8)
    # 第五步以 E=1 测试。对图范数余项求和 sum_{m>=2} m (2e)^m/m!。
    # 使用求积得到的 A_k，因而这仍是数值核对，并非严格积分包围。
    eps = (1 - k**-0.5) / sqrt(2 * positive)
    graph_rest = sqrt(positive) * 2 * eps * expm1(2 * eps)
    graph_bound = eps * sqrt(2 * positive) + graph_rest
    assert graph_bound <= 1
    weak_rate = 2 * eps**2 * log_m_upper / BETA
    return band_error, distance, miss, log_m_upper / (BETA * energy), graph_bound, weak_rate


def gravity(mu):
    """mu = 2G E/(c^4 R0)，在大根所在单调区间二分。"""
    left, right = 1 / sqrt(3), 1.0
    assert 0 < mu < 2 / (3 * sqrt(3))
    for _ in range(80):
        x = (left + right) / 2
        if x * (1 - x * x) > mu:
            left = x
        else:
            right = x
    assert isclose(1 - x * x, mu / x, rel_tol=1e-9)
    return x


def main():
    print("B2-B3: U, E, a, partition upper at a, simple upper")
    for u in (0.35, 1, 3, 5):
        for e in (0, 10, 10000):
            print(f"{u:4} {e:5} " + " ".join(f"{v:12.6g}" for v in bounds(u, e)))
    print("B5: k, max band loss, thermal distance^2 (quadrature), ideal miss bound, logM/(beta W),")
    print("    weak pulse E=1: auxiliary graph bound, leading 2 eps^2 logM / beta")
    for k in (64, 256, 1024, 2048):
        result = pulse(k, 256)
        coarse = pulse(k, 128)
        assert max(abs(x - y) for x, y in zip(result, coarse)) < 0.003
        print(k, *(f"{v:.7g}" for v in result))
    print("B7: mu, horizon radius ratio, area / weak-gravity expression")
    for mu in (1e-5, 0.01, 0.1, 0.3, 0.3848):
        x = gravity(mu)
        print(f"{mu:8.5g} {x:.9f} {1/x:.9f}")
    print("OK")


if __name__ == "__main__":
    main()
