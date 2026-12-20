"""L 篇的有限数值核对，不能代替解析界。"""
from math import exp, expm1, log, log1p, sqrt

import numpy as np
from scipy.integrate import quad


def kernel_check():
    # 在 [0,r] 上交换两次积分，避免显式计算比值 Q。
    grid, wt = np.polynomial.legendre.leggauss(72)
    peak = 0.0
    for gamma in (0.2, 0.5, 0.8):
        for z in (1.0, 3.0, 100.0):
            for r in (1e-5, 1e-3, 0.1, 1.0, 5.0, 23.0):
                def decay(x):
                    a = 1.0 - gamma
                    return np.exp(-x - 0.5 * z**a * np.expm1(a*np.log1p(x/z))/a)

                def hdiff(x):
                    return 0.5 * z**(-gamma) * np.expm1(-gamma*np.log1p(x/z))

                v = r * (grid+1) / 2
                weights = wt * decay(v)
                denom = r * weights.sum() / 2
                deriv = 2 * weights.dot(hdiff(v)) / weights.sum() - hdiff(r)
                dp = deriv * decay(r) / denom**2
                ratio = abs(dp) * z**(1+gamma) * exp(r/2)
                peak = max(peak, ratio)
                if r < 1e-4:
                    # P = r^-2 - H^2/12 - H'/6 + O(r).
                    h = 1 + 0.5 * z**(-gamma)
                    hp = -0.5 * gamma * z**(-gamma-1)
                    hpp = -(gamma+1)*hp/z
                    assert abs(dp + (h*hp+hpp)/6)*z**(gamma+1) < 1e-5
    assert 0 < peak < 2
    return peak


def integrals():
    # 变量 v=z exp(x)，使用日期差的稳定表达式。
    peak, critical = 0.0, 0.0
    for budget in (1e-12, 0.1, 1, 1000):
        ell = lambda v: log(2+v/budget)
        for z in (max(1, budget), 3e5):
            alpha = 0.1
            assert ell(z+alpha*ell(z)) / ell(z) < 1.2
            for gap in (1e-5, 0.2, 1.0, 5.0, 20.0):
                dz = z*expm1(gap)
                for gamma in (0.15, 0.375, 0.5):
                    def integrand(x):
                        v = z*exp(x)
                        return v**(1-2*gamma)*expm1(-gamma*log1p(dz/v))**2/ell(v)
                    val = quad(integrand, 0, gap+12, epsabs=1e-16)[0]
                    if gamma == 0.5:
                        length = quad(lambda x: 1/ell(z*exp(x)), 0, gap)[0]
                        critical = max(critical, val/length)
                    else:
                        length = quad(lambda x: (z*exp(x))**(0.5-gamma)
                                      / sqrt(ell(z*exp(x))), 0, gap)[0]
                        peak = max(peak, sqrt(val)/length)
    assert 0 < critical < 2 and 0 < peak < 2
    return peak, critical


def bands():
    # 按 L5 的显式上界核对收费与跨带累积，固定 h=1。
    a = 16
    peak = 0.0
    for budget in (1e-9, 1e-2, 1, 1e6):
        m = max(1, budget)
        j0 = int(np.ceil(20*log(2+m/budget)))
        indices = np.arange(j0, 901, dtype=float)
        x = m * np.exp2(indices)
        w = a*np.log(2+x/budget)
        assert np.all(w < x/4)
        ratio = np.sum(x/w**3 * np.exp(-w/4)) / budget
        peak = max(peak, ratio)
        assert np.sum(1/indices) >= log(901/j0)
        assert np.all(w <= 2*a*indices)
    assert 0 < peak < 1
    return peak


if __name__ == "__main__":
    print("L2 kernel derivative maximum", kernel_check())
    print("L4 power and critical ratios", *integrals())
    print("L5 geometric price ratio", bands())
