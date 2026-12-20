"""F1–F5 的有限数值交叉检验。python -B -W error cosmic-source.py

G=h=1，b=1/2。累计平方差是几何积分，不能直接当成互信息。
"""
from math import asinh, ceil, exp, expm1, log, log1p, pi, sqrt

import numpy as np
from scipy.integrate import quad, solve_ivp


def integ(f, end):
    return quad(f, 0, end, epsabs=2e-12, epsrel=2e-11)[0]


def power(gamma):
    # F1、F2、F3。先从尺度因子比积分，另核对视界半径差公式。
    b = 0.5
    H = lambda t: 1+b*(1+t)**(-gamma)
    g = lambda t: b*gamma*(1+t)**(-gamma-1)
    print(f"gamma={gamma:g}  t  H  R_event  area  density  E_ball  int(H-h)^2")
    old = 0.
    for t in [0, 9, 99, 999, 999999]:
        def kernel(u):
            j = log1p(u/(1+t)) if gamma == 1 else 2*u/(sqrt(1+t+u)+sqrt(1+t))
            return exp(-u-b*j)
        R = integ(kernel, np.inf)
        gap = integ(lambda u: kernel(u)*(H(t+u)-1), np.inf)
        np.testing.assert_allclose(1-R, gap, atol=1e-12)
        assert 1/H(t) <= R <= 1 and R > old
        old = R
        assert (1-exp(-1.5))*(H(t+1)-1)/1.5 <= gap <= H(t)-1
        rho = 3*H(t)**2/(8*pi)
        E = 4*pi*R**3*rho/3
        assert E <= 1.5**2/2
        # s=ln(1+t)，截断在 t 的 g 产生 H(u)-H(t)。
        def through(f):
            return integ(lambda s: f(expm1(s))*exp(s), log1p(t))
        total = through(lambda u: (H(u)-1)**2)
        exact = b*b*(t/(1+t) if gamma == 1 else log1p(t))
        np.testing.assert_allclose(total, exact, atol=1e-12)
        left = through(lambda u: (H(u)-H(t))**2)
        right = through(lambda u: 2*u*g(u)*(H(u)-H(t)))
        np.testing.assert_allclose(left, right, atol=1e-12)
        assert left <= through(lambda u: sqrt(u)*g(u))**2 + 1e-12
        print(f"{t:7d} {H(t):.7f} {R:.8f} {4*pi*R*R:.8f} {rho:.8f} {E:.8f} {total:.8f}")
    np.testing.assert_allclose(integ(g, np.inf)/(4*pi), b/(4*pi), atol=1e-12)
    # 消去 t，直接以固定势 V(phi) 积分标量方程，用复步长求势导数。
    k, a = sqrt(b*gamma/(4*pi)), (1-gamma)/2
    def potential(phi):
        z = np.exp(phi/k) if a == 0 else (1+a*phi/k)**(1/a)
        return (3*(1+b*z**(-gamma))**2-b*gamma*z**(-gamma-1))/(8*pi)
    def rhs(t, state):
        phi, v = state
        hubble = sqrt(8*pi*(v*v/2+potential(phi))/3)
        return v, -3*hubble*v-potential(phi+1e-20j).imag/1e-20
    sol = solve_ivp(rhs, (0, 99), [0., k], rtol=1e-11, atol=1e-13)
    assert sol.success
    phi, v = sol.y
    np.testing.assert_allclose(v, k*(1+sol.t)**(-1+a), rtol=1e-9)
    np.testing.assert_allclose(8*pi*(v*v/2+potential(phi))/3, H(sol.t)**2, rtol=1e-10)


def analytic():
    # F4 取 f(x)=k*x 的解析势，检验修正能量 F 及一次积分。
    k, start, eps = 0.4, 0.25, 0.03
    def rhs(t, state):
        x, v, _ = state
        hx = 1+2*pi*k*x*x
        potential = 3*hx**2/(8*pi)-0.5*(k*x)**2
        H = sqrt((potential+0.5*v*v)*(8*pi/3))
        return v, -3*H*v-k*x*(3*hx-k), H-1
    sol = solve_ivp(rhs, (0, 20), [start, -k*start, 0], rtol=1e-11, atol=1e-14)
    assert sol.success
    x, v, area = sol.y
    np.testing.assert_allclose(x, start*np.exp(-k*sol.t), atol=1e-12)
    H = 1+2*pi*k*x*x
    grad = k*x*(3*H-k)
    F = 3*(H**2-1)/(8*pi)+eps*grad*v
    assert F.min() > 0 and np.all(np.diff(F) < 0)
    np.testing.assert_allclose(area, pi*start**2*(1-np.exp(-2*k*sol.t)), atol=1e-12)
    print(f"F4  int(H-h) to t=20: {area[-1]:.9f}")


def mesh(a, b, order):
    # 每段长度不超过一，使用 Gauss-Legendre 节点。
    u, w = np.polynomial.legendre.leggauss(order)
    edges = np.linspace(a, b, ceil(b-a)+1)
    half = (edges[1]-a)/2
    return (edges[:-1, None]+half*(1+u)).ravel(), np.tile(half*w, len(edges)-1)


def valley(p, n, order):
    # F5 在区间 n*pi±pi/2 用偏移 y=delta*sinh(z)。
    # 极窄谷中 n*pi+y 会舍入成 n*pi，所以直接用 sin(y)。
    center = n*pi
    delta = exp(-(p-1)*center/2)
    upper = asinh(pi/(2*delta))
    z, weight = mesh(-upper, upper, order)
    y = delta*np.sinh(z)
    dy = weight*delta*np.cosh(z)
    frozen = dy @ (1/(np.sin(y)**2 + delta**2))
    np.testing.assert_allclose(frozen, pi/(delta*sqrt(1+delta**2)), rtol=1e-8)
    # 原始 H-h 的尾积分。尾部截到 48，省略量 <= 8*pi*exp(-v-48)/v²。
    s, weights = mesh(0., 48., order)
    v = center+y
    def f(offset):
        return np.exp(-center-offset)*np.sin(offset)**2+np.exp(-p*(center+offset))
    offsets = y[:, None]+s
    gap = 4*pi*((f(offsets)/(center+offsets)**2) @ weights)
    dt = dy/(v*v*f(y))
    return np.array([dt @ gap, dt @ (gap*gap)])


def threshold():
    for p in [1., 2., 3., 3.5, 5.]:
        ns = np.array([4, 8, 12, 16])
        coarse = np.array([valley(p, n, 10) for n in ns])
        fine = np.array([valley(p, n, 16) for n in ns])
        np.testing.assert_allclose(coarse, fine, rtol=1e-7)
        v = pi*ns[:, None]
        r = np.array([1., 2.])
        adjusted = fine*v**(2*r+2)
        observed = np.log(adjusted[-1]/adjusted[-2])/((ns[-1]-ns[-2])*pi)
        np.testing.assert_allclose(observed, (p-1)/2-(r-1), atol=0.004)
        print(f"F5 p={p:g}  int(H-h)^2 by valley n=4,8,12,16: {fine[:,1]}")
        print(f"   log slopes after removing powers (r=1,2): {observed}")
    # p=3 临界再验首项常数。v_n=n*pi，缩放 H-h 后的尾积分
    # 趋于 4*pi*int_0^inf exp(-s)sin(s)^2 ds=8*pi/5。
    # 谷芯 y=exp(-v_n)u，权重趋于 1/(1+u²)，积分为 pi。
    # 因 |sin y|>=2|y|/pi，总体被常数乘 1/(1+u²) 控制。
    expected = (8*pi/5)**2*pi
    ratios = [valley(3., n, 16)[1]*(n*pi)**6/expected for n in [8, 16, 32, 48]]
    assert np.all(np.diff(ratios) > 0)
    assert abs(ratios[-1]-1) < 0.04
    print(f"F5 critical p=3 normalized by (64*pi^3/25)/(n*pi)^6: {np.array(ratios)}")


if __name__ == "__main__":
    power(1.)
    power(0.5)
    analytic()
    threshold()
