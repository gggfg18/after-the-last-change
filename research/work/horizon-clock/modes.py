"""膨胀中的独立二态模。python -B -W error modes.py"""
from math import exp, expm1, gamma, log

import numpy as np
from scipy.integrate import quad, quad_vec, solve_ivp
from scipy.special import expit, zeta


lam, q, d = 1.3, .55, .30
r = q+d
crit = 1+3*d
m = np.arange(3)
powers = (m+3)*d
C = np.array([quad(lambda u: u**int(i+2)*expit(-u), 0, np.inf,
                   epsabs=1e-12, epsrel=1e-12)[0] for i in m])
np.testing.assert_allclose(C, [gamma(i+3)*(1-2.**(-i-2))*zeta(i+3)
                               for i in m], rtol=2e-13)


def hazard(u, v, ell):
    """从 x=exp(u) 到 x=exp(v) 的累计刷新强度。"""
    b = 1-ell
    return lam*((v-u) if b == 0 else exp(b*u)*expm1(b*(v-u))/b)


def ode(X, ell, J):
    levels = np.arange(1, J+1)
    weights = levels[None, :]**(m[:, None]+2)

    def rhs(u, state):
        # 直接按层求单模概率，另积分吸热、放热、能级下降带走的能量。
        p = state[:J]
        f = expit(-levels*exp(-d*u))
        k = lam*exp((1-ell)*u)
        gain, loss = k*f*(1-p), k*(1-f)*p
        w = exp(-r*u)*weights[1]
        return np.r_[gain-loss, w@gain, w@loss, r*(w@p)]

    sol = solve_ivp(rhs, (0, log(X)), np.zeros(J+3), method="DOP853",
                    rtol=4e-12, atol=1e-16)
    assert sol.success
    p = sol.y[:J, -1]
    heat_in, heat_out, red = sol.y[J:, -1]
    assert np.all((0 <= p) & (p <= .5))
    mu = weights @ p
    np.testing.assert_allclose(heat_in-heat_out-red, X**(-r)*mu[1], rtol=1e-9)
    return p, mu, heat_in


def quadrature(X, ell, J=None):
    # 一次性计算三个谱矩。在快刷新区改用“到终点剩余的累计刷新强度”积分。
    L = log(X)

    def spectrum(u):
        size = exp(d*u)
        js = np.arange(1, (J or int(55*size))+1, dtype=float)
        f = expit(-js/size)
        w = js*js*f
        return np.array([w.sum(), (w*js).sum(), (w*js*js).sum()])

    if ell < 1:
        b = 1-ell

        def integrand(y):
            u = log(exp(b*L)-b*y/lam)/b
            return exp(-y)*spectrum(u)

        upper = min(55, hazard(0, L, ell))
    else:
        def integrand(u):
            return lam*exp((1-ell)*u-hazard(u, L, ell))*spectrum(u)
        upper = L
    return quad_vec(integrand, 0, upper, epsrel=2e-10, epsabs=1e-12)[0]


def simulate():
    # 独立模拟限层非齐次链。每个模按泊松刷新，刷新时从当日 f 重新抽样。
    # 一次刷新也可能保持原状。按模号和日期排序来统计真实的升降跳动。
    X, ell, J, repeats = 24, crit, 7, 9000
    rng = np.random.default_rng(5123)
    obs = np.zeros((repeats, 4))
    for j in range(1, J+1):
        modes = repeats*j**2
        H = hazard(0, log(X), ell)
        count = rng.poisson(modes*H)
        ids = rng.integers(modes, size=count)
        y = rng.uniform(0, H, size=count)
        order = np.lexsort((y, ids))
        ids, y = ids[order], y[order]
        x = (1+(1-ell)*y/lam)**(1/(1-ell))
        value = rng.random(count) < expit(-j/x**d)
        prev = np.r_[False, (ids[:-1] == ids[1:]) & value[:-1]]
        got = value & ~prev
        final = value & np.r_[ids[:-1] != ids[1:], True]
        occ = np.bincount(ids[final]//j**2, minlength=repeats)
        obs[:, :3] += occ[:, None] * j**m
        obs[:, 3] += np.bincount(ids[got]//j**2, j*x[got]**(-r), minlength=repeats)
    p, mu, heat_in = ode(X, ell, J)
    z = (obs.mean(axis=0)-np.r_[mu, heat_in])/obs.std(axis=0)*np.sqrt(repeats)
    assert np.max(abs(z)) < 5
    var = (np.arange(1, J+1)**4) @ (p*(1-p))
    assert abs(obs[:, 1].var()/var-1) < .06
    print(f"event simulation: {repeats} paths, max mean discrepancy {max(abs(z)):.3f} SE, "
          f"Y1 variance {obs[:,1].var():.5f} vs {var:.5f}")


def asymptotics():
    X = 1e9
    for ell in (.4, 1., 1.3, crit):
        exact = quadrature(X, ell)
        if ell < 1:
            leading = C*X**powers
        elif ell == 1:
            leading = lam*C*X**powers/(lam+powers)
        else:
            leading = lam*C*np.array([log(X) if abs(1+a-ell)<1e-12
                                      else X**(1+a-ell)/(1+a-ell) for a in powers])
        ratios = exact/leading
        assert np.all(abs(ratios-1) < np.array([.07, .015, .004]))
        print(f"ell={ell:g} means/leading at x={X:.0e}", ratios)
    bound = C[2]*d/(2*lam*C[1]**2)
    assert abs(exact[2]/exact[1]**2/bound-1) < .04
    # 逐模积分给出独立的方差检验，无须用 Y2 代替 Y1 方差。
    X = 1e5
    js = np.arange(1, int(45*X**d)+1, dtype=float)
    L = log(X)

    def pmodes(u):
        return lam*exp((1-crit)*u-hazard(u, L, crit))*expit(-js*exp(-d*u))

    p = quad_vec(pmodes, 0, L, epsabs=1e-15, epsrel=1e-11)[0]
    relvar = np.dot(js**4, p*(1-p))/np.dot(js**3, p)**2
    assert abs(relvar/bound-1) < .14
    print(f"critical Y1 relvar at x={X:.0e}: {relvar:.8f}, limit {bound:.8f}")


def heat_threshold():
    # 每个翻倍窗口内，令所有模为空得到吸热上包络。真实吸热在一半与一倍之间。
    for offset in (-.2, 0., .2):
        ell = crit-q+offset

        def envelope(u):
            js = np.arange(1, int(50*exp(d*u))+1, dtype=float)
            return lam*exp((1-ell-r)*u)*np.sum(js**3*expit(-js*exp(-d*u)))

        h = [quad(envelope, k*log(2), (k+1)*log(2))[0] for k in (15, 16)]
        assert abs(h[1]/h[0]-2**(-offset)) < 1e-6
        _, _, heat = ode(32, ell, 150)
        free = quad(envelope, 0, log(32))[0]
        assert .5*free <= heat <= free
        print(f"ell={ell:g} heat/envelope {heat/free:.8f}, dyadic envelope ratio {h[1]/h[0]:.8f}")


def no_change():
    # 临界时从 x 到 2x 完整状态保持不变的概率。条件于起始占据，逐模乘积。
    X, ell = 1e5, crit
    L = log(X)
    j = np.arange(1, int(45*(2*X)**d)+1, dtype=float)

    def gain(u):
        return lam*exp((1-ell)*u)*expit(-j*exp(-d*u))

    p = quad_vec(lambda u: gain(u)*exp(-hazard(u, L, ell)), 0, L)[0]
    H = hazard(L, L+log(2), ell)
    vacant = quad_vec(gain, L, L+log(2))[0]
    occupied = H-vacant
    change = (1-p)*(-np.expm1(-vacant))+p*(-np.expm1(-occupied))
    unchanged = exp(np.dot(j*j, np.log1p(-change)))
    limit = 2**(-lam*C[0])
    assert abs(unchanged/limit-1) < .005
    print(f"critical no jump from x to 2x: {unchanged:.8f}, limit {limit:.8f}")


if __name__ == "__main__":
    for exponent in (.4, 1., 1.3, crit, 2.4):
        _, mu, _ = ode(64, exponent, 150)
        direct = quadrature(64, exponent, 150)
        np.testing.assert_allclose(direct, mu, rtol=5e-9)
    print("ODE and quadrature agree, C0-C2", C)
    simulate()
    asymptotics()
    heat_threshold()
    no_change()
