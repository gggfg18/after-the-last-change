"""附录 A、E 的有限检验。只需 NumPy。数值例不能代替连续场或渐近证明。"""
from math import exp, log, pi, sqrt
import numpy as np


def rule(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (1+x)/2, w/2


def check_entropy():
    """沿 u 积分两种表达式。第一种直接用两坐标的 Schwarzian 之差。"""
    t, w = rule(80)

    def history(u, h, b):
        # H=h+b/(1+u)，包括常数史、Möbius 史及两者以外的混合例。
        v = 1+u
        a = h+b/v
        dx = np.exp(-h*u-b*np.log(v))
        return dx, b/v**2-a*a/2, a

    def compare(T, real, reference):
        u, du = T*t, T*w
        dx, sx, hx = history(u, *real)
        dy, sy, hy = history(u, *reference)
        left = u*(history(u[:, None]*t, *reference)[0] @ w)
        right = (T-u)*(history(u[:, None]+(T-u[:, None])*t, *reference)[0] @ w)
        ell = du @ dy
        assert np.max(abs(left+right-ell)) < 2e-12
        weight = left*right/(ell*dy)
        avg = log((du @ dx)/ell)
        boundary = log(history(T, *real)[0]/history(T, *reference)[0])
        direct = -(du @ (weight*(sx-sy)))/12+boundary/12-avg/6
        upper = du @ (weight*(hx-hy)**2)/24
        by_parts = upper+(du @ (dy*np.log(dx/dy))/ell-avg)/6
        assert -2e-12 < direct <= upper+2e-12
        assert abs(direct-by_parts) < 2e-12
        if reference[0] > 0:
            assert np.max(weight) <= 1/reference[0]+1e-12
        return direct

    cases = [(0, 0), (0, 2), (.4, 0), (1.1, 0), (.35, .5), (.7, 1.35)]
    for T in (.7, 4., 12.):
        for x in cases:
            for y in cases:
                s = compare(T, x, y)
                if x == y or (x[0] == y[0] == 0):
                    assert abs(s) < 2e-12
    a, b = cases[2:4]
    ab, ba = compare(12., a, b), compare(12., b, a)
    assert ba > ab > 0
    # 长恒率窗的单位时间相对熵取参考率作分母。用差分消除端点常数。
    rate = (compare(60., b, a)-compare(40., b, a))/20
    limit = (b[0]-a[0])**2/(24*a[0])
    assert abs(rate-limit) < 1e-7
    print(f"A3 双向相对熵 {ab:.8f}, {ba:.8f}，长窗斜率 {rate:.8f}")


def kernel(k, d):
    if k == 0:
        return 1/d**2
    z = np.exp(-abs(k)*d)
    return k*k*z/np.expm1(-abs(k)*d)**2


class Window:
    """积分为一的光滑紧支窗，以下方差和协方差统一乘了 4π²。"""
    def __init__(self, n):
        x, w = rule(n)
        f = np.exp(4-1/(x*(1-x)))
        f /= w @ f
        df = f*(1-2*x)/(x*(1-x))**2
        self.x, self.p, self.dp = x, w*f, w*df
        self.d = x[None, :]-x[:, None]
        eye = np.eye(n)
        slope = (f[None, :]-f[:, None])/(self.d+eye)+eye*df
        # 真空正频率方差的 Gagliardo 形式。外侧两条半线解析积分。
        self.v0 = .5*w @ (slope**2) @ w + w @ (f*f/(x*(1-x)))
        assert abs(sum(self.dp)) < 1e-12

    def stationary(self, k, gap):
        z = self.d+np.eye(len(self.x))
        delta = 1/z**2-kernel(k, z)
        np.fill_diagonal(delta, k*k/12)
        var = self.v0+self.p @ delta @ self.p
        cov = -(self.p @ kernel(k, gap+self.d) @ self.p)
        return var, cov, 2/pi*np.arcsin(cov/var)

    def local(self, h, b, r, gamma, gap):
        # 直接按非平稳坐标 x' 算两窗，无需减去两个接近的共形时间。
        t, w = rule(12)

        def slope(x):
            a = 1-gamma
            return np.exp(-h*x-b*r**a*np.expm1(a*np.log1p(x/r))/a)

        def mean(x, d):
            return slope(x[..., None]+d[..., None]*t) @ w

        def variance(x):
            # 以两次分部积分把方差修正写成光滑的差商对数。
            return self.v0-self.dp @ np.log(mean(x, self.d)) @ self.dp

        x = self.x[:, None]
        v, u = variance(x), variance(x+gap)
        d = gap+self.d
        k = slope(x)*slope(x+d)/(d*mean(x, d))**2
        m = 2/pi*np.arcsin(-(self.p @ k @ self.p)/sqrt(v*u))
        return v, m

    def logarithmic(self, b, center, gap, n):
        # E5 的 s=exp(center)，只用相对坐标。q 差按 log1p 计算。
        k = abs(b-1)
        x = gap*np.arange(n)[:, None]+self.x
        r = 1/(1+np.exp(center-x))
        a = r[:, :, None]
        z = np.log1p(a*np.expm1(self.d))
        eye = np.eye(len(self.x))
        ratio = (z+a*eye)/(self.d+eye)
        if k:
            v = k*z/2
            ratio *= (np.sinh(v)+eye)/(v+eye)
        var = self.v0-(np.log(ratio) @ self.dp) @ self.dp
        mat = np.diag(var)
        for j in range(1, n):
            d = j*gap+self.d
            dz = np.log1p(a[:-j]*np.expm1(d))
            cross = a[:-j]*r[j:, None, :]*kernel(k, dz)
            assert np.max(cross*d*d) < 1+1e-11
            ii = np.arange(n-j)
            mat[ii, ii+j] = mat[ii+j, ii] = -(cross @ self.p) @ self.p
        corr = mat/np.sqrt(np.outer(var, var))
        eig = np.linalg.eigvalsh(corr)
        assert .5 < eig[0] <= eig[-1] < 1.5
        return corr, 2/pi*np.arcsin(np.diag(corr, 1))


def check_windows():
    gap = 1.75
    win = Window(48)
    fine = Window(80)
    np.testing.assert_allclose(win.v0, fine.v0, rtol=1e-7)
    # 独立的频域检验，截断频率 180。
    t, w = rule(144)
    power = abs(np.exp(180j*np.outer(t, fine.x)) @ fine.p)**2
    assert abs(180**2*(w @ (t*power))-fine.v0) < 1e-7
    rates = [0., .3, 1., 1.5, 2.5]
    stationary = np.array([win.stationary(k, gap) for k in rates])
    assert np.min(np.diff(stationary, axis=0)) > 0
    for k, (v, _, m) in zip(rates, stationary):
        actual = win.local(k, 0., 10., .5, gap)
        np.testing.assert_allclose(actual, (v, m), atol=2e-10, rtol=0)
    print(f"A4 真空方差 {fine.v0/(4*pi**2):.10f}，符号乘积均值 {stationary[:, 2]}")

    for h, gamma in ((.8, .25), (.8, .5), (0., .6)):
        errors = []
        for n in (64, 256, 1024, 4096):
            # h=0 时 n 是 T^(1-γ)，其余情形 n 是起点 1+s。
            b = 1.3*(n**gamma if h == 0 else 1.)
            k = h+b*n**(-gamma)
            _, measured = win.local(h, b, n, gamma, gap)
            m = win.stationary(k, gap)[2]
            errors.append(abs(measured-m)*n**(1 if h == 0 else 1+gamma))
        assert min(errors) > 0 and max(errors) < 1.1*min(errors)
        print(f"E3/E4 h={h}, γ={gamma}，放大后误差 {np.array(errors)}")

    win = Window(32)
    n = 25
    for b in (1., 2., 3.25):
        mat, means = win.logarithmic(b, 21., gap, n)
        early = win.stationary(1., gap)[2]
        late = win.stationary(abs(b-1), gap)[2]
        assert abs(means[0]-early) < 1e-7 and abs(means[-1]-late) < 1e-7
        alt, other = win.logarithmic(b, 10., gap, n)
        if b == 2.:
            np.testing.assert_allclose(means, early, rtol=0, atol=1e-12)
            np.testing.assert_allclose(mat, alt, rtol=0, atol=1e-12)
        else:
            assert np.linalg.norm(means-other) > abs(late-early)
        print(f"E5 b={b}，两转换中心的最大相关差 {np.max(abs(mat-alt)):.8g}")
    # E1 对非独立读窗作固定种子的符号化检查。经验矩只作有限对照。
    rng = np.random.default_rng(202613)
    y = rng.standard_normal((50000, n)) @ np.linalg.cholesky(mat).T
    centered = np.sign(y[:, 1:]*y[:, :-1])-means
    assert np.max(abs(centered.mean(axis=0))) < .025
    directional = centered.sum(axis=1)/sqrt(n-1)
    print(f"E1 单位方向投影的经验八阶矩 {np.mean(directional**8):.5f}")


if __name__ == "__main__":
    check_entropy()
    check_windows()
