"""附录 D 的数值核验。频谱积分、有限正交波形、非静态口径和量纲极限。"""
from math import exp, expm1, pi, sqrt
import numpy as np
from scipy.integrate import quad
from scipy.special import zeta


def quadrature(a, b, order):
    x, w = np.polynomial.legendre.leggauss(order)
    return a + (x + 1) * ((b - a) / 2), w * ((b - a) / 2)


def angular(r):
    # 支撑半径 0.7 的光滑振幅，其平方是通光率。
    t = (r / 0.7) ** 2
    return np.exp(-2 * t / (1 - t))


def flux(A, length, width, s0):
    # κ = 1
    eta = quad(lambda r: 2 * r * angular(r), 0, 0.7, epsabs=1e-13)[0]
    return (eta * zeta(3) * s0**3 * width**2 / (4 * pi**2)
            * 2 * (1 / A - 1 / sqrt(A*A + length)))


def covariance(A, length, width, s0, nk, na):
    """8 个不相交长方体的归一化常数波形，直接积分 (D1) 的复振幅。"""
    x, wx = quadrature(0.0, 48.0, nk)  # k/s0
    r, wr = quadrature(0.0, 0.7, na)   # |q|/k
    angle = np.arange(20) * 2 * pi / 20
    x, r, angle, wx, wr = np.broadcast_arrays(
        x[:, None, None], r[None, :, None], angle[None, None, :],
        wx[:, None, None], wr[None, :, None])
    weight = (s0**3 * x**2 / np.expm1(x) * r * angular(r)
              * wx * wr * (2*pi/20) / (2*pi)**3)
    k = (s0 * x).ravel()
    q1 = (r * np.cos(angle)).ravel() * k
    q2 = (r * np.sin(angle)).ravel() * k
    weight = weight.ravel()
    trace_quad = weight.sum() * width**2 * quad(
        lambda u: (A*A+u)**(-1.5), 0, length)[0]
    half = width / 2
    volume = half**2 * length / 2
    rows = []
    for j in range(2):
        us, ws = quadrature(j * length / 2, (j + 1) * length / 2, 12)
        for cx in (-width/4, width/4):
            for cy in (-width/4, width/4):
                amp = np.zeros(len(k), dtype=np.complex128)
                for u, w in zip(us, ws):
                    a = sqrt(A*A + u)
                    phase = (cx * q1 + cy * q2) / a - k * 2 * (a - A)
                    trans = (np.sinc(half * q1 / (2*pi*a))
                             * np.sinc(half * q2 / (2*pi*a)))
                    amp += w * np.exp(1j * phase) * trans / a**1.5
                rows.append(amp * np.sqrt(weight) * half**2 / sqrt(volume))
    mat = np.array(rows)
    return mat @ mat.conj().T, trace_quad


def check_spectrum():
    integral = quad(lambda u: u**2 / expm1(u), 0, 70)[0]
    assert abs(integral - 2*zeta(3)) < 1e-11
    matrices = []
    for A in (2.0, 2.0002, 2.4):
        args = (A, 2.0, 0.6, 3.0)
        fine, total = covariance(*args, 60, 24)
        coarse, _ = covariance(*args, 42, 17)
        exact = flux(*args)
        assert abs(total / exact - 1) < 1e-8
        assert np.linalg.norm(fine - coarse) < 2e-6 * np.linalg.norm(fine)
        eig = np.linalg.eigvalsh(fine)
        assert eig.min() >= -1e-13 and eig.sum() < exact
        # 信号方差必须保留非对角贡献。
        b = 0.12
        variance = np.sum((eig+b)*(1+eig+b))
        expanded = len(eig)*b*(1+b) + (1+2*b)*eig.sum() + np.vdot(fine, fine).real
        assert abs(variance - expanded) < 1e-12
        assert np.vdot(fine, fine).real > np.sum(np.diag(fine).real**2)
        matrices.append(fine)
        print(f"A={A:.4f}   full photons={exact:.9g}  8 modes={eig.sum():.9g}"
              f"   participation={eig.sum()**2 / np.sum(eig**2):.6g}")
    assert np.all(np.diag(matrices[0]).real > np.diag(matrices[1]).real)
    assert np.all(np.diag(matrices[1]).real > np.diag(matrices[2]).real)
    # 同一个横向格的前后半段，转成常数波形和零均值波形。
    plus = np.vstack((np.eye(4), np.eye(4))) / sqrt(2)
    minus = np.vstack((np.eye(4), -np.eye(4))) / sqrt(2)
    diff = plus @ plus.T - minus @ minus.T
    too_wide = [np.trace(diff @ c).real for c in matrices]
    assert too_wide[0] < too_wide[1] < too_wide[2] < 0
    print("coarse cells, opposite trend", np.round(too_wide, 9))
    # D3 要求每格明显短于热长度，另取更短且更窄的观测。
    short = [covariance(A, 0.12, 0.1, 3.0, 36, 14)[0] for A in (2.0, 2.0002, 2.4)]
    signals = [np.trace(diff @ c).real for c in short]
    assert signals[0] > signals[1] > signals[2] > 0
    # 协方差允许某些模式相关，前后半段分块时仍保持每对均值相同。
    noise = np.kron(np.diag([0.013, 0.082]), np.eye(4) + np.ones((4, 4)) / 5)
    assert np.linalg.eigvalsh(noise).min() > 0
    for c, signal in zip(short, signals):
        assert abs(np.trace(diff @ (c + noise)).real - signal) < 1e-12
    print("paired signal after noise subtraction", np.round(signals, 9))
    # D4 的两个矩阵界对非对易矩阵也成立。
    b = 0.025
    v, w = (matrices[i] + b * np.eye(8) for i in (0, 2))

    def root(mat):
        d, u = np.linalg.eigh(mat)
        return (u * np.sqrt(d)) @ u.conj().T

    assert np.linalg.norm(v @ w - w @ v) > 1e-12
    assert np.linalg.norm(root(v) - root(w)) <= np.linalg.norm(v - w)/(2*sqrt(b))
    kl = np.trace(np.linalg.solve(v, w) + np.linalg.solve(w, v)).real - 16
    rhs = np.linalg.norm(np.linalg.solve(root(v), v - w) @ np.linalg.inv(root(w)))**2
    assert abs(kl - rhs) < 1e-12 and kl <= np.linalg.norm(v - w)**2 / b**2


def check_exponents():
    # R=A^rho, L=A², s=1/A，检验噪声及接收面积的幂次。
    def information(a, rho, noise):
        x, y = a**(rho-1), a
        n = x*x*y
        h = min(1, x)**2*min(1, y)
        b = (0, 1, a)[noise]
        return n*h/((b+h)*(1+b))

    for rho, target in ((0.5, (0, -1, -3)), (2/3, (1/3, -1/3, -7/3)),
                        (0.75, (0.5, 0, -2)), (1.5, (2, 2, 0))):
        measured = [np.log(information(exp(60), rho, noise) /
                           information(exp(50), rho, noise)) / 10 for noise in range(3)]
        assert np.allclose(measured, target, atol=1e-9)
        print("rho", round(rho, 6), "J powers", np.round(measured, 6))


if __name__ == "__main__":
    check_spectrum()
    check_exponents()
