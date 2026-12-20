"""Finite checks for chapter F, including a flat reaction at its initial time.

No PDE solve is attempted. The checks concern local identities and the principal
symbols, not existence, global hyperbolicity or maximality of any development.
"""
from decimal import Decimal as D, localcontext
import math

import numpy as np


def near(x, y, tol=D('1e-37')):
    if x == y:
        return
    assert abs(x - y) <= tol * max(abs(x), abs(y)), (x, y)


def v(theta):
    return 1 / ((64 / theta).exp() - D(1).exp()) if theta > 0 else D(0)


def source_L(L):
    # Exact expression after separating the term 1-B^2. For L=8192, 1-G
    # rounds to 1 even at 160 digits, so subtracting two full pressures fails.
    g = (1 - L*L).exp()
    b = 1 - g
    b1 = -2 * L**3 * g / 64
    b2 = (6 * L**4 - 4 * L**6) * g / 64**2
    b3 = (-24 * L**5 + 36 * L**7 - 8 * L**9) * g / 64**3
    q = -2 * (g * (2 - g) + b1**2 + b * b2) / b**2
    q1 = -2 * ((3*b1*b2 + b*b3)*b - 2*(1 + b1*b1 + b*b2)*b1) / b**3
    return q, q1


def source_theta(theta):
    return source_L(64 / theta)[0] if theta > 0 else D(0)


def source_v(value):
    return source_L((D(1).exp() + 1 / value).ln())[0] if value > 0 else D(0)


def derivative(f, x):
    h = x * D('1e-36')
    return (f(x + h) - f(x - h)) / (2*h)


def thermodynamics():
    e = D(1).exp()
    count = 0
    for theta in [D(-5), D(-1), D(0)]:
        assert v(theta) == source_v(v(theta)) == source_theta(theta) == 0
    for ell in ('1.3', '1.75', '2', '3', '4', '5', '8', '12',
                '16', '24', '32', '64', '128', '512', '4096', '8192'):
        L = D(ell)
        theta = 64 / L
        value = v(theta)
        speed = value * (1 + e * value) * (e + 1 / value).ln()**2 / 64
        near(speed, derivative(v, theta))
        q, dq = source_L(L)
        near(q, source_v(value))
        near(dq, derivative(source_theta, theta))
        qv = derivative(source_v, value)
        near(dq, qv * speed)
        if L >= 5:
            assert q > 0 and dq > 0
        if L >= 64:
            leading = L**6 * (1 - L*L).exp() / 512
            assert abs(q / leading - 1) < D(2) / L**2
        # Directly check the homogeneous core's trace via the FLRW scalar.
        if 5 <= L <= 16:
            G = (1 - L*L).exp()
            b = 1 - G
            b1 = -2 * L**3 * G / 64
            b2 = (6 * L**4 - 4 * L**6) * G / 64**2
            scalar = 6 * (b2/b + (1 + b1*b1)/b**2)
            near(6 - scalar, 3*q)
        for W in (D('1.01'), D('1.9'), D('2.0'), D('3.41')):
            # Scale the sample divergence by the source so that both sides
            # survive the cancellation even in the very flat part of the law.
            for factor in (D('-2'), D('0'), D('0.3'), D('4.7')):
                div = factor * dq
                dp = dq - W*div/3
                drho = 3 * (dp - dq)
                dW = drho + dp
                dlogn = -div
                near(drho, -W*div)
                near(dlogn - 3*dW/(4*W), -3*dq/(4*W))
                jp = (1 + (-2 * value).exp()) / 2 + qv*qv
                dsigma = jp * speed + dW/W - 4*dlogn/3
                near(dsigma, (jp + qv/W) * speed)
                assert dsigma >= speed/4
                count += 1
    return count


def projected_gradient():
    # Probe the projected derivative for the flat edge a=exp(-1/h^2).
    # These sample U_i are tests of the O(tau) estimate, not PDE solutions.
    count = 0
    for val in ('0.45', '0.5', '0.55', '0.6', '0.65', '0.7', '0.75', '0.8'):
        x = D(val)
        delay = lambda h: (-1 / (h*h)).exp()
        a = delay(x)
        ap = 2*a / x**3
        near(derivative(delay, x), ap)
        tau = 2*a
        q, dq = source_L(64 / (tau - a))
        assert q > 0 and dq > 0
        # dR/dx at fixed tau plus U_i dR/dtau, R=6-3Q.
        for c in (-1, 0, 1):
            ui = c*tau
            dR = -3*(derivative(lambda h: source_theta(tau - delay(h)), x)
                     + ui * derivative(source_theta, tau - a))
            near(dR, 3*dq*(ap - ui))
            assert dR > 0
            count += 1
    return count


def symbol_checks():
    rng = np.random.default_rng(86725)
    mink = np.diag([-1., 1., 1., 1.])
    for i in range(160):
        u = rng.normal(size=3)
        U = np.r_[math.sqrt(1. + u @ u), u]
        basis = np.vstack([u/U[0], np.eye(3)])
        assert np.linalg.norm(U @ mink @ basis) < 1.e-13
        h = basis.T @ mink @ basis
        k = rng.normal(size=3)
        k /= np.linalg.norm(k)
        xi = np.r_[1., k * rng.uniform(0.0, 0.975)]
        W = rng.uniform(1.01, 3.41)
        s = U @ xi
        A = np.zeros((6, 6))
        A[0, 0] = 3*s/W
        A[0, 1:4] = A[1:4, 0] = xi @ basis
        A[1:4, 1:4] = W*s*h
        A[4:, 4:] = s*np.eye(2)
        assert np.linalg.eigvalsh(A)[0] > 0 and np.allclose(A, A.T)
        schur = A[0, 0] - A[0, 1:4] @ np.linalg.solve(A[1:4, 1:4], A[1:4, 0])
        expected = (2*s*s - xi @ mink @ xi)/(W*s)
        assert math.isclose(schur, expected, rel_tol=2.e-12)
        # Rest frame sound speeds and two zero fluid speeds.
        b = np.zeros((4, 4))
        b[0, 1:] = b[1:, 0] = k/math.sqrt(3.)
        assert np.allclose(np.linalg.eigvalsh(b), [-1/math.sqrt(3.), 0., 0., 1/math.sqrt(3.)])
        wave = np.eye(4)
        wave[0, 1:] = wave[1:, 0] = -xi[1:]
        assert np.linalg.eigvalsh(wave)[0] > 0
        # Initial wave-gauge residual with tangential derivatives zero.
        row = rng.normal(size=4)
        jacobi = np.zeros((4, 4))
        jacobi[0, :] = row
        residual = (jacobi + jacobi.T - mink * np.trace(mink @ jacobi)) / 2
        assert np.allclose(residual[0], row / 2)
    return i + 1


if __name__ == '__main__':
    with localcontext() as ctx:
        ctx.prec = 180
        ctx.Emin = -500000000
        ctx.Emax = 500000000
        print("F1-F4: reaction, energy, auxiliary source and entropy checks", thermodynamics())
        print("F5: projected curvature-gradient probes", projected_gradient())
    print("F3: moving-frame principal symbols and gauge data", symbol_checks())
