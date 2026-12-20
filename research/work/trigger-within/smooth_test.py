"""Deterministic finite checks of F2-F9. No data files, clocks, or random input."""
from math import factorial

import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp


def transfer(k, lam):
    """Integrate the transfer ODE for m=1 and a smooth unit-height bump."""
    def ode(x, a):
        q = np.exp(1.0 - 1.0 / (1.0 - x * x)) if abs(x) < 1 else 0.0
        z = np.exp(2j * k * x)
        return ((-1j * lam * q / k) * np.array([[1, 1 / z], [-z, -1]])
                @ a.reshape(2, 2)).ravel()

    sol = solve_ivp(ode, (-1, 1), np.eye(2, dtype=complex).ravel(),
                    method="DOP853", rtol=1e-11, atol=1e-13)
    assert sol.success
    mat = sol.y[:, -1].reshape(2, 2)
    t, rho = 1 / mat[1, 1], -mat[1, 0] / mat[1, 1]
    assert abs(np.linalg.det(mat) - 1) < 2e-10
    assert abs(abs(t)**2 + abs(rho)**2 - 1) < 2e-10
    return t


def born(k, order):
    """Evaluate the ordered kernels using two independent cumulative integrals."""
    x = np.linspace(-1., 1., 32769)
    q = np.zeros_like(x)
    q[1:-1] = np.exp(1 - 1 / (1 - x[1:-1]**2))
    z = np.exp(2j * k * x)
    h = np.ones_like(z)
    values = []
    for _ in range(order):
        a = cumulative_trapezoid(q * h, x, initial=0)
        b = cumulative_trapezoid(z * q * h, x, initial=0)
        values.append(a[-1])
        h = a + z.conj() * (b[-1] - b)
    return np.array(values)


def test_scattering():
    errors = []
    for k in (5, 12):
        j = born(k, 13)
        for lam in (.3, 1.):
            t = transfer(k, lam)
            assert abs(t - transfer(-k, lam).conjugate()) < 1e-10
            series = 1 + np.dot((-1j * lam / k)**np.arange(1, 14), j)
            errors.append(abs(t - series))
    assert max(errors) < 1e-7
    print("F2-F3 flux, determinant, reciprocity OK. max Born error %.4e" % max(errors))
    deviations = []
    for k in (40, 160, 640):
        j = born(k, 4)
        target = np.array([j[0]**r / factorial(r) for r in range(1, 5)])
        deviations.append(np.max(np.abs(j - target)))
    assert deviations[0] > deviations[1] > deviations[2] and deviations[-1] < .002
    print("F4 max simplex error at k=40,160,640", *(f"{v:.4e}" for v in deviations))


def test_window():
    lam = np.array([0., .17, .38, .59, .8, 1.])
    ks = (2., 2.5, 3.2, 4.1)
    nu = np.array([.1, .2, .3, .4])
    t = np.array([[transfer(k, v) for k in ks] for v in lam])
    omega = np.eye(len(lam))[0]
    p = np.ones((len(lam), len(lam))) / len(lam)

    def comm(v):
        return p @ (v * omega) - v * (p @ omega)

    w = .3
    f = w * sum(mass * np.linalg.norm(comm(v))**2 for mass, v in zip(nu, t.T))
    assert f > 0
    u = np.exp(-.4j * lam)
    design = np.column_stack((np.ones_like(lam), t))
    c = np.linalg.lstsq(design, u, rcond=None)[0]
    g = c[1:] / nu
    eps = np.max(np.abs(u - c[0] - t @ (nu * g)))
    lhs = np.linalg.norm(comm(u))
    rhs = 2 * eps + np.linalg.norm(g * np.sqrt(nu)) * np.sqrt(f / w)
    assert eps < 1e-4 and 0 < lhs <= rhs
    print("F5-F7 finite-spectrum window F=%.4e eps=%.4e lhs=%.5f rhs=%.5f" %
          (f, eps, lhs, rhs))


def test_tail():
    omega = np.array([np.sqrt(.99), .1, 0., 0.])
    p = np.ones((4, 4)) / 4.
    radius = 5.
    for top in (100., 1e6):
        lam = np.array([0., 1., 8., top])
        energy = np.dot(omega**2, lam)
        chi = np.clip(2 - lam / radius, 0, 1)
        tail = np.linalg.norm((1 - chi) * (p @ omega))
        corr = np.linalg.norm(p @ (chi * omega) - chi * (p @ omega))
        assert tail <= np.sqrt(energy / radius) + corr
        u = np.exp(-.7j * lam)
        lhs = np.linalg.norm(p @ (u * omega) - u * (p @ omega))
        cut = np.linalg.norm(p @ (u * chi * omega) - u * chi * (p @ omega))
        assert lhs <= cut + corr + 2 * np.sqrt(energy / radius)
        sat = lam / (1 + lam)
        assert np.all(np.diff(sat) > 0)
        assert np.allclose(sat / (1 - sat), lam, rtol=1e-9)
        print("F8-F9 top=%.0f E0=%.3f projected energy=%.4f tail=%.4f" %
              (top, energy, np.dot((p @ omega)**2, lam), tail))


if __name__ == "__main__":
    test_scattering()
    test_window()
    test_tail()
