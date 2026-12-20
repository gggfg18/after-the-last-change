"""Independent finite checks for the Bianchi IX examples in chapter D.

Run: python -B -W error work/past-law/anisotropy_test.py
The tail inequalities are tested at numerical states, not interval enclosures.
These samples do not prove the open-family assertion or maximality.
"""
from math import sqrt

import numpy as np
from scipy.integrate import solve_ivp


def ricci(a):
    """Closed expression in the orthonormal frame. Axis 0 labels directions."""
    a2 = a * a
    delta = np.roll(a2, -1, axis=0) - np.roll(a2, 1, axis=0)
    return 2 * (a2**2 - delta**2) / np.prod(a2, axis=0)


def koszul(a, H):
    """Build the full 3D Ricci tensor and momentum constraint from brackets."""
    # C[i,j,k] = <[E_i/a_i, E_j/a_j], E_k/a_k>.
    C = np.zeros((3, 3, 3))
    for i, j, k in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
        C[i, j, k] = 2 * a[k] / (a[i] * a[j])
        C[j, i, k] = -C[i, j, k]
    G = (C - C.transpose(2, 0, 1) + C.transpose(1, 2, 0)) / 2
    # G[i,j,k] = <nabla_i e_j, e_k>. Invariant-frame derivatives vanish.
    R = (np.einsum("jkm,iml->ijkl", G, G)
         - np.einsum("ikm,jml->ijkl", G, G)
         - np.einsum("ijm,mkl->ijkl", C, G))
    Ric = np.einsum("ijki->jk", R)
    # div K - d tr K. K_ij = H_i delta_ij, tr K constant on each slice.
    K = np.diag(H)
    div = -np.einsum("iim,mj->j", G, K) - np.einsum("ijm,im->j", G, K)
    return Ric, div


def check_geometry(a, H):
    tensor, div = koszul(a, H)
    scale = np.prod(a)**(2 / 3)
    np.testing.assert_allclose(scale * tensor, np.diag(scale * ricci(a)),
                               rtol=3e-13, atol=3e-13)
    np.testing.assert_allclose(div, 0, atol=1e-14)
    # Independent complex-step directional derivative of spatial R.
    # Together with the evolution equations it gives C' = -2 theta C.
    step = 1e-25
    deriv = np.imag(ricci(a * np.exp(1j * step * H)).sum()) / step
    np.testing.assert_allclose(scale * deriv, -2 * scale * (H @ ricci(a)),
                               rtol=4e-13, atol=3e-13)


def check_tail(u, h):
    """Numerical entry into a forward-invariant small-shear region."""
    b = u.mean()
    beta = u - b
    sigma = h - h.mean()
    C = 5 * np.exp(-2 * b)
    assert np.all((0.5 < h) & (h < 1.5)) and C < 0.75
    # While |beta_i| <= 1/8, |r_i|/L^2 <= 3 exp(1/2-2b).
    # The h-box points inward, b' >= 1/2. Integrated shear is bounded
    # by (|sigma(T)| + 2*C)/(3/2) since C then decays at least as exp(-x).
    assert np.max(np.abs(beta) + (np.abs(sigma) + 2 * C) / 1.5) < 0.125


def run(lam, q, z, sign, direction):
    # q is the *isotropic* P0^2/Lambda at the same A, not the actual ratio.
    L = sqrt(lam / 3)
    A = sqrt(6 / ((q + 2) * lam))
    a0 = A * np.exp(z)
    assert abs(z.sum()) < 1e-15
    p02 = ricci(a0).sum() - 2 * lam
    assert 0 < p02 < lam and np.all(ricci(a0) < lam)
    P0 = sign * sqrt(p02)

    # x = Ls, u_i = log(a_i/A), h_i = H_i/L, p = P/sqrt(Lambda).
    def ode(x, Y):
        u, h, p = Y[:3], Y[3:6], Y[6]
        theta = h.sum()
        dh = 3 - ricci(A * np.exp(u)) / L**2 - theta * h
        return np.concatenate((h, dh, [-theta * p]))

    grid = direction * np.linspace(0, 9, 361)
    sol = solve_ivp(ode, (0, grid[-1]), np.r_[z, np.zeros(3), P0 / sqrt(lam)],
                    method="DOP853", t_eval=grid, rtol=3e-13,
                    atol=[2e-14] * 6 + [1e-25])
    assert sol.success
    u, h, p = sol.y[:3], sol.y[3:6], sol.y[6]
    a, H, P = A * np.exp(u), L * h, sqrt(lam) * p
    theta, r = H.sum(axis=0), ricci(a)
    constraint = r.sum(axis=0) + theta**2 - (H**2).sum(axis=0) - 2 * lam - P**2
    err = np.max(np.abs(constraint)) / lam
    assert err < 1e-10
    np.testing.assert_allclose(P * np.prod(a, axis=0) / (A**3 * P0), 1,
                               rtol=8e-11, atol=0)
    assert np.all(direction * H[:, 1:] > 0)
    assert np.all(np.diff(a, axis=1) > 0)
    assert np.all(sign * P > 0)
    assert np.max(np.abs(direction * h[:, -1] - 1)) < 1e-5
    distortion = np.abs(u - u.mean(axis=0)).max()
    assert distortion < 0.125
    if np.any(z):
        assert np.ptp(h[:, 1]) > 1e-8
    for k in [0, 1, 20, 100, 200, 360]:
        check_geometry(a[:, k], H[:, k])
    check_tail(u[:, -1], direction * h[:, -1])
    return np.vstack((u, direction * h, sign * p)), err, distortion


if __name__ == "__main__":
    # Include some large, off-shell distortions for the independent tensor test.
    for metric in [[1, 1, 1], [0.6, 1.7, 2.8], [1.2, 0.9, 0.4]]:
        check_geometry(np.array(metric, float), np.array([0.07, -0.3, 0.21]))
    print("D: PASS Koszul Ricci, momentum, spatial curvature derivative")
    cases = 0
    errors, distortions = [], []
    for lam, q in [(0.2, 0.10), (2.5, 0.40), (17.0, 0.75), (2.0, 0.94)]:
        for shape in [[-1, 0.25, 0.75], [0.875, -1, 0.125]]:
            z = 0.002 * (1 - q) * np.array(shape)
            reference = None
            for sign in [-1, 1]:
                for direction in [-1, 1]:
                    data, err, dist = run(lam, q, z, sign, direction)
                    errors.append(err)
                    distortions.append(dist)
                    cases += 1
                    if reference is None:
                        reference = data
                    np.testing.assert_allclose(data, reference, rtol=1e-11, atol=1e-12)
    print("D: PASS", cases, "signed half-orbits, 361 points each, tail inequalities")
    print(f"D: max |constraint|/Lambda = {max(errors):.2e}, "
          f"max |log(a_i/geometric mean)| = {max(distortions):.5g}")
