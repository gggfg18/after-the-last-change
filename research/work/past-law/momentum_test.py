"""Finite independent consistency checks for chapter E, not proofs of maximality."""

import numpy as np
from scipy.integrate import solve_ivp

rng = np.random.default_rng(34005)
eta = np.diag([-1., 1., 1., 1.])
n = np.array([1., 0., 0., 0.])
D = np.diag([1., 1., -.5])


def close(a, b):
    np.testing.assert_allclose(a, b, rtol=5e-12, atol=2e-12)


def wedge(p, dp):
    raw = np.einsum("i,jk->ijk", p, dp)
    return raw - raw.swapaxes(0, 1)


def rotation():
    R, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    R[:, 0] *= np.linalg.det(R)
    return R


def boost(v):
    g = (1 - v @ v) ** (-.5)
    L = np.eye(4)
    L[0, 0] = g
    L[0, 1:] = g * v
    L[1:, 0] = g * v
    L[1:, 1:] += g**2 / (g + 1) * np.outer(v, v)
    close(L.T @ eta @ L, eta)
    return L


def covariant_derivative(e, p, H):
    # Internal indices of omega are mixed. Its last index is the one-form.
    omega = np.zeros((4, 4, 4))
    omega[0, 1:, :] = H * e[1:]
    omega[1:, 0, :] = H * e[1:]
    J = rng.normal(size=(3, 3, 3))
    omega[1:, 1:, 1:] = J - J.swapaxes(0, 1)
    return np.outer(-3 * H * p * n, e[0]) + np.einsum("ijk,j->ik", omega, p * n)


def direction_check(lam, A, p0):
    a = A * rng.uniform(1.1, 3)
    p = p0 * (A / a)**3
    H = np.sqrt(lam / 3 + p**2 / 6 - 1 / a**2)
    e = np.zeros((4, 4))
    e[1:, 1:] = a * rotation()
    e[0, 1:] = rng.uniform(-.45, .45, 3) @ e[1:, 1:]
    assert np.linalg.eigvalsh((e.T @ eta @ e)[1:, 1:])[0] > 0
    dp = covariant_derivative(e, p, H)
    L = boost(rng.uniform(-.4, .4, 3))
    pi, d, E, N = L @ (p * n), L @ dp, L @ e, L @ n
    close(d, p * H * (E - 4 * np.outer(N, e[0])))
    W = wedge(pi, d)
    close(W, p**2 * H * wedge(N, E))
    assert np.linalg.matrix_rank(W.reshape(16, 4)) == 3
    close(W[:, :, 0], 0)
    # Compare two nonzero local normalizations, allowing nonzero df.
    f = rng.choice([-1., 1.]) * rng.uniform(.2, 2.)
    df = rng.normal(size=4)
    close(wedge(f * pi, f * d + np.outer(pi, df)), f**2 * W)
    v, dv = rng.normal(size=(2, 3))
    pi[1:] += v
    close(wedge(pi, np.r_[0., dv][:, None])[0, 1:, 0], pi[0] * dv)
    e[0] = 0.
    e[1:, 1:] *= A / a
    close(covariant_derivative(e, p0, 0.), 0.)


def rank_check(A):
    # Rank one moving frame, then two surviving spatial directions.
    R, sigma = rotation(), rotation()
    w = rng.normal(size=3)
    w /= np.linalg.norm(w)
    dx = np.linalg.solve(A * sigma, R @ w)
    J = rng.normal(size=(3, 3))
    omega = J - J.T
    Rdot = -omega @ R
    close(R.T @ (A * sigma @ dx), w)
    close(R.T @ (omega @ R + Rdot), 0.)
    close(np.trace(D)**2 - np.trace(D @ D), 0.)
    V = A * sigma @ rng.normal(size=3)
    Y = A * sigma @ rng.normal(size=(3, 2))
    x = V @ Y
    z = np.array([x[1], -x[0]]) / np.linalg.norm(x)
    unit_image = Y @ z
    close(V @ unit_image, 0.)
    alpha, beta = rng.normal(size=2)
    lhs = np.linalg.norm(D @ (alpha * unit_image - beta * V))
    lower = .5 * abs(alpha) * np.linalg.svd(Y, compute_uv=False)[-1]
    assert lhs + 2e-12 >= lower


def tolerance_check(lam, A, p0, delta):
    # Use a subinterval of the uniform window for numerical conditioning.
    s_star = min(delta / lam, .1 / np.sqrt(lam))
    j = np.arange(1., 2049.)
    pulse = (s_star / 5) / j**2
    s = s_star / 3 + pulse.cumsum()
    assert s[-1] < s_star
    assert np.sqrt(pulse).sum() >= np.sqrt(s_star / 5) * np.log(2049.)

    def rhs(_, state):
        a, h, p = state
        return [a * h, 1 / a**2 - p**2 / 2, -3 * h * p]

    t = np.r_[0., s, s_star]
    sol = solve_ivp(rhs, (0., s_star), [A, 0., p0], t_eval=t,
                    method="DOP853", rtol=1e-12, atol=1e-14)
    assert sol.success
    a, h, p = sol.y
    close(p * a**3, p0 * A**3)
    close(h**2, lam / 3 + p**2 / 6 - 1 / a**2)
    assert np.all(h[1:] > 0.) and np.all(h <= .5 * lam * t + 1e-15)
    assert np.max(h) < delta / 2
    e = np.diag([0., a[-2], a[-2], a[-2]])
    dN = covariant_derivative(e, p[-2], h[-2]) / abs(p[-2])
    close(dN.T @ eta @ dN, h[-2]**2 * e.T @ eta @ e)
    assert np.linalg.norm(wedge(p[-2] * n, dN)) > 0
    return np.max(h) / delta


def main():
    ratios = []
    for i in range(128):
        lam = 10.**rng.uniform(-1, 1)
        p0 = (-1.)**i * np.sqrt(lam * rng.uniform(.005, .995))
        A = np.sqrt(6 / (p0**2 + 2 * lam))
        direction_check(lam, A, p0)
        rank_check(A)
        ratios.append(tolerance_check(lam, A, p0, 10.**(-2 * ((i // 2) % 6))))
    print("E1-E7: 128 tilted edges, both momentum signs, rescaling and rank bounds passed")
    print("E8-E9: 128 windows x 2048 pulses, largest sampled H/delta = %.8f" % max(ratios))


if __name__ == "__main__":
    main()
