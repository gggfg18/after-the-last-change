"""Algebra checks for B2--B9, with no numerical evolution or existence assumptions."""
import numpy as np

rng = np.random.default_rng(240921)


def approx(a, b, atol=3e-10):
    assert np.allclose(a, b, rtol=atol, atol=atol), (a, b)


def sym(x):
    return (x + x.T) / 2


def norm_cov(v, h):
    return (v @ np.linalg.solve(h, v)) ** .5


def rev(g, z):
    return z - .5 * g * np.trace(np.linalg.solve(g, z))


def stationary_frame():
    n = rng.uniform(.4, 1.8)
    a = rng.normal(size=(3, 3))
    h = a.T @ a + np.eye(3)
    theta, tilt = rng.normal(size=(2, 3))
    theta *= rng.uniform(.1, .85) / (n * norm_cov(theta, h))
    tilt *= rng.uniform(.1, .85) / (n * norm_cov(tilt, h))
    grad = theta + tilt
    g = np.zeros((4, 4))
    g[1:, 1:] = h
    g -= n**2 * np.outer(np.r_[1., -theta], np.r_[1., -theta])
    transform = np.eye(4)
    transform[0, 1:] = grad
    gt = transform.T @ g @ transform
    gi = np.linalg.inv(gt)
    approx(gi[0, 0], norm_cov(tilt, h)**2 - n**-2)
    assert gi[0, 0] < 0
    assert np.linalg.eigvalsh(gt[1:, 1:])[0] > 0
    assert np.linalg.eigvalsh(gi[1:, 1:])[0] > 0
    assert norm_cov(grad, h) <= norm_cov(theta, h) + 1 / n
    dx = rng.normal(size=3)
    dx /= (dx @ h @ dx)**.5
    vel = dx * n / (1 + n * (theta @ dx))
    null = np.r_[1, vel]
    approx(null @ g @ null, 0)
    assert (vel @ h @ vel)**.5 <= n / (1 - n * norm_cov(theta, h))
    return gt


def check_symbol(g):
    gi = np.linalg.inv(g)
    # Arbitrary jets of the difference at a point where its zeroth jet is zero.
    # hess[c,d,a,b] has both symmetries required of second partial derivatives.
    q = rng.normal(size=(4, 4, 4, 4))
    q = (q + q.swapaxes(0, 1)) / 2
    q = (q + q.swapaxes(2, 3)) / 2
    dgamma = np.einsum("bc,ebca->ea", gi, q)
    dgamma -= .5 * np.einsum("bc,eabc->ea", gi, q)
    wave = np.einsum("cd,cdab->ab", gi, q)
    ric = .5 * (
        np.einsum("cd,cadb->ab", gi, q)
        + np.einsum("cd,cbda->ab", gi, q)
        - np.einsum("cd,abcd->ab", gi, q)
        - wave
    )
    approx(ric - sym(dgamma), -.5 * wave)
    # At vanishing value and vanishing tangential first jets, check the missing normal block.
    dt = np.zeros((4, 4))
    dt[0] = rng.normal(size=4)
    dt[:, 0] = dt[0]
    cc = gi[0] @ dt
    cc[0] -= .5 * np.trace(gi @ dt)
    approx(cc[0], .5 * gi[0, 0] * dt[0, 0])
    approx(cc[1:], gi[0, 0] * dt[0, 1:])
    source = sym(rng.normal(size=(4, 4)))
    approx(rev(g, rev(g, source)), source)
    approx(-2 * np.sum(dt * (-2 * rev(g, source))), np.sum(dt * (4 * rev(g, source))))


def check_multiplier(t):
    # Exact periodic Fourier quadrature for a manufactured scalar component in one space dimension.
    x = np.arange(128) * (2*np.pi/128)
    s, c = np.sin, np.cos
    u = s(2*x + 3*t) + .7*c(4*x - t)
    ux = 2*c(2*x + 3*t) - 2.8*s(4*x - t)
    ut = 3*c(2*x + 3*t) + .7*s(4*x - t)
    uxx = -4*s(2*x + 3*t) - 11.2*c(4*x - t)
    utt = -9*s(2*x + 3*t) - .7*c(4*x - t)
    utx = -6*s(2*x + 3*t) + 2.8*c(4*x - t)
    a, b, d = -1 + .2*c(2*x+t), .2*s(4*x+2*t), 1 + .3*s(2*x-t)
    at, bx = -.2*s(2*x+t), .8*c(4*x+2*t)
    dt, dx = -.3*c(2*x-t), .6*c(2*x-t)
    wave = a*utt + 2*b*utx + d*uxx
    direct = np.mean(-at*ut**2 - 2*a*ut*utt + dt*ux**2 + 2*d*ux*utx + 2*u*ut)
    lower = np.mean(-(at+2*bx)*ut**2 + dt*ux**2 - 2*dx*ut*ux + 2*u*ut)
    signed = np.mean(-2*ut*wave)
    approx(direct, lower+signed)
    return signed


def check_mixed(p):
    f, z2 = np.exp(rng.uniform(-280, -2, size=(2, 320)))
    y = z2 + f
    mod = lambda w: w * np.log(np.e / w)**(p/2)
    product = (z2*f)**.5 * np.log(np.e/f)**(p/2)
    assert (product <= 2 * mod(y)).all()
    assert np.mean(mod(y)) <= mod(np.mean(y)) + 1.e-15


if __name__ == "__main__":
    for _ in range(128):
        check_symbol(stationary_frame())
    charges = [check_multiplier(t) for t in np.linspace(0, 2*np.pi, 36, endpoint=False)]
    assert min(charges) < -.05 and max(charges) > .05
    for p in np.linspace(0, 2, 41):
        check_mixed(p)
    print("B2-B4, B9: 128 tilted stationary frames, symbol, conormal and signed trace checks")
    print("B4: 36 periodic multiplier identities, both signs of stress work")
    print("B5: 41 exponents, 13120 nonnegative mixed estimates and Jensen tests")
