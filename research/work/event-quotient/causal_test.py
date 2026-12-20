"""Finite checks for B1--9. The path lifting and topology arguments are analytic.

Use Lambda=5/2 and A=P0=1, an interior bounce from v34 B1.
The spatial path follows a great circle of the unit sphere, y4=cos(x).
The independent connection along this plane gives a boost with rapidity
minus the integral of a'(sigma) dx. No new source field is assumed.
"""
from pathlib import Path

import numpy as np
from scipy.integrate import simpson, solve_ivp


def positive_flat(t):
    """exp(-1/t), its derivative, t*exp(-1/t) and its derivative, zero on t<=0."""
    z = np.where(t > 0, t, 1.0)
    f = np.where(t > 0, np.exp(-1.0 / z), 0.0)
    return f, f / (z * z), z * f, (1 + 1 / z) * f


def seam(t, x):
    # c=0.99.  Only x=0 mod 2*pi has a plateau.  No subtraction at the pole.
    c = 0.99
    f, df, _, _ = positive_flat(t)
    _, _, right, dr = positive_flat(t - 1)
    _, _, left, dl = positive_flat(-t)
    u = 2 * c * np.sin(x / 2) ** 2
    return right + u * f - left, dr + u * df + dl, c * np.sin(x) * f


def mother(kind, direction):
    def tangent(a):
        # dx/dsigma and d(lambda)/dsigma. For null paths use |p|=1.
        if kind == 'null':
            return direction / a, a
        if kind == 'fall':
            p = 1.3 * direction
            u = np.sqrt(1 + (p / a) ** 2)
            return p / (a * a * u), 1 / u
        return 0.65 * direction / a, 1.

    def ode(sigma, z):
        a, da, _, _, _, _ = z
        h, affine = tangent(a)
        length = (0.0 if kind == 'null' else np.sqrt(1 - (a*h)**2))
        return da, a * (2.5 - a**-6) / 3, h, affine, length, -da*h

    sol = solve_ivp(ode, (0, 4), [1., 0., 0., 0., 0., 0.],
                    dense_output=True, method='DOP853', max_step=0.025,
                    atol=2e-14, rtol=2e-13)
    assert sol.success
    # Even symmetry of a and rapidity, odd symmetry of remaining coordinates.
    def sample(sigma):
        assert np.max(np.abs(sigma)) <= 4
        z = sol.sol(np.abs(sigma))
        z[[1, 2, 3, 4]] *= np.sign(sigma)
        return z

    return tangent, sample


def lift(t, x0, sample):
    # For a fixed t the gap D(sigma) has a unique zero (B3).
    # On t<=0 the height is already independent of space.
    lo = np.zeros_like(t)
    hi = np.full_like(t, 4.)
    positive = t > 0
    for _ in range(61):
        h = (lo + hi) / 2
        x = x0 + sample(h)[2]
        delta = seam(t, x)[0] - h
        lo = np.where(delta >= 0, h, lo)
        hi = np.where(delta < 0, h, hi)
    h = np.where(positive, (lo + hi) / 2, seam(t, x0)[0])
    if x0 == 0:
        h[(t >= 0) & (t <= 1)] = 0
    return h


def check_case(t, x0, kind, direction, tangent, sample):
    sigma = lift(t, x0, sample)
    z = sample(sigma)
    a, da, x, affine, length, boost = z
    y = x0 + x
    h, ht, hx = seam(t, y)
    assert np.max(np.abs(h - sigma)) < 4e-14
    assert np.max(np.abs(hx) / a) < 0.99
    assert np.min(np.diff(sigma)) >= -1e-14
    assert np.min(a) >= 1 - 1e-13
    assert np.max(np.abs(da**2 - (2.5*a*a/3 - 1 + 1/(6*a**4)))) < 1e-10
    slope, inv_rate = tangent(a)
    base = 1 - hx*slope
    assert np.min(base) > 0.01
    dsdt = ht / base
    dxdt = slope * dsdt
    assert np.all(dsdt >= 0) and np.min(dsdt - np.abs(a*dxdt)) >= -1e-13
    wait = (t > 0.25) & (t < 0.75)
    if x0 == 0:
        assert np.all(dsdt[wait] == 0)
    else:
        assert np.all(dsdt[wait] > 0)
    # Check the lift against a separate finite difference estimate.
    finite = np.gradient(sigma, t, edge_order=2)
    assert np.max(np.abs(dsdt - finite)) < 1e-5
    speed = np.zeros_like(t) if kind == 'null' else np.sqrt(
        np.maximum(0., dsdt**2 - (a*dxdt)**2))
    result = [simpson(f, x=t) for f in (dsdt*inv_rate, speed, -da*dxdt)]
    reference = [f[-1] - f[0] for f in (affine, length, boost)]
    err = np.max(np.abs(np.array(result) - reference))
    assert err < 2e-9, (kind, x0, err)
    if kind == 'null':
        assert abs(result[2] + direction*np.log(a[-1]/a[0])) < 2e-9
    if kind == 'fall':
        # The co-moving rapidity of a freely falling mass is asinh(p/a).
        rapidity = np.arcsinh(1.3*direction/a)
        assert abs(result[2] - rapidity[-1] + rapidity[0]) < 2e-9
        assert abs(result[0] - result[1]) < 2e-9
    return err


def verify():
    text = Path(__file__).with_name('causal-fold.md').read_text('utf8')
    assert text.count('## B') == 9
    assert all(line.count('$') % 2 == 0 for line in text.splitlines())
    t = np.linspace(-3., 2.5, 5501)
    results = []
    for kind in ['null', 'fall', 'constant']:
        for direction in (-1., 1.):
            tangent, sample = mother(kind, direction)
            for x0 in [0., 0.0001, 1.4]:
                results.append(check_case(t, x0, kind, direction, tangent, sample))
    # A strict rule excludes positive-width plateaux, independent of grid resolution.
    u = np.linspace(0.1, 0.9, 81)
    assert np.all(seam(u, 0.)[0] == 0)
    assert np.all(seam(u, 0.0001)[0] > 0)
    print('B: 18 lifted arcs, 5501 times each, flat pole versus immediate restart')
    print('B: max error in length, parameter integral and boost %.2e' % max(results))


if __name__ == '__main__':
    verify()
