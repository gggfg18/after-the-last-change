"""Static unit S^3; compare a compact source/detector integral with KG modes.

X'(0)=+f, other data zero; reverse all three outputs for the other sign.
f,g are radial C-infinity bumps of integral 1 in the S^3 volume measure.
The tests compare classical responses (also the coherent means), not noise,
quantum state preparation, or the semiclassical Einstein equations.
"""
from fractions import Fraction
from math import comb, factorial

import numpy as np
from scipy.special import iv, jv, roots_legendre


PI = np.pi
D, A, B = 0.4, 0.1, 0.1  # centre separation, source and receiver radii
LO, HI = D - A - B, D + A + B
MASS2 = np.array([[1., -1., 0.], [-1., 2., -1.], [0., -1., 1.]])
TIMES = np.array([0., .15, .25, .30, .40, .50, .55, .60, .65, .70, .80, .90, .99])


def bump(r, a):
    # A quadrature node within a rounding unit of the edge can hit it exactly.
    gap = 1 - (r/a)**2
    log_b = np.full_like(gap, -np.inf)
    np.divide(-1., gap, out=log_b, where=gap > 0)
    return np.exp(log_b)


def rule(n):
    x, w = roots_legendre(n)
    return (1 + x)/2, w/2


def norm(a, x, w):
    return 4*PI*a * (w @ (bump(a*x, a) * np.sin(a*x)**2))


def spectrum(a, n, x, w):
    r = a*x
    den = norm(a, x, w)
    # Zonal multiplier relative to sin(n r)/(n sin r), n=1,2,...
    return (4*PI*a/den) * (np.sin(np.outer(n, r)) @
                           (w*bump(r, a)*np.sin(r))) / n


def harmonic(times, count=4096, order=512):
    """Use the original three-node matrix rather than tail coefficients."""
    n = np.arange(1., count + 1)
    x, w = rule(order)
    h = spectrum(A, n, x, w)
    k = h if A == B else spectrum(B, n, x, w)
    assert abs(h[0] - 1) < 1e-12 and abs(k[0] - 1) < 1e-12
    kernel = n*np.sin(n*D)/(2*PI**2*np.sin(D)) * h*k
    eig, U = np.linalg.eigh(MASS2)
    assert np.allclose(eig, [0., 1., 3.], atol=1e-14, rtol=0)
    eig[0] = 0.
    omega = np.sqrt(n[None, :]**2 - 1 + eig[:, None])
    t = np.asarray(times)[:, None, None]
    # Keep the n=1, m^2=0 mode with sin(omega*t)/omega=t.
    modes = (t * np.sinc(t*omega/PI)) @ kernel
    return (modes * U[0]) @ U.T


def tails(v):
    """Analytic functions of v=t^2-r^2 including their v derivatives."""
    s = np.sqrt(v)
    z = np.sqrt(2*v)
    a, b = np.full_like(s, .5), np.full_like(z, .5)
    da, db = np.full_like(s, 1/16), np.full_like(z, -1/8)
    np.divide(iv(1, s), s, out=a, where=s > 0)
    np.divide(jv(1, z), z, out=b, where=z > 0)
    np.divide(iv(2, s), 2*v, out=da, where=s > 0)
    np.divide(-jv(2, z), 2*v, out=db, where=z > 0)
    return np.stack([a+2*b, a-b, da+2*db, da-db], axis=-1)/3


def ratio_certificate():
    """All s<pi. Write x=s^2/2, B=J_1(sqrt(2)s)/(sqrt(2)s), ' = d/d(s^2).

    In the series for -B', B/8-B', B+1/8 the first omitted index is 6.
    From this positive term onward all three series alternate with decreasing
    magnitudes for x<=5. Check the strict lower polynomial bounds on [0,5]
    via the minimum coefficients of their degree-five Bernstein expansions.
    """
    assert PI**2/2 < 5
    rows = []
    for k in range(6):
        f = factorial(k)*factorial(k+2)
        rows.append((Fraction(1, 4*f), Fraction(k+6, 16*f),
                     Fraction(k+2, 2*f) + Fraction(k == 0, 8)))
    minima = []
    for coefficients in zip(*rows):
        bounds = [sum(coefficients[k]*(-5)**k*Fraction(comb(j,k),comb(5,k))
                      for k in range(j+1)) for j in range(6)]
        minima.append(min(bounds))
    assert minima == [Fraction(181,16128), Fraction(1831,387072), Fraction(505,6912)]


def angular(times, order=64):
    """Integrate over the two balls in real space, including the front.

    For radius r between emission and reception points, the joint density
    is 4*pi^2*sin(r)/sin(D) times (F*G)(r-D), where
    F(u)=integral_{|u|}^A f(rho) sin(rho) d rho, zero outside [-A,A].
    This follows by integrating the polar cosine at each ball.  Multiplying
    by the interior r/(4*pi*sin r) or the direct cone distribution cancels
    the sin(r).  No wraparound is possible for the chosen slab.
    """
    assert LO > 0 and HI < PI and max(times) < PI and min(times) >= 0
    x, w = rule(order)
    nf, ng = norm(A, x, w), norm(B, x, w)

    def primitive(u, a, normal):
        start = np.abs(u)[..., None]
        r = start + (a-start)*x
        return (a-np.abs(u)) * ((bump(r, a)*np.sin(r)) @ w) / normal

    def conv(r):
        q = np.asarray(r) - D
        left, right = np.maximum(-A, q-B), np.minimum(A, q+B)
        u = left[..., None] + (right-left)[..., None]*x
        g = primitive(q[..., None]-u, B, ng)
        return (right-left)*((primitive(u, A, nf)*g) @ w)

    def integrate(end):
        # Split at all changes in convolution limits.
        joins = {D-abs(A-B), D+abs(A-B)}
        nodes = [LO] + sorted(s for s in joins if LO < s < end) + [end]
        r = np.concatenate([l+(h-l)*x for l, h in zip(nodes, nodes[1:])])
        weights = np.concatenate([(h-l)*w for l, h in zip(nodes, nodes[1:])])
        return r, weights*conv(r)

    full = integrate(HI)
    assert abs(4*PI**2/np.sin(D) * (full[1] @ np.sin(full[0])) - 1) < 3e-11
    values = []
    for t in times:
        if t <= LO:
            values.append([0., 0., 0.])
            continue
        r, dw = full if t >= HI else integrate(t)
        y, z, dy, dz = PI/np.sin(D) * ((dw*r) @ tails(t*t-r*r))
        # X-Z propagates by the conformal Huygens equation alone.
        direct = PI/np.sin(D)*conv(t) if LO < t < HI else 0.
        if t > HI:
            assert y > 0 and z > 0 and dz*y > z*dy
            if t <= 1:
                assert dy < 0 < dz
        values.append([z+direct, y, z])
    return np.array(values)


def main():
    assert LO > 0 and HI < 1
    ratio_certificate()
    y, z, dy, dz = tails(np.linspace(0, 1, 10001)).T
    assert (y > 0).all() and (z[1:] > 0).all() and z[0] == 0.
    assert (dy < 0).all() and (dz > 0).all()
    # Uniform temporal samples are checks, not a proof of monotonicity.
    ts = np.unique(np.r_[TIMES, np.linspace(HI + .0001, .9999, 81),
                          np.linspace(1, PI-.0001, 43)])
    direct = angular(ts)
    low = angular(TIMES, 48)
    high = harmonic(ts)
    small = harmonic(TIMES, 2048, 384)
    ix = np.searchsorted(ts, TIMES)
    assert np.max(np.abs(low-direct[ix])) < 3e-10
    assert np.max(np.abs(small-high[ix])) < 3e-10
    err = np.max(np.abs(direct-high), axis=0)
    assert np.max(err) < 3e-10, err
    assert np.max(np.abs(high[ts < LO])) < 3e-11
    later = ts > HI
    for arr in (direct, high):
        X, Y, Z = arr[later].T
        assert np.max(np.abs(X-Z)) < 3e-10
        assert np.all(np.diff(Y[ts[later] <= 1]) < 0) and np.all(np.diff(Z) > 0)
        assert np.any(np.diff(Y) > 0)  # Y itself need not remain monotone.
        assert np.all(np.diff(Z/Y) > 0)
    print('Two L1 unit bumps: D=%.3f, A=%.3f, B=%.3f; r in [%.3f,%.3f]' %
          (D, A, B, LO, HI))
    print('t,X,Y,Z,Z_over_Y')
    for t, (u, v, z0) in zip(TIMES, direct[ix]):
        ratio = f'{z0/v:.10f}' if v > 0 else ''
        print(f'{t:.3f},{u:.12f},{v:.12f},{z0:.12f},{ratio}')
    print('Checked 2048/4096 modes, 48/64-node angular integration, '
          'including zero mode, front and post-front; max disagreement < 3e-10.')


if __name__ == '__main__':
    main()
