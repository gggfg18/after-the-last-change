"""Finite cross-checks for C2-8.  Not a proof of existence or of trace regularity.

Closed FLRW background Lambda=9/4, A=1.  Two linear first spherical harmonics
with a coupled mass matrix, and a spatially uniform interacting pair.  Compare
a regular evolution with integration in three folded labels, one of which has
discontinuous exit and an isolated, non-interior segment of the zero set.
"""
from math import cos, sin, exp, acos
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


M = np.array([[1., .27], [.27, .45]])
D = 1.0
Y0 = np.array([1., 0., 1., .1, -.2, .85, .32, -.41, .11, .6,
               .9, -.2, .1, .3])
OPTS = dict(method="DOP853", rtol=3.e-12, atol=3.e-13, max_step=.04)


def fields(y):
    return y[0], y[1], y[2:6].reshape(2, 2), y[6:10].reshape(2, 2)


def rhs(y):
    a, H, q, p = fields(y)
    # H'=a^-2-P^2/2 with P^2=1.5/a^6. First mode cos(chi)
    # has eigenvalue -3 on the unit three-sphere.
    acc = -3*H*p - 3*q/a**2 - M@q
    u, v = y[10:12], y[12:14]
    dv = -3*H*v - M@u - .7*(u@u)*u
    return np.r_[a*H, a**-2-.75*a**-6, p.ravel(), acc.ravel(), v, dv]


def wform(y):
    a, H, q, p = fields(y)
    return a**3 * (q.T@p - p.T@q)


def bump(r):
    if r < .03:
        # exp(-1/r^2) and its first derivative round to zero here.
        return 0., 0.
    f = exp(-1/r**2)
    return f, 2*f/r**3


def speed(r):
    f, d = bump(r)
    return r*f, f + r*d


def fold(t, z, k):
    # Returns s, s_t and s_chi.  z=cos(chi).
    if t <= 0:
        u, v = speed(-t)
        return -u, v, 0.
    if k <= 1:
        b = 0. if k == 0 else .45 + .20*z
        u, v = speed(t-b)
        return u, v, 0. if k == 0 else .20*v*np.sqrt(1-z*z)
    g, dg = bump(z+.5)
    A = .1*g*(z-.5)**2
    Az = .1*dg*(z-.5)**2 + .2*g*(z-.5)
    f, df = bump(t)
    u, v = speed(t-D)
    return u + A*f, v + A*df, -Az*f*np.sqrt(1-z*z)


def defect(t, z, k):
    # Smooth compactly supported in the interior of the wide zero band.
    if k != 2:
        return 0.
    return 3. * bump(1.-((t-.5)/.38)**2)[0]*bump(1.-((z+.8)/.12)**2)[0]


def evolution():
    ref = [solve_ivp(lambda s, y: rhs(y), (0., end), Y0,
                     dense_output=True, **OPTS) for end in (-2., 2.)]
    assert all(r.success for r in ref)

    def mother(s):
        assert -2. <= s <= 2.
        return ref[int(s >= 0.)].sol(s)

    for s in np.linspace(-1.8, 1.8, 33):
        y = mother(s)
        a, H, _, _ = fields(y)
        assert abs(H*H - (.75-a**-2+.25*a**-6)) < 2.e-10
        assert np.max(np.abs(wform(y)-wform(Y0))) < 2.e-10

    worst, count = 0., 0
    for k in range(3):
        for z in (-.8, -.5, -.25, 0., .5, .75):
            a = brentq(lambda t: fold(t, z, k)[0]+.35, -2., 0.)
            b = brentq(lambda t: fold(t, z, k)[0]-.35, 0., 3.)
            sol = solve_ivp(lambda t, y: fold(t, z, k)[1]*rhs(y), (a, b),
                            mother(-.35), dense_output=True, **OPTS)
            assert sol.success
            for t in np.linspace(a, b, 51):
                s, st, sx = fold(t, z, k)
                assert st >= 0. and abs(sx) < 1.
                y = sol.sol(t)
                worst = max(worst, np.max(np.abs(y-mother(s))),
                            np.max(np.abs(wform(y)-wform(Y0))))
                count += 1
            assert np.max(np.abs(sol.y[:, -1]-mother(.35))) < 2.e-9
    assert worst < 2.e-9
    print("C6-7: 18 label evolutions,", count, "samples, mode/flux error %.3e" % worst)
    return mother


def local_equations(mother):
    # Directly test first-order four-form equations. Suppress S^2 area form.
    def coeff(t, chi, k):
        z, r = cos(chi), sin(chi)
        s, st, sx = fold(t, z, k)
        a, _, q, p = fields(mother(s))
        q, p = q[:, 0], p[:, 0]
        w = np.array([defect(t, z, k), 0.])
        psi, pi0, pi1 = z*q, z*p, r*q/a + w
        # J = A dchi + B dt, up to the common S^2 factor.
        A = r**2 * (pi0*a**3 - pi1*a**2*sx)
        B = -r**2 * pi1*a**2*st
        source = st*a**3*r**2*(M@psi)
        return psi, A, B, source, pi0, pi1, a, st, sx

    h = 2.e-5
    err = 0.
    for k in range(3):
        for z in (-.8, -.5, -.25, 0., .5, .75):
            chi = acos(z)
            for t in (-.8, 0., .3, .5, .65, 1., 1.4, 1.85):
                psi, A, B, src, p, pi, a, st, sx = coeff(t, chi, k)
                tp = coeff(t+h, chi, k)
                tm = coeff(t-h, chi, k)
                xp = coeff(t, chi+h, k)
                xm = coeff(t, chi-h, k)
                pt = (tp[0]-tm[0])/(2*h)
                px = (xp[0]-xm[0])/(2*h)
                div = (tp[1]-tm[1]-xp[2]+xm[2])/(2*h)
                residual = np.r_[pt-st*p, st*(px-p*sx+a*pi), div+src]
                err = max(err, np.max(np.abs(residual)))
    assert err < 1.e-6
    # z=.5: the entire segment is at height zero, but nearby positions
    # have already left it. z=-.8: the zero strip has interior.
    assert fold(.5, .5, 2) == (0., 0., 0.)
    assert all(fold(.5, .5+eps, 2)[0] > 0. for eps in (-1.e-5, 1.e-5))
    assert fold(.5, -.8, 2) == (0., 0., 0.)
    w = defect(.5, -.8, 2)
    assert w > .3
    # C8: the hidden component does not enter J, but its stress costs w^2/2.
    q, p = .31, -.7
    def tau(v):
        return (-q+v)*q + ((-q+v)**2 - p*p)/2
    assert abs(tau(w) - tau(0.) - .5*w*w) < 1.e-14
    print("C2-5, C8: 144 points, first-order residual %.3e, extra source %.6f" %
          (err, .5*w*w))


def finite_separation(mother):
    # Right multiplication by i,j,k yields the standard left-invariant frame.
    rng = np.random.default_rng(652)
    y = rng.normal(size=(64, 4))
    y /= np.linalg.norm(y, axis=1)[:, None]
    def frame(z, h):
        return np.column_stack((-z[:, 1:] @ h,
                                z[:, :1]*h + np.cross(z[:, 1:], h)))
    scales = np.array([1.003, 1., 1/1.003])
    lap = sum(frame(frame(y, h), h)/a**2 for h, a in zip(np.eye(3), scales))
    assert np.max(np.abs(lap + np.sum(scales**-2)*y)) < 1.e-14
    def osc(s, u):
        a, H, _, _ = fields(mother(s))
        return [u[1], -3*H*u[1] - (9+3/a**2)*u[0]]
    sol = solve_ivp(osc, (-.35, 1.25), [1., 0.], dense_output=True, **OPTS)
    assert sol.success
    first_zero = brentq(lambda r: sol.sol(r)[0], -.35, .23)
    seen = 0
    for s in list(np.linspace(-.35, 1.25, 32)) + [first_zero]:
        f, df = sol.sol(s)
        if s == first_zero:
            assert abs(f) < 1.e-9 and abs(df) > .1
        value, momentum = f*y, df*y
        restored = value/f if abs(f) > abs(df) else momentum/df
        assert np.max(np.abs(restored - y)) < 1.e-14
        seen += len(y)
    print("C7: anisotropic first harmonics and", seen,
          "point recoveries including a mode zero")


if __name__ == "__main__":
    solution = evolution()
    local_equations(solution)
    finite_separation(solution)
