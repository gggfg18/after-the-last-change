"""E1-E8 finite checks. No files are read or written. Samples do not certify
the uniform compact-neighbourhood estimates, which are proved in the text.
"""
from functools import lru_cache
from math import cosh, exp, log, sinh, sqrt

import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq


LAM, KAPPA, K, EPS = .10, .70, 4., 1.e-8
U, B = sqrt(LAM), sqrt(2*LAM)
QMAX = exp(-K)


def moment(q):
    if q <= 0:
        return 1., 0., 0.
    ell = -log(q)-K
    r = EPS*exp(-ell*ell)
    return 1+r, -2*ell**3*r, r*(4*ell**6-6*ell**4)


@lru_cache(None)
def profile(a):
    def rhs(z, y):
        f, df, y1, dy1 = y
        g = LAM/cosh(U*z)
        return (df, g*f*f, dy1, 2*g*f*y1)
    traj = solve_ivp(rhs, (0., 1.), [a, 0., 1., 0.], method="DOP853",
                     rtol=2.e-13, atol=2.e-14, max_step=.075, dense_output=True)
    assert traj.success
    return traj.sol


@lru_cache(None)
def reference(z):
    f, y = cosh(U*z), cosh(B*z)
    df, dy = U*sinh(U*z), B*sinh(B*z)
    n = y/f
    dn = (dy-df*n)/f
    ddn = LAM*n-2*df*dn/f
    lap = f*f*((1-z*z)*ddn-3*z*dn)-f*df*(1-z*z)*dn
    rho = 3*f*f-6*z*f*df+LAM*(1-z*z)*(3-f*f)-1.5
    p = (2*lap/n-rho+3)/3
    return f, y, rho, p, 2/(n*(rho+p))


def volume(z, q):
    f0, _, _, _, v0 = reference(z)
    f = profile(moment(q)[0])(z)[0]
    return v0*(f0/f)**3


def field(z, q):
    a, da, dda = moment(q)
    f0, _, _, _, v0 = reference(z)
    f, df, y, dy = profile(a)(z)
    n = y/f
    ddf = LAM*f*f/f0
    ddy = 2*LAM*f*y/f0
    s = 1-z*z
    lf, ly = s*ddf-3*z*df, s*ddy-3*z*dy
    r = 3*f*f+2*f*lf-3*s*df*df-1.5
    ra = 6*f*y+2*(y*lf+f*ly)-6*s*df*dy
    rho = r+3*da*da
    p = (ra+6*dda)/(3*n)-rho
    vol = v0*(f0/f)**3
    eta = n*(rho+p)*vol-2
    # Independent timelike Ricci equation.
    dn = (dy-df*n)/f
    ddn = (ddy-ddf*n-2*dn*df)/f
    lap = f*f*(s*ddn-3*z*dn)-s*f*df*dn
    ruu = lap/n-3*(da*da-dda/n)
    assert abs(ruu-((rho+3*p)/2-1.5)) < 2.e-12
    assert abs(ddy/y-2*ddf/f) < 2.e-14
    assert 0 < p < rho and 1.e-2 < n
    return np.array([f, n, rho, p, vol, eta])


@lru_cache(None)
def base(v, eta):
    scale = 1+eta/2
    x = v/scale
    z = brentq(lambda u: reference(u)[-1]-x, 0., 1., xtol=2.e-15)
    _, _, rho, p, _ = reference(z)
    return v*rho+KAPPA*eta**2/2, x*(rho+p)/2+KAPPA*eta


@lru_cache(None)
def correction(v, q):
    if q <= 0:
        return 0., 0.
    z = brentq(lambda u: volume(u, q)-v, 0., 1., xtol=2.e-15)
    _, n, r, _, _, eta = field(z, q)
    e, temp = base(v, eta)
    b = 1/n-temp
    return v*r-e-b*eta, b


def energy(x):
    v, sigma, q = x
    eta = sigma+q*q
    r, b = correction(v, q)
    return base(v, eta)[0]+r+b*eta


def thermo(z, q):
    _, n, r, p, vol, eta = field(z, q)
    x = np.array([vol, eta-q**2, q])
    e = energy(x)
    assert abs(e/vol-r) < 3.e-13
    steps = np.array([4.e-5, 4.e-5, 1.e-5])
    basis = np.diag(steps)
    grad = np.zeros(3)
    hes = np.zeros((3, 3))
    for i, u in enumerate(basis):
        b, c = energy(x+u), energy(x-u)
        grad[i] = (b-c)/(2*steps[i])
        hes[i, i] = (b+c-2*e)/steps[i]**2
        for j in range(i):
            d = basis[j]
            mixed = energy(x+u+d)+energy(x-u-d)-energy(x+u-d)-energy(x-u+d)
            hes[i, j] = hes[j, i] = mixed/(4*steps[i]*steps[j])
    assert abs(grad[0]+p) < 2.e-8 and abs(n*grad[1]-1) < 2.e-8
    assert abs(n*(e+p*vol-x[1]*grad[1])-(2+q*q)) < 2.e-8
    if q > 0:
        assert grad[2] > q
    assert 0 < vol*hes[0, 0]/(r+p) < 1
    assert np.min(np.linalg.eigvalsh(hes)) > .03
    # Differences at fixed reference z are real variations in all variables.
    x0 = np.array([reference(z)[-1], 0., 0.])
    _, n0, _, p0, _, _ = field(z, 0.)
    support = energy(x)-energy(x0)+p0*(vol-x0[0])-x[1]/n0
    assert support >= .01*sum((x-x0)**2)-5.e-14
    if 0 < q < QMAX:
        step = q*1.e-3
        f1, f2 = field(z, q+step), field(z, q-step)
        etaq = (f1[-1]-f2[-1])/(2*step)
        assert etaq-2*q < -q
        assert abs((etaq-2*q)*grad[1]+grad[2]) < 8.e-8
        dq = -q*(-log(q)-K)**2/n
        assert (etaq-2*q)*dq > 0


def check():
    for z in np.linspace(0., 1., 31):
        f0, y0, r0, p0, v0 = reference(z)
        f, n, rho, p, v, eta = field(z, 0.)
        assert max(abs(f-f0), abs(n-y0/f0), abs(rho-r0),
                   abs(p-p0), abs(v-v0), abs(eta)) < 2.e-13
    # The parameter derivative F_A is separately differenced here.
    h = 5.e-5
    for z in np.linspace(0., 1., 21):
        y = (profile(1+h)(z)[0]-profile(1-h)(z)[0])/(2*h)
        assert abs(y-reference(z)[1]) < 1.e-9
    print("E1: terminal metric and stress at 31 latitudes, 21 lapse derivatives passed")

    for q in [0.]+[exp(-K-ell) for ell in (0., .2, .7, 1., 1.6, 2.2, 3., 4.)]:
        for z in (.2, .4, .67, .9):
            f, n, rho, p, v, eta = field(z, q)
            h = 2.e-5
            dz = (field(z+h, q)-field(z-h, q))/(2*h)
            refz = (field(z+h, 0.)-field(z-h, 0.))/(2*h)
            assert abs(dz[3]+(rho+p)*dz[1]/n) < 2.e-9
            assert abs(dz[2]-refz[2]*(f/reference(z)[0])**3) < 2.e-9
            assert abs(dz[5]-n*(v*dz[2]+(rho+p)*dz[4])) < 2.e-9
            assert abs(v*f**3-reference(z)[-1]*reference(z)[0]**3) < 1.e-13
            thermo(z, q)
    print("E2-E6: 36 inhomogeneous states passed Ricci, Euler, density, particle,")
    print("          inverse EOS, thermodynamic derivatives, entropy and Hessian checks")
    for z in (0., .5, 1.):
        q = exp(-K-1)
        f, n, r, p, v, eta = field(z, q)
        past = field(z, QMAX)
        future = field(z, 0.)
        assert past[0] > f > future[0] and past[2] > r > future[2]
        print(f"E7 z={z:.1f} past-minus-terminal density={past[2]-future[2]:.8e}")
    val = quad(lambda x:2*x*exp(-x*x), 0., np.inf, epsabs=1.e-13)[0]
    assert abs(val-1)<1.e-12
    print(f"E8: total integral of |A'|/epsilon={val:.12f}")


if __name__ == "__main__":
    check()
