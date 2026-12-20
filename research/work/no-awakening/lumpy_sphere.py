"""Finite checks for C1-C8. No inverse EOS interpolation or file output."""
from math import cos, cosh, exp, log, pi, sin, sinh, sqrt, tanh

import numpy as np
from scipy.integrate import quad


def profile(lam, w):
    """C1 fields in the height chart. Accepts complex w for differentiation."""
    z = np.sqrt(w)
    u, v = np.sqrt(lam), np.sqrt(2 * lam)
    f, y = np.cosh(u*z), np.cosh(v*z)
    df, dy = u*np.sinh(u*z), v*np.sinh(v*z)
    lapse = y/f
    dn = (dy - lapse*df)/f
    ddn = lam*lapse - 2*dn*df/f
    lap = f**2*((1-w)*ddn-3*z*dn)-f*df*(1-w)*dn
    rho = 3*f*f+2*f*((1-w)*lam*f-3*z*df)-3*(1-w)*df**2-1.5
    pressure = (2*lap/lapse-rho+3)/3
    volume = 2/(lapse*(rho+pressure))
    return np.array((lapse, rho, pressure, volume, volume*rho))


def radial_components(lam, x):
    """Direct independent Einstein tensor using h=dr^2+R(r)^2 dOmega^2."""
    z, s = cos(x), sin(x)
    u, v = sqrt(lam), sqrt(2*lam)
    f, y = cosh(u*z), cosh(v*z)
    fx, yx = -s*u*sinh(u*z), -s*v*sinh(v*z)
    fxx = lam*s*s*f-z*u*sinh(u*z)
    yxx = 2*lam*s*s*y-z*v*sinh(v*z)
    n = y/f
    nr = yx-n*fx
    nrr = f*(yxx-n*fxx)-nr*fx
    r = s/f
    dr = z-s*fx/f
    ddr = -s*f-z*fx-s*fxx+s*fx**2/f
    curv = (1-dr**2)/r**2
    density = curv-2*ddr/r-1.5
    radial = -curv+2*dr*nr/(r*n)+1.5
    transverse = ddr/r+dr*nr/(r*n)+nrr/n+1.5
    return density, radial, transverse


def matter(lam):
    x = np.linspace(.02, pi-.02, 127)
    radial = np.array([radial_components(lam, t) for t in x])
    _, r, p, _, _ = profile(lam, np.cos(x)**2)
    assert np.max(np.abs(radial - np.column_stack((r, p, p)))) < 3.e-11
    w = np.linspace(0, 1, 257)
    n, rho, p, vol, e0 = profile(lam, w)
    nw, rw, pw, vw, ew = profile(lam, w+1.e-18j).imag/1.e-18
    assert np.all((rho >= 1.1) & (rho <= 1.701) & (p >= .39) & (p <= .501))
    assert np.all(-rw >= 5*lam-1.e-13) and np.all(-rw <= 6*lam)
    assert np.all(nw/n >= 13*lam/30) and np.all(nw/n <= lam/2+1.e-13)
    assert np.all(vw > 0)
    assert np.max(np.abs(pw+(rho+p)*nw/n)) < 1.e-13
    assert np.max(np.abs(ew/vw+p)) < 3.e-13
    sound2 = pw/rw
    assert np.all((sound2 > .1) & (sound2 <= .22+1.e-13))
    temp = (e0+p*vol)/2
    assert np.max(np.abs(n*temp-1)) < 2.e-15
    assert np.max(np.abs(n*(e0+p*vol)-2)) < 4.e-15
    kappa = .7
    stiffness = -pw/vw
    for i, m in enumerate(stiffness):
        v = vol[i]
        hessian = np.array([[m, -m*v/2, 0], [-m*v/2, kappa+m*v*v/4, 0],
                            [0, 0, 2*temp[i]]])
        assert np.linalg.eigvalsh(hessian)[0] > 0
    # Evaluate the supporting-plane remainder at physical EOS points.
    a = np.roll(vol, 31)
    for sig in (-.02, 0., .03):
        for q in (0., .01):
            eta = sig+q*q
            shifted_v = a*(1+eta/2)
            shifted_e = np.roll(e0, 31)*(1+eta/2)+kappa*eta**2/2
            diff = shifted_e-e0+p*(shifted_v-vol)-sig*temp
            assert np.all(diff > .02*((shifted_v-vol)**2+sig**2+q*q))
    for s in (-100., -5., -.5, -.05):
        q = np.exp(-4+1/(s*n))
        dq = -q/(n*s)**2
        assert np.max(np.abs(dq+q*(np.log(1/q)-4)**2)) < 1.e-15
        assert np.all(-2*q*dq > 0)
        assert np.max(np.abs(temp*(-2*q*dq)+(2*q*temp)*dq)) < 1.e-15
    print(f"C1-C6 lambda={lam:.2f} rho=[{rho.min():.7f},{rho.max():.7f}] "
          f"P=[{p.min():.7f},{p.max():.7f}] sound^2=[{sound2.min():.7f},{sound2.max():.7f}]")


def geometry(lam):
    u, v = sqrt(lam), sqrt(2*lam)
    f = lambda r: cosh(u*cos(r))
    n = lambda r: cosh(v*cos(r))/f(r)
    m = n(0.)
    lip = m*(20/19)*lam/2
    c = 30*m/(13*u)
    def integ(fun, hi):
        return quad(fun, 0., hi, epsabs=3.e-11, epsrel=1.e-9, limit=130)[0]

    for x in (.32, .85, 1.33, pi/2):
        if x < pi/2:
            slope = (v*tanh(v*cos(x))-u*tanh(u*cos(x)))*n(x)*sin(x)
            for duration in (.01, .1, .3):
                # A timelike trial arc that lingers slightly closer to the pole.
                speed = .4*slope*n(x)*f(x)**2*duration
                def rate(t):
                    r = x-speed*(duration-t)
                    return sqrt(n(r)**2-(speed/f(r))**2)
                gain = integ(rate, duration)-n(x)*duration
                assert 0 < gain <= m*lip**2*duration**3/6+1.e-14

        dist = integ(lambda r: sqrt((m/n(r))**2-1)/f(r), x)
        assert dist <= c*(m-n(x))+1.e-13
        gaps = []
        for delta in (1.e-2*lam, 1.e-3*lam, 1.e-4*lam, 1.e-5*lam):
            k = m+delta
            speed = lambda r: n(r)*sqrt(1-(n(r)/k)**2)
            duration = integ(lambda r: 1/(speed(r)*f(r)), x)
            proper = integ(lambda r: n(r)**2/(k*speed(r)*f(r)), x)
            weighted = integ(lambda r: sqrt((k/n(r))**2-1)/f(r), x)
            assert abs(weighted-(k*duration-proper)) < 1.e-9
            cost = m*duration-proper
            assert cost >= dist*(1-exp(-duration/c))-1.e-10
            gaps.append(abs(cost-dist))
        assert np.all(np.diff(gaps)<0) and gaps[-1] < .001*dist
        # A small radius segment compared with the whole-sphere maximum.
        for t in np.linspace(0., x, 33):
            assert sqrt(max(0., (m/n(t))**2-1)) <= m*u*sin(t)+1.e-12
    print(f"C7-C8 lambda={lam:.2f} N_max={m:.8f}, "
          f"pole-equator deficit={dist:.8f}, exponential time bound={c:.7f}")


if __name__ == "__main__":
    for choice in (.01, .04, .10):
        matter(choice)
        geometry(choice)
    print("381 Einstein profiles, 771 thermodynamic data, 27 short and 48 long arcs passed.")
