"""Offline numerical checks for the logarithmic pressure example.

Only the Python standard library is used. Decimal differences test partial
derivatives before imposing V=1+u^2. The asymptotic tests work in log time
to avoid subtracting nearly equal powers of V. These are checks on finite
samples, not proofs of the modulus or convergence of an improper integral.
"""

from decimal import Decimal as D, localcontext
from math import exp, expm1, fsum, hypot, log, log1p, sqrt


def parameters(u, p):
    ell = 1 + (1 + 1 / u).ln()
    a = 2 - p / (2 * (1 + u) * ell)
    return ell, a


def potential(v, u, p):
    ell, a = parameters(u, p)
    y = (v - 1) / u**2 - 1
    return u**4 * ell**p * ((1 + a*y)**2 + y**2).sqrt()


def psi(x):
    return x / (100 * (1 + x))


def energy(v, u, p):
    # The z=sigma=0 slice of the full equation of state.
    return D('1.5') * v**(-D(1)/3) + psi(potential(v, u, p))


def branch(u, p):
    # Direct prescription from the constraint, *before* simplification.
    v = 1 + u**2
    b = v**(D(1)/3)
    excess = energy(v, u, p) - D('1.5') + (v-1)/2
    residual = (b-1)**2 * (b+2)
    du = (3*v*(excess + residual)).sqrt() / (2*u)
    return du, 2*u*du/(3*v), energy(v, u, p)/v


def close(x, y):
    assert abs(x-y) <= D('1e-35') * max(D(1), abs(x), abs(y)), (x, y)


def check_derivatives():
    cases = 0
    with localcontext() as ctx:
        ctx.prec = 135
        for p in map(D, ('2', '2.001', '2.5', '3')):
            for u in map(D, ('1e-8', '1e-4', '.01', '.1', '.5', '1', '2', '10', '1e4')):
                ell, a = parameters(u, p)
                v = 1 + u*u
                b = v**(D(1)/3)
                dv, step = D('1e-23')*u**2, D('1e-23')*u
                up, un = potential(v+dv, u, p), potential(v-dv, u, p)
                base = potential(v, u, p)
                close(base, u**4 * ell**p)
                close((up-un)/(2*dv), a*u*u*ell**p)
                close((up+un-2*base)/dv**2, ell**p)
                # u is varied with V *fixed*, not along the branch.
                close((potential(v, u+step, p)-potential(v, u-step, p))/(2*step*base/u), D(0))
                ep, en = energy(v+dv, u, p), energy(v-dv, u, p)
                pressure = (en-ep)/(2*dv)
                correction = a*u*u*ell**p / (100*(1+base)**2)
                close(pressure, D('.5')/b**4-correction)
                curv = D(2)/(3*b**7) + ell**p/(100*(1+base)**2)
                curv -= 2*(a*u*u*ell**p)**2/(100*(1+base)**3)
                close((ep+en-2*energy(v, u, p))/dv**2, curv)
                du, h, rho = branch(u, p)
                _, hp, rp = branch(u+step, p)
                _, hn, rn = branch(u-step, p)
                close(rho, 3*(h*h+1/b**2)-D('1.5'))
                close((hp-hn)*du/(2*step), 1/b**2-(rho+pressure)/2)
                close((rp-rn)*du/(2*step), -3*h*(rho+pressure))
                assert 0 < pressure < rho and 0 < correction*b**4 < D('.25')
                assert energy(v, u, p)-D('1.5')+(v-1)/2 > 0
                cases += 1
    return cases


def correction(delta, u, p):
    """Derivative of psi(U) in V, avoiding delta/u**2 for tiny u."""
    if u == 0:
        return 0.
    ell = 1+log1p(1/u)
    a = 2-p/(2*(1+u)*ell)
    y = delta-u*u
    t = u*u+a*y
    norm = hypot(t, y)
    m = u*u*ell**p
    return m*((a*t+y)/norm)/(100*(1+m*norm)**2)


def modulus_ratio(delta, r, u, p):
    # Same (u,z,sigma), two volumes 1+delta and 1+delta+r.
    v = 1+delta
    base = -.5*v**(-4/3)*expm1(-4/3*log1p(r/v))
    shift = correction(delta+r, u, p)-correction(delta, u, p)
    return (base+shift)/(r*(1-log(r))**p)


def check_modulus():
    cases = 0
    for p in (2., 2.001, 2.5, 3.):
        for k in range(3, 45):
            r = 2.**(-k)
            for u in (0., r, sqrt(r)/4, sqrt(r), 2*sqrt(r), .25, .5, 1.):
                for d in (-.25, -r, 0., r, .125, u*u-r/2):
                    if -.25 <= d <= .25-r:
                        assert abs(modulus_ratio(d, r, u, p)) <= 5
                        cases += 1
        # A matching lower scale when V goes from 1 to 1+u^2.
        u = exp(-320.)
        c = (2+3/sqrt(2))/(100*2**p)
        assert abs(modulus_ratio(0., u*u, u, p)/c-1) < .01
    return cases


def relative_speed(x, p):
    """f(u)/u for x=ln(1/u). For x>746, u rounds to 0 only in smooth factors."""
    u = exp(-x)
    ell = 1+x+log1p(u) if x >= 0 else 1+log1p(1/u)
    v = 1+u*u
    b = v**(1/3)
    # (B0+R)/u^4 = 1.5*((b^2-1)/u^2)^2/b, even at tiny u.
    regular = 1.5*((b+1)/(b*b+b+1))**2/b
    extra = ell**p/(100*(1+u**4*ell**p))
    return .5*sqrt(3*v*(regular+extra))


def check_osgood():
    # Integrate du/f(u) over log shells [N,2N] with Simpson's rule.
    n = 1024
    shells = 0
    for p in (2., 2.001, 2.5, 3.):
        last = None
        for start in (2**16, 2**17, 2**18):
            step = start/n
            def term(j):
                w = 1 if j in (0, n) else (4 if j%2 else 2)
                return w/relative_speed(start+step*j, p)
            block = step/3*fsum(term(j) for j in range(n+1))
            power = 1-p/2
            integral = log(2) if power == 0 else expm1(power*log(2))/power
            predicted = 20/sqrt(3)*start**power*integral
            assert abs(block/predicted-1) < 3e-5
            if last is not None:
                assert abs(block/last-2**power) < 2e-5
            last = block
            shells += 1
        x = 1e6
        assert abs(relative_speed(x, p)/(sqrt(3)/20*(1+x)**(p/2))-1) < 1e-9
        assert abs(relative_speed(-40, p)-3/sqrt(8)) < 1e-10
    return shells


if __name__ == '__main__':
    print("Decimal derivative, Friedmann, entropy-conserving flow and DEC checks:", check_derivatives())
    print("Pressure modulus pairs:", check_modulus())
    print("Osgood log shells, including p=2 and p=2.001:", check_osgood())
