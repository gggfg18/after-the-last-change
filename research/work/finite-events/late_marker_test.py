"""Chapter B. Independent proper-time integration vs. regular endpoint at x=0.

These are finite floating-point diagnostics. The existence, exact zeros and
rates in the manuscript use the equations, not rounded values from this file.
"""
from math import exp, log, pi, sqrt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def integrate(q, nu, L=1., split=1.8, sign=1):
    """Evolve in s to a=split/L, then x=1/a to zero (no large-s cutoff)."""
    assert q >= 0 and nu >= 0 and q+4.5*nu < 3 and split > 1.
    A = sqrt((6-3*nu)/(6+q))/L
    p = sign*L*sqrt(q)
    charge = p*A**3

    def proper(s, state):
        a, H, f, v, phi, w_int = state
        P = charge/a**3
        return (a*H, L**2-H**2-(P**2+nu*v**2)/3,
                v, -3*(H*v+f/a**2), P,
                -1.5*(P**2+nu*(v*v+(f/a)**2))*f)

    def cut(s, state):
        return state[0]*L-split

    cut.terminal = True
    out = solve_ivp(proper, (0., 45/L), (A, 0., 1., 0., 0., 0.),
                    method='DOP853', events=cut, rtol=1.e-13,
                    atol=3.e-15, max_step=.055/L)
    assert out.success and out.status == 1
    a, H, f, v, phi, w_int = out.y[:, -1]
    g = a**3*v+3*a*f/L
    # theta=log(a)-Ls, theta_x=(L-H)/(Hx)
    theta = log(a)-L*out.t[-1]

    def aux(x, f, g):
        R = x*g-3*f/L
        D = nu*f*f/2-1+(nu*x*x*R**2+charge**2*x**4)/6
        Hr = np.sqrt(L*L+x*x*D)
        return R, D, Hr

    def late(x, state):
        f, g, phi, theta = state
        R, D, Hr = aux(x, f, g)
        return (-x*R/Hr, -3*(D*f/(Hr+L)+R)/(L*Hr),
                -charge*x*x/Hr, -x*D/((Hr+L)*Hr))

    late_out = solve_ivp(late, (1./a, 0.), (f, g, phi, theta),
                         method='DOP853', rtol=1.e-13, atol=3.e-15,
                         dense_output=True, max_step=.035*L)
    assert late_out.success
    assert abs(H-aux(1./a, f, g)[-1]) < 2.e-11*L
    return A, proper, late_out.sol, aux


def crosscheck(q, nu, L, sign):
    A, proper, late, aux = integrate(q, nu, L, sign=sign)
    F, J, phi_inf, theta_inf = late(0.)
    # Change the handoff and check the limiting data.
    other = integrate(q, nu, L, split=2.6, sign=sign)[2]
    err = np.max(abs(other(0.)-late(0.)))
    assert err < 3.e-10
    s = np.linspace(0., 8./L, 321)
    out = solve_ivp(proper, (0., s[-1]), (A, 0., 1., 0., 0., 0.),
                    t_eval=s, method='DOP853', rtol=9.e-14,
                    atol=1.e-16, max_step=.04/L)
    assert out.success
    a, H, f, v, phi, w_int = out.y
    P = sign*L*sqrt(q)*(A/a)**3
    lhs = (H**2+a**-2-L**2)*6
    rhs = P**2+nu*(v**2+3*(f/a)**2)
    assert np.max(abs(lhs-rhs)) < 2.e-11*L**2
    assert np.max(abs(v+3*H*f-w_int)) < 2.e-10*L
    assert np.max(np.diff((a*v)**2+3*f**2)) < 1.e-11
    ell = sqrt(3*L**2-2/A**2)
    lower = ell*np.tanh(ell*s)
    assert np.all(H >= lower-2.e-11*L)
    assert np.all(abs(f[1:]-F) <= abs(v[1:])/(3*lower[1:])
                  +.5/(lower[1:]*a[1:])**2+1.e-11)
    # Compare both integrations at every matched radius from the late window.
    take = a*L >= 1.8
    x = 1./a[take]
    fr, gr, pr, tr = late(x)
    R, _, Hr = aux(x, fr, gr)
    expected = np.array((fr, x*x*R, Hr, pr, tr))
    direct = np.array((f[take], v[take], H[take], phi[take],
                       np.log(a[take])-L*s[take]))
    err = max(err, np.max(abs(direct-expected)))
    assert err < 4.e-10
    # Verify the powers of x in B5 by shrinking x by successive factors of two.
    x = L*np.array([.04, .02, .01, .005])
    fr, gr, pr, tr = late(x)
    R, _, Hr = aux(x, fr, gr)
    k = x/L
    residual = np.array(((fr-F-1.5*F*k*k+(J*L**2/3)*k**3)/k**4,
                         (R*x*x/L+3*F*k*k-J*L**2*k**3)/k**4,
                         (Hr/L-1-(nu*F*F-2)*k*k/4)/k**4,
                         (tr-theta_inf)/k**2,
                         (phi_inf-pr-sign*sqrt(q)*(A*L*k)**3/3)/k**5))
    assert np.max(abs(residual)) < 20.
    if q == nu == 0.:
        # Exact reference f=sech^3(Ls), for vanishing physical marker.
        assert abs(F) < 1.e-12 and abs(J*L*L+3) < 1.e-11
        assert np.max(abs(f-1./np.cosh(L*s)**3)) < 2.e-13
        assert abs(exp(theta_inf)*L-.5) < 1.e-12
    return err


def tuned():
    # Test the F~0 branch by numerical shooting along a physical parameter
    # curve. Existence of an exact zero is treated separately in chapter C.
    def model(t):
        nu = t*(1-t)/3
        q = 3*(6-3*nu)/(2+t)-6
        return integrate(q, nu)

    def target(t):
        return model(t)[2](0.)[0]

    grid = np.geomspace(.8, .001, 40)
    for hi, lo in zip(grid, grid[1:]):
        if target(hi)*target(lo) < 0.:
            break
    else:
        raise AssertionError("No numerical sign bracket")
    t = brentq(target, lo, hi, xtol=1.e-14)
    _, _, late, aux = model(t)
    F, J = late(0.)[:2]
    assert abs(F) < 5.e-12 and abs(J) > .01
    x = np.array([.05, .025, .0125])
    f, g = late(x)[:2]
    R, _, _ = aux(x, f, g)
    # F retained to avoid elevating a tiny rounding artifact to an exact zero.
    assert np.max(abs(f-F-1.5*F*x*x+J*x**3/3)/x**5) < 2.
    assert np.max(abs(R*x*x+3*F*x*x-J*x**3)/x**5) < 5.
    return t, F, J


def weak():
    # Compare the B7 coefficients separately along different rays.
    worst = 0.
    for ratio in (0., .15, .65, 1.):
        errors = []
        for amp in (1.e-4, 1.e-6, 1.e-8):
            q, nu = ratio*amp, (1.-ratio)*amp
            A, _, late, aux = integrate(q, nu)
            F, J = late(0.)[:2]
            assert F < 0
            leading = -pi*(35*q+63*nu)/512
            x = brentq(lambda t: late(t)[0], 0., .5, xtol=1.e-14)
            f, g, _, theta = late(x)
            v = x*x*aux(x, f, g)[0]
            s = -log(x)-theta
            errors.append(np.abs([F/leading-1., x/(-F)**(1/3)-1.,
                                  s-log(1/abs(F))/3-log(2), v/(3*F)-1]))
        assert np.max(errors[-1]) < 5.e-5
        assert np.max(errors[-1][1:]) < .02*np.max(errors[0][1:])
        worst = max(worst, np.max(errors[-1]))
    return worst


if __name__ == "__main__":
    runs = [crosscheck(q, nu, L, sign)
            for q, nu in [(0., 0.), (1.2, .23), (.4, .5), (2.85, .02)]
            for L in [.5, 1., 2.] for sign in (-1, 1)]
    print("B: proper vs x=1/a and endpoint checks:", len(runs),
          "max discrepancy %.3g" % max(runs))
    print("B: illustrative shooting t=%.10g F=%.3g J=%.9g" % tuned())
    print("B: near de Sitter, max scaled B7 error at q+nu=1e-8: %.3g" % weak())
