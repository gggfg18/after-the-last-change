"""D. Independent finite-window checks of diameters of nine field values.

Lambda=3, L=1, A^2=(2+d)/3.  The adjusted d is only a numerical
approximation to the zero of the terminal marker.  No interval claims.
No other code or data files are required.
"""
from math import sqrt, exp, log, pi
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

END = 29.
TAU = .73
N = 320


def profile(d):
    A = sqrt((2+d)/3.)
    mu = .05*sqrt(d)
    p = sqrt(2-2*d-3*mu**2)/A

    def rhs(s, Y):
        u, H, f, w, phi, chi = Y
        q = exp(-u)
        P = p*q**3
        return [H, 1-H*H-(P*P+(mu*w)**2)/3, w,
                -3*H*w-3*f*(q/A)**2, P, q/A]

    out = solve_ivp(rhs, (0., END), [0., 0., 1., 0., 0., 0.],
                    method="DOP853", rtol=8.e-14,
                    atol=[1.e-14, 1.e-14, 1.e-19, 1.e-24, 1.e-14, 1.e-14],
                    max_step=.12, dense_output=True)
    assert out.success
    u, h, f, w, _, _ = out.y
    q = np.exp(-u)
    rho = ((p*q**3)**2+(mu*w)**2+3*(mu*f*q/A)**2)/2
    assert np.max(abs(3*(h*h+(q/A)**2)-3-rho)) < 3.e-12
    return A, mu, p, out.sol


def first_time(profile_data, a):
    A, mu, p, sol = profile_data
    return brentq(lambda t: sol(t)[0]-log(a/A), 0., END)


def pair_sq(phi, z, v, theta):
    # The time coefficient dot product may be negative.  For a maximum
    # over angles from zero to theta, pick zero in that case.
    dot = np.outer(z, z)+np.outer(v, v)
    return (np.subtract.outer(phi, phi)**2+np.subtract.outer(z, z)**2
            +np.subtract.outer(v, v)**2+4*np.maximum(dot, 0)*np.sin(theta/2)**2)


def test_distances():
    rng = np.random.default_rng(408)
    y = rng.standard_normal((72, 4))
    y = y/np.linalg.norm(y, axis=1)[:, None]
    h, z, v = rng.standard_normal((3, len(y)))
    obs = np.column_stack((h, z[:, None]*y, v[:, None]*y))
    dsq = np.sum((obs[None]-obs[:, None])**2, axis=-1)
    dot = np.outer(z, z)+np.outer(v, v)
    got = (np.subtract.outer(h, h)**2+np.subtract.outer(z, z)**2
           +np.subtract.outer(v, v)**2+2*dot*(1-y@y.T))
    assert np.max(abs(dsq-got)) < 1.e-12
    # Midpoint/inverse examples for the closed noise balls and two
    # unknown orderings of a given pair.
    eps = .13
    u = np.arange(3)*.17
    assert np.all(np.diff(u) < 2*eps) and u[-1]-u[0] > 2*eps
    midpoint = (u[0]+u[1])/2
    assert max(abs(midpoint-u[:2])) <= eps


def compare(data, a, tuned, c):
    A, mu, p, sol = data
    s = first_time(data, a)
    t = np.r_[s-np.log(np.arange(N, 0, -1)/N), END]
    assert np.all(np.diff(t) > 0)
    u, h, f, w, phi, chi = sol(t)
    z, v = mu*f, TAU*mu*w
    b = abs(z[-1])
    r = chi[-1]-chi
    assert np.all(r >= 0) and r[0] < .15
    # Last grid point stands for a finite late cut, also approximating
    # the future closure. Strict open spherical edges give the same sup.
    radii = [np.full_like(t, pi/2), np.zeros_like(t), r[0]-r, r,
             np.minimum(r, r[0]-r)]
    # Ordered as whole, worldline, future cone, incoming, two-way.
    beta = abs(c)*sqrt(1+9*TAU**2)
    k = sqrt(beta**2+(p*A**3/3)**2)
    J = b*sqrt(2.25+9*TAU**2)
    if tuned:
        dref = np.array([max(2*beta, k), k, k, k, k])/a**3
        same = np.array([27/256, 1, 27/256])*2*beta/a**4
        chain = dref[2:]
    else:
        dref = np.array([2*b, J/a**2, 2*b/a, 2*b/a, b/a])
        same = dref[2:]
        chain = dref[2:]/2
    err = []
    for i, radius in enumerate(radii):
        maxang = np.add.outer(radius, radius)
        d2 = pair_sq(phi, z, v, maxang)
        diameter = np.sqrt(np.max(d2))
        err.append(abs(diameter/dref[i]-1))
        if i >= 2:
            spacelike = np.sqrt(np.max(np.diag(d2)))
            err.append(abs(spacelike/same[i-2]-1))
            if tuned and i != 3:
                j = np.argmax(np.diag(d2))
                err.append(abs(a/(A*np.exp(u[j]))-.75))
            orderang = np.minimum(maxang, abs(np.subtract.outer(r, r)))
            ordered = np.sqrt(np.max(pair_sq(phi, z, v, orderang)))
            err.append(abs(ordered/chain[i-2]-1))
        if i == 0:
            continue
        # Test one explicit enclosing center from the proof. Tail
        # coordinates approximate their asymptotic values at END.
        if tuned or i == 1:
            hc, zc, vc = [(x[0]+x[-1])/2 for x in (phi, z, v)]
        else:
            hc, zc, vc = phi[-1], z[-1], 0.
        cover2 = ((phi-hc)**2+(z-zc)**2+(v-vc)**2
                  +4*np.maximum(z*zc+v*vc, 0)*np.sin(radius/2)**2)
        ratio = 2*sqrt(np.max(cover2))/diameter
        assert ratio > 1-2.e-6
        err.append(abs(ratio-1))
    return max(err)


def check_late_start():
    # D9, test a lower bound on the line and an upper bound on the full
    # spatial tail in two families of data with the same exponential scale.
    ac = sqrt(2./3)
    eps = .12
    win = 5*eps/sqrt(3.)
    changes, bounds = [], []
    for s in (4., 6., 8.):
        scale = exp(-2*s/ac)/(1+.05**2)
        for mult in (.05, 300.):
            A, mu, p, sol = profile(mult*scale)
            u, _, _, _, phi, _ = sol(s)
            if mult < 1:
                change = sol(s+win)[4]-phi
                assert change > 2*eps
                changes.append(change)
            else:
                R = exp(u)
                h0 = sqrt(5.)/3
                assert R > 3
                # Center at (phi_inf, 0, 0), enclosing all spatial points.
                bound = 2*(sqrt(2.)/(3*h0*R**3)
                           +mu*(1+TAU*sqrt(3.)/(A*R)))
                assert bound < 2*eps
                bounds.append(bound)
    print("D: critical family min change %.5g, other family max tail bound %.5g"
          % (min(changes), max(bounds)))


def main():
    test_distances()
    check_late_start()
    d = brentq(lambda par: profile(par)[3](END)[2],
               .015625, .03125, xtol=1.e-16)
    print("D: d=%.16g from finite shooting, endpoint s=%.0f" % (d, END))
    for tuned in (False, True):
        data = profile(d if tuned else .21)
        A, mu, p, sol = data
        if tuned:
            assert abs(sol(END)[2]) < 3.e-13
        else:
            assert abs(sol(END)[2]) > .1
        # Independent estimate from the momentum at a larger radius.
        c = -mu*sol(first_time(data, 2500.))[3]*2500.**3/3 if tuned else 0.
        agrid = (25., 80., 240.)
        diffs = np.array([compare(data, a, tuned, c) for a in agrid])
        assert diffs[-1] < 3.e-3
        print("D: %s, a=%s, max errors in ratios and position: %s" %
              ("near zero" if tuned else "nonzero", agrid,
               ", ".join("%.3g" % x for x in diffs)))


if __name__ == "__main__":
    main()
