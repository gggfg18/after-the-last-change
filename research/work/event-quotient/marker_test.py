"""Finite checks for the self-gravitating S^3 markers in chapter L.

No test-body approximation. The time integration uses x=s*sqrt(Lambda/3)
and log(a/A), but the stress/curvature checks below return to physical units.
These examples are not interval proofs of global existence or injectivity.
"""
from math import sqrt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def right_product(y, v):
    """Unit quaternion y times pure imaginary v (in R^3)."""
    return np.column_stack((-y[:, 1:]@v, y[:, :1]*v+np.cross(y[:, 1:], v)))


def sphere_samples():
    rng = np.random.default_rng(514)
    y = rng.normal(size=(24, 4))
    y /= np.linalg.norm(y, axis=1)[:, None]
    y = np.vstack((y, -y, np.eye(4), -np.eye(4)))
    frame = np.stack([right_product(y, v) for v in np.eye(3)], axis=-1)
    # Tangent frame and coordinate Laplacian from quaternion products.
    q = np.concatenate((y[:, :, None], frame), axis=2)
    assert np.max(abs(q.transpose(0, 2, 1)@q-np.eye(4))) < 1.e-14
    lap = sum(right_product(frame[:, :, j], v)
              for j, v in enumerate(np.eye(3)))
    assert np.max(abs(lap+3*y)) < 1.e-14
    return y, frame


Y, FRAME = sphere_samples()
ETA = np.diag([-1., 1., 1., 1.])
# A fixed, nontrivial internal boost for the scalar contractions.
BOOST = np.eye(4)
BOOST[0, 0] = BOOST[1, 1] = 1.25
BOOST[0, 1] = BOOST[1, 0] = .75
assert np.max(abs(BOOST.T@ETA@BOOST-ETA)) == 0.


def stress_and_points(lam, a, H, Hs, p, z, w):
    # Five gradients in a comoving orthonormal frame.  Columns refer to
    # directions, rows to the original scalar and the four labelled markers.
    G = np.zeros((len(Y), 5, 4))
    G[:, 0, 0] = p
    G[:, 1:, 0] = w*Y
    G[:, 1:, 1:] = (z/a)*FRAME
    grad = G.transpose(0, 2, 1)@G
    trace = np.einsum('ab,nab->n', ETA, grad)
    T = grad - .5*trace[:, None, None]*ETA
    kinetic = p*p + w*w
    spatial = (z/a)**2
    rho = (kinetic+3*spatial)/2
    pressure = (kinetic-spatial)/2
    exact = np.diag([rho, pressure, pressure, pressure])
    geom = np.diag([3*(H*H+a**-2)-lam] +
                   [lam-2*Hs-3*H*H-a**-2]*3)
    stress_err = np.max(abs(T-exact))/lam
    einstein_err = np.max(abs(T-geom))/lam

    # Pi^I=-eta^{IJ} G_J. A common Lorentz transformation must not change
    # the projection -n.Pi_marker.  n=Pi_phi/p includes the sign of the flux.
    Pi = (-G@ETA)@BOOST.T
    normal = Pi[:, 0, :]/p
    momentum = -np.einsum("na,ab,nkb->nk", normal, ETA, Pi[:, 1:, :])
    assert np.max(abs(momentum-w*Y)) < 3.e-13
    value = z*Y
    # Given the monotone original scalar, z,w are known. Use either reading,
    # avoiding division by the oscillating mode where that mode vanishes.
    if abs(z) >= abs(w)/sqrt(lam):
        assert z != 0.
        rec = value/z
    else:
        assert w != 0.
        rec = momentum/w
    recovery_err = np.max(abs(rec-Y))
    return np.array([stress_err, einstein_err, recovery_err])


def case(lam, q, share, p_sign, z_sign, side):
    # q*Lambda = 6/A^2-2*Lambda. share allocates that budget to markers.
    L = sqrt(lam/3)
    A = sqrt(6/((2+q)*lam))
    mu = z_sign*sqrt(share*q*lam*A*A/3)
    P0 = p_sign*sqrt(6/A**2 - 2*lam - 3*mu*mu/A**2)
    assert sqrt(2/lam) < A < sqrt(3/lam)
    assert 0 < P0**2 < lam and mu != 0.
    k0 = 1/(A*L)**2

    def rhs(x, state):
        # u=ln(a/A), h=H/L, p=P/L, z=zeta, w=zeta'/L.
        # d = integrated loss of twice total energy in units L^2.
        # m = integrated loss of twice the four-marker energy alone.
        u, h, p, z, w, phi, d, m = state
        k = k0*np.exp(-2*u)
        marker_loss = 6*h*(w*w+k*z*z)
        return [h, 1-(p*p+w*w)/3-h*h, -3*h*p, w, -3*h*w-3*k*z,
                p, marker_loss+6*h*p*p, marker_loss]

    x = side*np.linspace(0., 7., 225)
    ini = [0., 0., P0/L, mu, 0., 0., 0., 0.]
    out = solve_ivp(rhs, (0., x[-1]), ini, method="DOP853", dense_output=True,
                    t_eval=x, rtol=4.e-13,
                    atol=[1.e-14, 1.e-14, 1.e-21, 1.e-15, 1.e-17,
                          1.e-14, 1.e-14, 1.e-14], max_step=.095)
    assert out.success
    u, h, p, z, w, phi, d, m = out.y
    a, H, P, Zs = A*np.exp(u), L*h, L*p, L*w
    # The Friedmann constraint was not used as an evolution equation.
    Em = Zs**2+3*(z/a)**2
    E = Em + P**2
    constraint = 6*(a**-2+H**2)-2*lam-E
    con_err = np.max(abs(constraint))/lam
    energy_err = max(np.max(abs(Em + L*L*m - Em[0])),
                     np.max(abs(E + L*L*d - E[0])))/lam
    assert abs(E[0]/lam-q) < 1.e-13
    assert abs(Em[0]/lam-q*share) < 1.e-13
    assert np.all(np.diff(E) <= 1.e-13*lam)
    assert np.all(np.diff(Em) <= 1.e-13*lam)
    assert np.all(E < lam)
    assert np.all(side*H[1:] > 0.)
    assert np.all(p_sign*P > 0.)
    assert np.all(side*p_sign*np.diff(phi) > 0.)
    assert np.max(abs(P*a**3/(P0*A**3)-1.)) < 2.e-10
    assert np.all(a/A >= np.cosh(sqrt(1-q)*x)-2.e-10)
    assert np.all(a/A <= np.cosh(x)+2.e-9)
    # Compare the differentiated Friedmann law with the acceleration system.
    Hs = L*L*(1-(p*p+w*w)/3-h*h)
    alternate = (1-z*z/2)/a**2 - (P**2+Zs**2)/2
    assert np.max(abs(Hs-alternate))/lam < 2.e-11

    # Include exact-in-label sign-changing roots of the numerical interpolant.
    # No mode amplitude division is allowed at such a crossing.
    roots = []
    for j in np.where(z[:-1]*z[1:] < 0.)[0]:
        lo, hi = sorted((x[j], x[j+1]))
        root = brentq(lambda t: out.sol(t)[3], lo, hi, xtol=1.e-14)
        yy = out.sol(root)
        assert abs(yy[3]) < 1.e-11 and abs(yy[4]) > 1.e-8
        roots.append(root)
    worst = np.zeros(3)
    for t in list(x[[0, 1, 8, 20, 48, 80, 120, 176, 224]]) + roots:
        state = out.sol(t)
        u1, h1, p1, z1, w1 = state[:5]
        e = stress_and_points(lam, A*np.exp(u1), L*h1,
                              L*L*rhs(t, state)[1], L*p1, z1, L*w1)
        worst = np.maximum(worst, e)
    # Compare both orientations using time reversal about s=0.
    aligned = np.vstack((u, side*h, p, z, side*w, side*phi, d, m))
    return aligned, np.r_[con_err, energy_err, worst], len(roots)


def main():
    worst = np.zeros(5)
    roots = 0
    runs = 0
    for i, lam in enumerate((.3, 2.25, 12.)):
        for j, q in enumerate((.13, 2/3, .98)):
            for k, share in enumerate((.015, .42, .97)):
                z_sign = (-1)**(i+j+k)
                for p_sign in (-1, 1):
                    pair = []
                    for side in (-1, 1):
                        aligned, err, n = case(lam, q, share, p_sign, z_sign, side)
                        pair.append(aligned)
                        roots += n
                        runs += 1
                        worst = np.maximum(worst, err)
                    assert np.max(abs(pair[0]-pair[1])) < 1.e-10
    assert roots > 0 and np.max(worst) < 1.e-10
    print("L: %d half-trajectories, %d samples, %d mode crossings" %
          (runs, runs*225, roots))
    print("L: max normalized errors: constraint %.3e, energy %.3e,"
          " stress %.3e, Einstein %.3e" % tuple(worst[:4]))
    print("L: %d spatial reconstructions, max error %.3e" %
          ((runs*9+roots)*len(Y), worst[4]))


if __name__ == "__main__":
    main()
