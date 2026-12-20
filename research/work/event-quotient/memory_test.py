"""Chapter H. Finite tests for g(z)=z/(1+z^2), in fixed units.

The checks use regular homogeneous examples and prescribed flat joins.  They
do not prove all-solution uniqueness, nonlinear stability or a gauge quotient.
No interval enclosure or experimental input is claimed.
"""
from math import exp, sqrt, tanh
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq


LAM = 0.30
RHO = 0.06
COSMO = 9/4
L = sqrt(COSMO/3)
assert 0 < LAM < 1/3 and RHO > LAM**2/2


def g(z):
    return z/(1+z*z)


def potential():
    rng = np.random.default_rng(750)
    n = 8192
    z = np.r_[rng.uniform(-3, 3, n), np.geomspace(1e-9, 1e9, n),
              -1., 0., 1.]
    P, R, Q = rng.normal(size=(3, len(z)))
    ell = LAM*g(z)*np.tanh(Q)
    H = RHO + (P*P+R*R)/2 + ell*R
    direct = RHO - ell**2/2 + (P**2+(R+ell)**2)/2
    assert max(abs(g(z))) <= .5
    np.testing.assert_allclose(H, direct, rtol=2.e-14, atol=2.e-14)
    assert min(H) >= RHO-LAM**2/8
    # The limiting lower bound is attained asymptotically at z=+/-1,
    # P=0, R=-lambda*g(z)*tanh(Q), with large Q.
    for x in (-1., 1.):
        r = -LAM*g(x)*tanh(13.)
        val = RHO + r*r/2 + LAM*g(x)*tanh(13.)*r
        assert 0 <= val - (RHO-LAM**2/8) < 1.e-12
    print("H potential:", len(z), "samples, bound %.6f" % (RHO-LAM**2/8))


def hessian():
    # Canonical variables (p,k,l)=(p,b*p*P,p*R). Compare a finite-difference
    # Hessian with the closed form after congruence by diag(1,b*p0,p0).
    # This normalization avoids spurious loss of significance when b is tiny.
    worst = 0.
    smallest = 1.
    count = 0
    for mag in np.geomspace(1.e-4, 80., 26):
        for p0 in (-mag, mag):
            for b in (1.e-6, .5, 2.):
                for Q in (-3., 0., .7):
                    def remainder(x):
                        u, K, J = x
                        p = p0+u
                        k, ell = b*p0*K, p0*J
                        P, R = k/(b*p), ell/p
                        # Remove the constant and the linear p0*u part.
                        return .5*(u*u + P*P+R*R) + LAM*g(p*p)*R*tanh(Q)

                    steps = np.diag([min(1., mag)*1.e-4, .0002, .0002])
                    A = np.zeros((3, 3))
                    for i, h in enumerate(steps):
                        A[i, i] = (remainder(h)+remainder(-h))/(h[i]**2)
                        for j, k in enumerate(steps[:i]):
                            cross = (remainder(h+k)-remainder(h-k)
                                     -remainder(-h+k)+remainder(-h-k))
                            A[i, j] = A[j, i] = cross/(4*h[i]*k[j])
                    a = LAM*tanh(Q)*p0*(1-3*p0**4)/(1+p0**4)**2
                    target = np.array([[1., 0., a], [0., 1., 0.], [a, 0., 1.]])
                    worst = max(worst, np.max(abs(A-target)))
                    smallest = min(smallest, np.linalg.eigvalsh(A)[0])
                    count += 1
    assert worst < 2.e-8 and smallest > 1-3*LAM
    print("H homogeneous normalized Hessian:", count,
          "checks, max error %.3e, min eigenvalue %.6f" % (worst, smallest))


def mother(q, anis):
    """AP B/D with positive P_phi. Change its sign after solving the geometry."""
    A = sqrt(6/((2+q)*COSMO))
    beta = np.array([.001, -.0007, -.0003]) if anis else np.zeros(3)

    def ricci(u):
        x = A*A*np.exp(2*u)
        return 2*(x**2 - (np.roll(x, 1)-np.roll(x, 2))**2)/np.prod(x)

    p0 = sqrt(ricci(beta).sum() - 2*COSMO)
    assert 0 < p0*p0 < COSMO
    def ode(s, y):
        H = y[3:6]
        p = p0*exp(-sum(y[:3]))
        return np.r_[H, COSMO - ricci(y[:3]) - sum(H)*H, p, p/(1+p**4)]

    sol = solve_ivp(ode, (0., 20.), np.r_[beta, np.zeros(5)], dense_output=True,
                    method="DOP853", rtol=3.e-13, atol=2.e-14, max_step=.08)
    assert sol.success

    def data(s):
        y = sol.sol(abs(s))
        p = p0*exp(-sum(y[:3]))
        return p, y[6] if s >= 0 else -y[6], y[7]

    for T in (.0, .5, 2., 4., 9., 16., 20.):
        y = sol.sol(T)
        H = y[3:6]
        p, phi, I = data(T)
        c = sum(ricci(y[:3]))+sum(H)**2-H@H-2*COSMO-p*p
        assert abs(c) < 2.e-11
        assert 0 <= I <= phi + 1.e-12
    # Numerical entrance check for the same bounded-shear tail box used in
    # AP's anisotropy test. h_i=H_i/L in (.5,1.5) forces |P|'<=-1.5 L |P|.
    T = 8.
    y = sol.sol(T)
    h = y[3:6]/L
    b = y[:3].mean()
    C = 5*exp(-2*b)
    assert C < .75 and np.all((.5 < h) & (h < 1.5))
    assert max(abs(y[:3]-b)+(abs(h-h.mean())+2*C)/1.5) < .125
    p, _, I = data(T)
    increment = data(20.)[2]-I
    assert 0 < increment <= p/(1.5*L)+1.e-12
    # An independent quadrature uses g(p^2)/p directly.
    J = quad(lambda s: g(data(s)[0]**2)/data(s)[0], 0., 20.,
             epsabs=2.e-12, epsrel=2.e-12)[0]
    assert abs(J-data(20.)[2]) < 2.e-11
    return data, p/(1.5*L)


def join(u, order):
    if u <= 0:
        return 0., 0.
    z = 1/u**order
    value = exp(-z)
    return u*value, value*(1+order*z)


def ramp(x):
    if x <= 0.:
        return 0., 0.
    if x >= 1.:
        return 1., 0.
    a, b = exp(-1/x), exp(-1/(1-x))
    return a/(a+b), a*b*(x**-2+(1-x)**-2)/(a+b)**2


def folded(data, sign, edge, order, q):
    # A shared negative side, an exactly flat center, two restart shapes.
    # P=R=0 on this branch. Q is written only inside (0,edge).
    def branch(t):
        if t < 0:
            s, st = join(-t, 2)
            s = -s
        else:
            s, st = join(t-edge, order)
        frac, slope = ramp(t/edge)
        Q, Qt = q*frac, q*slope/edge
        p, phi, _ = data(s)
        return sign*p, sign*phi, st, Q, Qt

    height = 1.8
    end = edge+brentq(lambda u: join(u, order)[0]-height, .01, 4.)
    def derivative(t):
        p, _, st, Q, _ = branch(t)
        return st*LAM*g(p*p)*tanh(Q)/p

    actual = quad(derivative, -1., end, points=(0., edge),
                  epsabs=5.e-13, epsrel=5.e-13)[0]
    expected = sign*LAM*tanh(q)*data(height)[2]
    assert abs(actual-expected) < 3.e-11
    assert actual * sign * q > 0.
    # Strip the common nonzero spatial volume from the P equation.
    for t in (-.7, 0., .1*edge, .5*edge, .9*edge, edge, edge+.7):
        p, phi, st, Q, Qt = branch(t)
        assert phi*phi*p*Qt == 0.
        assert abs(p*derivative(t)-st*LAM*g(p*p)*tanh(Q)) < 2.e-14
    p, phi, _, _, Qt = branch(.5*edge)
    assert phi == 0. and p != 0. and Qt != 0.
    for eps in (1.e-12, 1.e-6, .01, .2):
        assert (phi*phi+eps)*p*Qt != 0.  # the same writing fails
        assert (phi*phi+eps)*p*0. == 0.  # constant Q=0 is allowed
    return actual


def readout():
    count = 0
    max_tail = 0.
    max_spread = 0.
    for q in (.15, 2/3, .87):
        for anis in (False, True):
            data, tail = mother(q, anis)
            max_tail = max(max_tail, tail)
            for final in (-.45, 1.1):
                result = []
                for sign in (-1, 1):
                    values = [folded(data, sign, d, k, final)
                              for d, k in ((.4, 2), (.85, 4), (2.1, 2))]
                    max_spread = max(max_spread, np.ptp(values))
                    count += len(values)
                    result.append(values)
                assert max(abs(np.add(*result))) < 3.e-11
    assert max_spread < 3.e-11
    print("H readout:", count, "joins, both flux signs, max spread %.3e" %
          max_spread)
    print("H tail: max bound for remaining unsigned primitive at s=8 %.3e" %
          max_tail)
    print("H positive epsilon:", 4*count, "nonzero residuals for attempted writes")


if __name__ == "__main__":
    potential()
    hessian()
    readout()
