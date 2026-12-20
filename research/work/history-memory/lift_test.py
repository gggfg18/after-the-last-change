"""Offline finite checks of v37 C. Run from any directory with Python -B -W error.

Compare the material metric in coordinates, differentiated by complex step,
with the horizontal/vertical equations. Two r-dependent, periodic-in-angle
connection components and two marked circles. No inference at infinite time.
"""
from math import exp, log, sin, cos, sqrt
import numpy as np
from scipy.integrate import solve_ivp


A, LAM, MU = .95, 3., .12
EYE = np.eye(6)
STEP = 1.e-22
LENGTH = 3.5


def connection(X):
    """A maps x,y velocities to a 2-vector. Valid inside the uncut annulus."""
    q = X[:2]
    x, y = q / np.sqrt(q @ q)
    a, b = X[2:4]
    F = np.array([.7+.3*y+.2*np.sin(a+b), .2*x+.2*np.tanh(a-b)])
    c = .2*np.cos(a+b)
    d = .2/np.cosh(a-b)**2
    Dz = np.array([[c, c], [d, -d]])
    et = np.array([-y, x])
    return np.outer(F, et), et, F, Dz


def metric(X):
    """Full six-dimensional target metric, including the two C9 markers."""
    A0 = connection(X)[0]
    T = np.eye(6, dtype=X.dtype)
    T[2:4, :2] = -A0
    T[4:, 4:] = np.diag(np.exp(np.tanh(X[2:4])))
    return T.T @ T


def pot(X):
    """G2 example b=1/x in Cartesian q. Keeps complex arithmetic holomorphic."""
    q = X[:2]
    rho = np.sqrt(q @ q)
    x = 1/(rho-1)
    d = np.log(x)
    return np.exp(-x)*(.25/x**2 + 1 - (q[0]*np.cos(d)+q[1]*np.sin(d))/rho)


def force(X):
    """Independent analytic gradient for the reduced equations."""
    q = X[:2]
    rho = np.linalg.norm(q)
    x = 1/(rho-1)
    er, et = q/rho, np.array([-q[1], q[0]])/rho
    phase = np.arctan2(q[1], q[0])-log(x)
    f = .25/x**2+2*sin(.5*phase)**2
    gr = x*x*(f + .5/x**3 + sin(phase)/x)
    return exp(-x)*(gr*er+sin(phase)/rho*et)


def metric_partials(X):
    return np.array([metric(X+1j*STEP*e).imag/STEP for e in EYE])


def christoffel(X):
    d = metric_partials(X)
    low = .5*(d.transpose(2, 0, 1)+d.transpose(2, 1, 0)-d)
    return np.einsum('ai,ijk->ajk', np.linalg.inv(metric(X)), low)


def section(X):
    """R(U,V)V using constant coordinate extensions at X."""
    A0, et, F, _ = connection(X)
    U, V = EYE[:2].copy()
    U[2:4], V[2:4] = A0.T
    assert abs(U @ metric(X) @ V) < 1.e-14
    G = christoffel(X)

    def C(G_, a, b):
        return np.einsum('ijk,j,k->i', G_, a, b)

    def diff(a):
        h = 3.e-4
        return (christoffel(X-2*h*a)-8*christoffel(X-h*a)
                +8*christoffel(X+h*a)-christoffel(X+2*h*a))/(12*h)

    R = (C(diff(U), V, V)-C(diff(V), U, V)
         +C(G, U, C(G, V, V))-C(G, V, C(G, U, V)))
    return U @ metric(X) @ R, -.75*(F @ F)/(X[:2] @ X[:2])


def direct(X, velocity, H):
    G = metric(X)
    dU = np.array([pot(X+1j*STEP*e).imag/STEP for e in EYE])
    dv = -3*H*velocity-np.linalg.solve(G, dU)
    dv -= np.einsum('ijk,j,k->i', christoffel(X), velocity, velocity)
    return velocity, dv, velocity @ G @ velocity


def reduced(X, P, H):
    """P stores v, sigma, f_i^2 u_i' (the last equals J_i/a^3)."""
    A0, et, F, Dz = connection(X)
    v, sigma, mom = P.reshape(3, 2)
    rho = np.linalg.norm(X[:2])
    du = mom*np.exp(-2*np.tanh(X[2:4]))
    Su = mom*du/np.cosh(X[2:4])**2
    velocity = np.r_[v, A0 @ v + sigma, du]
    Om = F / rho
    B = (np.array([-v[1], v[0]])*(Om @ sigma)
         +et*(sigma @ Dz @ sigma))
    dsigma = -3*H*sigma-(et @ v)*Dz.T @ sigma+Su
    dv = -3*H*v-force(X)+B+A0.T @ Su
    kinetic = v @ v+sigma @ sigma+du @ mom
    return velocity, np.r_[dv, dsigma, -3*H*mom], kinetic


def to_direct(X, P):
    A0 = connection(X)[0]
    return np.r_[P[:2], P[2:4]+A0 @ P[:2], P[4:]*np.exp(-2*np.tanh(X[2:4]))]


def algebra():
    rng = np.random.default_rng(1945)
    worst = np.zeros(5)
    for _ in range(50):
        theta = rng.uniform(-3, 3)
        X = np.r_[rng.uniform(1.03, 1.16)*np.array([cos(theta), sin(theta)]),
                  rng.uniform(-2, 2, 4)]
        g, m = metric(X), np.exp(2*np.tanh(X[2:4]).sum())
        assert np.linalg.eigvalsh(g)[0] > 0
        P = rng.uniform(-.2, .2, 6)
        H = rng.uniform(-1., 1.)
        dX, dP, kinetic = reduced(X, P, H)
        _, ddX, kinetic2 = direct(X, dX, H)
        ddY = to_direct(X+1j*STEP*dX, P+1j*STEP*dP).imag/STEP
        sec, prediction = section(X)
        e = np.array([np.linalg.det(g)/m-1, kinetic-kinetic2,
                      np.max(abs(ddY-ddX)), sec-prediction,
                      np.linalg.norm(force(X)-np.array(
                          [pot(X+1j*STEP*e).imag/STEP for e in EYE[:2]]))])
        worst = np.maximum(worst, abs(e))
    print('C: determinant %.3g, energy %.3g, acceleration %.3g, '
          'horizontal curvature %.3g, potential %.3g'%tuple(worst))
    assert max(worst) < 2.e-9, worst


def trial(sig, mom, mode):
    x = 9.
    theta = log(x)-.3/x
    q = (1+1/x)*np.array([cos(theta), sin(theta)])
    X0 = np.r_[q, .3, -.1, 0., 0.]
    P0 = np.r_[.007, -.011, sig, mom]
    dX = to_direct(X0, P0)
    E0 = .5*dX @ metric(X0) @ dX+pot(X0)
    p = sqrt(6/A**2-2*LAM-3*(MU/A)**2-2*E0)
    state = np.r_[0., 0., 0., MU, 0., X0, dX if mode=='direct' else P0, 0., 0.]

    def rhs(s, y):
        lna, H, phi, marker, speed = y[:5]
        X, P = y[5:11], y[11:17]
        if mode=='direct':
            velocity, rates, kin = direct(X, P, H)
        elif mode=='base':
            velocity = np.r_[P[:2], np.zeros(4)]
            rates = np.r_[-3*H*P[:2]-force(X), np.zeros(4)]
            kin = P[:2] @ P[:2]
        else:
            velocity, rates, kin = reduced(X, P, H)
        a = A*exp(lna)
        dphi = p*exp(-3*lna)
        dH = (LAM+pot(X)-dphi*dphi-speed*speed-kin)/3-H*H
        return np.r_[H, dH, dphi, speed, -3*H*speed-3*marker/a**2, velocity, rates,
                     3*H*kin, np.linalg.norm(velocity[:2])]

    grid = np.linspace(0., LENGTH, 141)
    sol = solve_ivp(rhs, (0., LENGTH), state, method="DOP853", rtol=4.e-13,
                    atol=1.e-14, t_eval=grid, max_step=.055)
    assert sol.success
    worst, result = np.zeros(3), []
    for y in sol.y.T:
        lna, H, phi, marker, speed = y[:5]
        X, P = y[5:11], y[11:17]
        assert 1.02 < np.linalg.norm(X[:2]) < 1.18
        if mode=='base':
            result.append(y[:17])
            continue
        dX = P if mode=='direct' else to_direct(X, P)
        A0 = connection(X)[0]
        sigma = dX[2:4]-A0 @ dX[:2]
        if not np.any(mom):
            # ||D_z F|| <= .4, no C9 source term in the sigma equation.
            bound = np.linalg.norm(sig)*exp(-3*lna+.4*y[-1])
            assert np.linalg.norm(sigma) <= bound+4.e-13
        aa = A*exp(lna)
        conserved = exp(3*lna)*np.exp(2*np.tanh(X[2:4]))*dX[4:]
        E = .5*dX @ metric(X) @ dX+pot(X)
        energy = E+.5*((p*exp(-3*lna))**2+speed**2+3*(marker/aa)**2)
        res = np.array([3*(H**2+1/aa**2)-LAM-energy, E+y[-2]-E0,
                        np.max(np.abs(conserved-mom))])
        worst = np.maximum(worst, abs(res))
        result.append(np.r_[y[:11], dX])
    return np.array(result), worst


def compare():
    zeros = [0., 0.]
    unlifted, _ = trial(zeros, zeros, 'base')
    for sig, mom in [(zeros, zeros), ([.01, -.04], zeros),
                     ([.01, -.04], [.02, .05])]:
        reduced_result, a = trial(sig, mom, 'reduced')
        direct_result, b = trial(sig, mom, 'direct')
        error = np.max(abs(reduced_result-direct_result))
        worst = np.maximum(a, b)
        print("C: sigma0=%s, J/A^3=%s; two formulations %.3g, constraint %.3g, "
              "dissipation %.3g, periodic charge %.3g"%(sig, mom, error, *worst))
        assert max(error, max(worst)) < 5.e-10
        cols = [0, 1, 2, 3, 4, 5, 6, 11, 12]
        old = np.max(abs(unlifted[:, cols]-direct_result[:, cols]))
        if not np.any(sig) and not np.any(mom):
            motion = np.linalg.norm(direct_result[-1, 7:9]-direct_result[0, 7:9])
            print("C: exact lift: original variables %.3g, |delta z| %.5g"%(old, motion))
            assert old<2.e-11 and motion>1.e-4
        else:
            assert old>1.e-7


if __name__=='__main__':
    algebra()
    compare()
