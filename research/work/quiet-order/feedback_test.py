"""Finite checks for angular feedback and a pinning potential on (M,C).

Use python -B -W error work/quiet-order/feedback_test.py.  Synthetic
summable errors test a discrete estimate, not a cosmological history.
The field tests use the inner region of the smooth radial and memory
cutoffs; the algebra also tests their time-independent ungated regions.
No finite run establishes trapping or infinite-time asymptotics.
"""
from math import acos, atan2, cos, exp, log, pi, sin, sqrt
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


TAU = 2*pi
DA, DB = pi*sqrt(2)/100, pi + pi*sqrt(3)/100
DELTA, K, L = .008, log(128.), 1/128
CENTERS = (np.arange(5) + .5)*(3./5)
WIDTH = .245
STEP = 1.e-24
SEED = 381609


def bump(u):
    return np.exp(1-1/(1-u*u)) if abs(u.real) < 1. else 0.


NORMAL = WIDTH*quad(bump, -1., 1., epsabs=2.e-14, epsrel=2.e-14)[0]


def gates(t):
    """Periodic bump train and derivatives in a local angle chart."""
    base = TAU*(t.real//TAU)
    u = (t - base - CENTERS)/WIDTH
    g = np.array([bump(x)/NORMAL for x in u])
    dg = np.zeros_like(g)
    idx = abs(u.real) < 1
    dg[idx] = (-2*u[idx]/(WIDTH*(1-u[idx]**2)**2))*g[idx]
    return g, dg


def signal(a, b):
    return .5*(cos(a)+cos(b))


def field(z, g):
    a, b, w, m, c = z
    x = .5*(np.cos(a)+np.cos(b))
    g1, g2, g3, g4, g5 = g
    return np.array([DA*g2, DB*g2, (pi/3+.1*m)*g5,
                     K*g1*(x-m+DELTA*np.cos(w)),
                     K*(g4*(x-m-c)-g3*c)])


def step(z, areas=(1.,)*5):
    """Exact in each blank interval for five separated pulse areas."""
    a, b, w, m, c = z
    h1, h2, h3, h4, h5 = areas
    f, r, d = exp(-K*h1), exp(-K*h3), exp(-K*h4)
    old = signal(a, b)
    m1 = f*m+(1-f)*(old+DELTA*cos(w))
    a1, b1 = a+DA*h2, b+DB*h2
    c1 = d*r*c + (1-d)*(signal(a1, b1)-m1)
    w1 = w + h5*(pi/3 + .1*m1)
    return np.array([a1, b1, w1, m1, c1])


def square_and_pulses():
    """Solve for all adjacent pairs in a finite test grid, then integrate."""
    rng = np.random.default_rng(SEED)
    worst_pair = worst_pulse = worst_jac = 0.
    tests = 0
    for x in np.linspace(-.4, .4, 17):
        for y in np.linspace(-.4, .4, 17):
            def err(t):
                return signal(acos(t)+DA, acos(2*x-t)+DB)-y
            lo, hi = x+y-.05, x+y+.05
            assert err(lo) < 0 < err(hi)
            t = brentq(err, lo, hi, xtol=1.e-15)
            a, b = acos(t), acos(2*x-t)
            worst_pair = max(worst_pair, abs(err(t)), abs(signal(a, b)-x))
    for _ in range(10):
        z = rng.uniform([-pi, -pi, -pi, -1.4, -3], [pi, pi, pi, 1.4, 3])
        # Compare with the ODE throughout actual smooth support intervals.
        for areas in (np.ones(5), 1+rng.uniform(0., .0001, 5)):
            def rhs(t, state):
                return field(state, gates(t)[0]*areas)
            sol = solve_ivp(rhs, (0, TAU), z, method='DOP853', max_step=.018,
                            atol=8.e-14, rtol=3.e-13)
            assert sol.success
            assert np.max(abs(sol.y[3])) < 1.5 and np.max(abs(sol.y[4])) < 3.1
            worst_pulse = max(worst_pulse, max(abs(sol.y[:, -1] - step(z, areas))))
            tests += 1
        # Both directions of interaction matter.  Differentiate the
        # fifth gate with respect to old memory, including the first gate.
        J = np.empty((2, 2))
        for j in range(2):
            dz = np.eye(5)[2+j]*1.e-4
            J[:, j] = (step(z+dz)[2:4]-step(z-dz)[2:4])/(2.e-4)
        mw = -(1-L)*DELTA*sin(z[2])
        target = np.array([[1+.1*mw, .1*L], [mw, L]])
        worst_jac = max(worst_jac, np.max(abs(J-target)))
    assert worst_pair < 2.e-14 and worst_pulse < 1.e-10 and worst_jac < 1.e-10
    print('feedback: square 17x17 %.3g, %d pulse solutions %.3g, '
          'two-way Jacobian %.3g' % (worst_pair, tests, worst_pulse, worst_jac))


def stress(amplitude):
    """Actual inputs per step; summable synthetic errors added separately."""
    rng = np.random.default_rng(SEED+1)
    turns = 65536
    z = np.array([0., 0., .4, -1.39, 2.99])
    worst_m = worst_c = defect = 0.
    signed = {-1: [], 1: []}
    pairs = {}
    min_turn, max_turn = 2., 0.
    # A finite prefix of an absolutely summable forcing envelope.
    area_error = rng.uniform(0., 1., (turns, 5))
    additive = rng.uniform(-1., 1., (turns, 5))
    for n in range(turns):
        old = signal(*z[:2])
        f = amplitude/(n+1)**2
        ideal = step(z)
        y = step(z, 1+f*area_error[n])+f*additive[n]
        defect += max(abs(y-ideal))
        current = signal(*y[:2])
        residual = y[3]-L*z[3]-(1-L)*old
        advance = y[2]-z[2]
        min_turn = min(min_turn, advance)
        max_turn = max(max_turn, advance)
        worst_m = max(worst_m, abs(y[3]-old))
        worst_c = max(worst_c, abs(y[4]-(current-old)))
        assert abs(y[3]) < 1.5 and abs(y[4]) < 3.1
        for side in (-1, 1):
            if side*cos(z[2]) > .5:
                assert side*residual > .0038
                signed[side].append(n)
            if abs(old-side*.35) < .005 and abs(current) < .005:
                assert side*y[3] > .31 and side*y[4] < -.28
                pairs.setdefault(side, n)
        y[:3] %= TAU
        z = y
    gaps = [max(np.diff([-1]+signed[s]+[turns])) for s in (1, -1)]
    assert min_turn > .85 and max_turn < 1.25 and max(gaps) <= 10
    assert defect < 1.e-4 and set(pairs) == {-1, 1}
    assert worst_m < .028 and worst_c < .045
    assert worst_m+.001+.01 < .04 and worst_c+.001+.01 < .06
    print('feedback: %d turns amp %.3g, first pairs (+,-)=(%d,%d), '
          'max gaps (%d,%d), sum defects %.4g, max M/C error %.5f/%.5f'
          % (turns, amplitude, pairs[1], pairs[-1], *gaps, defect, worst_m, worst_c))


# Field equations on (q1,q2,a,b,w,M,C). The first three z values are
# angles on tori. The coupling A = F e_t^T with e_t the unit tangent.
def geometry(X):
    q = X[:2]
    rho = np.sqrt(q @ q)
    er, et = q/rho, np.array([-q[1], q[0]])/rho
    # Complex-step local extension of atan2 around the current radial ray.
    t0 = atan2(q[1].real, q[0].real)
    dt = np.arctan((q[1]*cos(t0)-q[0]*sin(t0))/(q[0]*cos(t0)+q[1]*sin(t0)))
    return rho, er, et, t0+dt


def connection(X):
    _, _, et, t = geometry(X)
    return np.outer(field(X[2:], gates(t)[0]), et)


def metric(X):
    T = np.eye(7, dtype=X.dtype)
    T[2:, :2] = -connection(X)
    return T.T @ T


def potential(X, eps):
    rho, _, _, t = geometry(X)
    x = 1/(rho-1)
    return np.exp(-x)*(.25/x**2+1-np.cos(t-np.log(x)))+.5*eps*(X[-2:] @ X[-2:])


def direct(X, velocity, H, eps):
    """Independent coordinate Euler-Lagrange calculation using complex step."""
    basis = np.eye(7)
    dU = np.array([potential(X+1j*STEP*e, eps).imag/STEP for e in basis])
    dg = np.array([metric(X+1j*STEP*e).imag/STEP for e in basis])
    work = .5*np.einsum('aij,i,j->a', dg, velocity, velocity)
    flux = np.einsum('aij,a,j->i', dg, velocity, velocity)
    return -3*H*velocity + np.linalg.solve(metric(X), work-flux-dU)


def coefficients(X):
    rho, er, et, t = geometry(X)
    x = 1/(rho-1)
    d = t-log(x)
    gr = x*x*(.25/x**2+2*sin(.5*d)**2+.5/x**3+sin(d)/x)
    G = exp(-x)*(gr*er+sin(d)/rho*et)
    z = X[2:]
    a, b, w, m, c = z
    g, dg = gates(t)
    F, Ft = field(z, g), field(z, dg)
    J = np.zeros((5, 5))
    J[2, 3] = .1*g[4]
    J[3] = K*g[0]*np.array([-.5*sin(a), -.5*sin(b), -DELTA*sin(w), -1., 0.])
    J[4] = K*g[3]*np.array([-.5*sin(a), -.5*sin(b), 0., -1., -1.])
    J[4, 4] -= K*g[2]
    return rho, er, et, G, F, Ft, J, np.outer(F, et)


def reduced(X, P, H, eps):
    """P=(v,sigma), compute rates and return Cartesian field velocities."""
    rho, er, et, G, F, Ft, J, A = coefficients(X)
    v, sig = P[:2], P[2:]
    B = (sig @ F)*np.array([-v[1], v[0]])/rho + (sig @ J @ sig)*et
    pin = eps*X[-2:]
    dv = -3*H*v-G+B-A[3:].T @ pin
    ds = -3*H*sig-(et @ v)*(J.T @ sig)
    ds[3:] -= pin
    return np.r_[v, A @ v+sig], np.r_[dv, ds]


def to_block(X, P):
    A = connection(X)
    v, sig = P[:2], P[2:]
    return np.r_[v-A.T @ sig, sig[:3], sig[3:]+A[3:] @ v]


def from_block(X, Y):
    """Y=(p,alpha,chi_m) with alpha vertical and chi_m=m'."""
    A = connection(X)
    Am = A[3:]
    v = np.linalg.solve(np.eye(2)+Am.T @ Am,
                        Y[:2]+A[:3].T @ Y[2:5]+Am.T @ Y[5:])
    return np.r_[v, Y[2:5], Y[5:]-Am @ v]


def blocked(X, Y, H, eps):
    rho, er, et, G, F, Ft, J, A = coefficients(X)
    p, alpha, chi = Y[:2], Y[2:5], Y[5:]
    Am = A[3:]
    P = from_block(X, Y)
    v, sig = P[:2], P[2:]
    dz = A @ v+sig
    vr, vt = er @ v, et @ v
    # p' has no explicit -eps*m force.  chi' has the SPD factor I+Am Am^T.
    dp = -3*H*p-G-et*(sig @ (Ft*vt-F*vr))/rho
    dalpha = -3*H*alpha-vt*(J[:, :3].T @ sig)
    dAv = (Ft*vt/rho+J @ dz)*vt-F*(vt/rho)*vr
    B = (sig @ F)*(et*vr-er*vt)/rho + (sig @ J @ sig)*et
    drive = dAv[3:]+Am @ (B-G)-vt*(J[:, 3:].T @ sig)
    dchi = -3*H*chi-eps*(np.eye(2)+Am @ Am.T) @ X[5:]+drive
    return np.r_[v, dz], np.r_[dp, dalpha, dchi]


def algebra():
    rng = np.random.default_rng(SEED+2)
    worst = np.zeros(6)
    count = 0
    for center in CENTERS:
        for delta in (-1.05, -.68, -.29, 0., .31, .72, 1.04):
            t = center+WIDTH*delta
            q = rng.uniform(1.05, 1.16)*np.array([cos(t), sin(t)])
            z = np.r_[rng.uniform(-pi, pi, 3), rng.uniform(-1.4, 1.4, 2)]
            X = np.r_[q, z]
            H = rng.uniform(-1.2, 1.2)
            P = rng.uniform(-.1, .1, 7)
            A = connection(X)
            assert np.linalg.eigvalsh(metric(X))[0] > 0
            Y = to_block(X, P)
            _, base = reduced(X, P, H, 0.)
            _, base_b = blocked(X, Y, H, 0.)
            for eps in (0., 1.e-7, .07):
                dX, dP = reduced(X, P, H, eps)
                dXb, dY = blocked(X, Y, H, eps)
                Xc, Pc = X+1j*STEP*dX, P+1j*STEP*dP
                ddX = np.r_[Pc[:2], connection(Xc) @ Pc[:2]+Pc[2:]].imag/STEP
                dYu = to_block(Xc, Pc).imag/STEP
                dE = (.5*(Pc @ Pc)+potential(Xc, eps)).imag/STEP
                pin = eps*X[-2:]
                e1 = np.r_[dP-base+np.r_[A[3:].T @ pin, np.zeros(3), pin]]
                e2 = dY-base_b+np.r_[np.zeros(5), (np.eye(2)+A[3:] @ A[3:].T) @ pin]
                error = np.array([max(abs(ddX-direct(X, dX, H, eps))),
                                  max(abs(from_block(X, Y)-P)),
                                  max(abs(np.r_[dYu-dY, dXb-dX])),
                                  max(abs(e1)), max(abs(e2)), abs(dE+3*H*(P @ P))])
                worst = np.maximum(worst, error)
                count += 1
    assert max(worst) < 5.e-9, worst
    print('feedback: %d points, max coord %.3g inverse %.3g block %.3g '
          'pin %.3g/%.3g dissipation %.3g' % (count, *worst))


def integrate_gravity(eps, block):
    """A short real-time solution during an active writing window."""
    a0, mu, lam = .95, .12, 3.
    t = CENTERS[0]-.16
    q = 1.1*np.array([cos(t), sin(t)])
    X0 = np.r_[q, .4, -.83, 1.4, .72, -.34]
    P0 = np.r_[.002, .008, -.002, .001, .003, .004, -.001]
    E0 = .5*(P0 @ P0)+potential(X0, eps)
    p0 = sqrt(6/a0**2-2*lam-3*(mu/a0)**2-2*E0)
    state = np.r_[0., 0., mu, 0., X0, to_block(X0, P0) if block else P0, 0.]

    def rhs(s, y):
        u, H, marker, speed = y[:4]
        X, Z = y[4:11], y[11:18]
        dX, dZ = (blocked if block else reduced)(X, Z, H, eps)
        P = from_block(X, Z) if block else Z
        kin = P @ P
        aa = a0*exp(u)
        dH = (lam+potential(X, eps)-kin-(p0*exp(-3*u))**2-speed**2)/3-H*H
        return np.r_[H, dH, speed, -3*H*speed-3*marker/aa**2, dX, dZ, 3*H*kin]

    times = np.linspace(0., 3., 101)
    sol = solve_ivp(rhs, (0., times[-1]), state, t_eval=times, method='DOP853',
                    max_step=.06, atol=1.e-14, rtol=4.e-13)
    assert sol.success
    history = []
    worst = np.zeros(2)
    for y in sol.y.T:
        u, H, marker, speed = y[:4]
        X, Z = y[4:11], y[11:18]
        assert 1.04 < np.linalg.norm(X[:2]) < 1.16 and max(abs(X[-2:])) < 1.5
        P = from_block(X, Z) if block else Z
        history.append(np.r_[y[:11], P])
        aa = a0*exp(u)
        E = .5*(P @ P)+potential(X, eps)
        full = E+.5*((p0*exp(-3*u))**2 + speed**2+3*(marker/aa)**2)
        worst = np.maximum(worst, [abs(3*(H*H+1/aa**2)-lam-full), abs(E+y[-1]-E0)])
    return np.asarray(history), worst


def finite_windows():
    for eps in (0., 1.e-5, .0125):
        a, wa = integrate_gravity(eps, False)
        b, wb = integrate_gravity(eps, True)
        err = np.max(abs(a-b))
        worst = np.maximum(wa, wb)
        assert max(err, *worst) < 2.e-10
        print('feedback: eps %.6g, two forms %.3g, gravity %.3g, energy %.3g'
              % (eps, err, *worst))


if __name__ == '__main__':
    square_and_pulses()
    stress(0.)
    stress(2.e-6)
    algebra()
    finite_windows()
