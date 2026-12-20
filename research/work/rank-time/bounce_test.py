"""Cross-checks for E4-E6, F2/F4/F6, G2-G4. Finite tests, not proofs."""
from math import cos, cosh, erfc, exp, log, pi, sin, sqrt

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import expit

c = sqrt(1.5)
M = pi*pi/6
Hmax = sqrt(3)/2


def integrate(f, lo, hi):
    return quad(f, lo, hi, epsabs=3e-12, epsrel=3e-12, limit=120)[0]


def root(f, lo, hi):
    return brentq(f, lo, hi, xtol=2e-14, rtol=2e-14)


def background():
    # Solve the second-order equation in each direction independently.
    def ode(s, Y):
        a, k, _ = Y
        return k, .75*a-.5/a**5, c/a**3

    branches = []
    for bound in (-7., 7.):
        sol = solve_ivp(ode, (0, bound), [1., 0., 0.], method="DOP853",
                        dense_output=True, max_step=.065, rtol=1e-13, atol=1e-14)
        assert sol.success
        branches.append(sol.sol)

    def state(s):
        return branches[int(s >= 0)](s)

    # First integral, with a=sec(theta) and signed theta. This removes
    # the turning-point singularity and gives a regular phi endpoint.
    def L(theta):
        u = sin(theta)**2
        return sqrt(1+3*u-u*u)

    def age(theta):
        return integrate(lambda x: 2/(cos(x)*L(x)), 0., theta)

    def scalar(theta):
        return integrate(lambda x: 2*c*cos(x)**2/L(x), 0., theta)

    for theta in np.linspace(-1.55, 1.55, 51):
        s = age(theta)
        a, k, phi = state(s)
        assert abs(a*cos(theta)-1) < 1e-11
        assert abs(k/a-sin(theta)*L(theta)/2) < 1e-11
        assert abs(phi-scalar(theta)) < 1e-11
        assert a+1e-12 >= cosh(s/2) and abs(k/a) <= Hmax
        assert abs((k/a)**2-.75+1/a**2-.25/a**6) < 1e-11

    # Use only scalar readings as integration limits and invert phi
    # from the ODE data, independently of the angle quadrature.
    def calibration(phi):
        s = root(lambda z: state(z)[2]-phi, -7., 7.)
        return state(s)[0]**3/c

    for s, t in ((-1.4, .85), (0., 1.), (1., 1.25), (1.25, M)):
        val = integrate(calibration, state(s)[2], state(t)[2])
        assert abs(val-(t-s)) < 3e-11
    upper = scalar(pi/2)
    finite = scalar(root(lambda x: age(x)-M, 0., 1.55))
    assert abs(finite-state(M)[2]) < 1e-11 and upper > finite
    print("E4-E6/G3: 51 age checks, 4 scalar calibrations;"
          f" phi(pi^2/6)={finite:.9f}, phi(+)={upper:.9f}, gap={upper-finite:.9f}")
    return state


def bump(x):
    return exp(4-1/(x*(1-x))) if 0 < x < 1 else 0.


area = integrate(bump, 0., 1.)


def rho_jet(x):
    if not 0 < x < 1:
        return np.zeros(3)
    h = x*(1-x)
    first = (1-2*x)/h**2
    second = -2/h**2-2*(1-2*x)**2/h**3
    return (bump(x)/area)*np.array([1., first, first**2+second])


def pulse(t):
    j = int(t//2)+1
    return bump(t-2*(j-1))/(area*j*j)


def S(t):
    # d_j = j^-2, t>=0.
    j = int(t//2)+1
    x = t-2*(j-1)
    return sum(1/i**2 for i in range(1, j))+integrate(bump, 0., min(x,1.))/(area*j*j)


def parallel(state):
    # Follow a path that reverses label direction and crosses rank-three
    # bands. xi is its body velocity on SU(2) with unit round metric.
    def path(u):
        t = u+.24*sin(6*u)
        tp = 1+1.44*cos(6*u)
        xi = np.array([.42*cos(2*u), .36*sin(3*u), .23])
        return t, tp, xi

    def transport(u, Y):
        s, gamma, x, y, z, _, _ = Y
        t, tp, xi = path(u)
        sp = pulse(t)*tp
        a, k, _ = state(s)
        xyz = np.array([x, y, z])
        h = gamma*sp-a*(xyz@xi)
        # D_u w=0 using the full boost and spatial rotation connection.
        gp = -k*(xyz@xi)
        wp = -k*gamma*xi-np.cross(xi, xyz)
        return sp, gp, *wp, (k/a)*h/gamma, abs(h)

    lo, hi = .16, 5.6
    w0 = np.array([.1, .2, -.15])
    initial = [S(path(lo)[0]), sqrt(1+w0@w0), *w0, 0., 0.]
    ref = state(initial[0])[0]*initial[1]
    sol = solve_ivp(transport, (lo,hi), initial, dense_output=True,
                    method="DOP853", max_step=.025, rtol=3e-11, atol=1e-12)
    assert sol.success
    cases = set()
    for u in np.linspace(lo,hi,93):
        t, tp, xi = path(u)
        s, gamma, x, y, z, integral, bound = sol.sol(u)
        a, k, phi = state(s)
        assert abs(s-S(t)) < 1e-8 and abs(phi-state(S(t))[2]) < 1e-8
        assert abs(gamma**2-x*x-y*y-z*z-1) < 1e-9 and gamma >= 1
        assert abs(log(a*gamma/ref)-integral) < 1e-9
        assert abs(integral) <= Hmax*bound+1e-9
        sp = pulse(t)*tp
        cases.add((np.sign(sp), np.sign(a*a*(xi@xi)-sp*sp)))
    assert {(-1.,1.),(0.,1.),(1.,-1.),(1.,1.)} <= cases
    print("F2: parallel transport and log(a Gamma) bound at 93 points including reversals and stops")

def thresholds():
    # Exact exponents converted to numerical dyadic-block comparisons.
    starts = [8, 32, 128, 512, 2048]
    for b, r in ((2,1),(3,1),(3,2),(5,3),(5,4),(5,5)):
        mass = [sum(j**(-b/(r+1)) for j in range(n,2*n)) for n in starts]
        if b == r+1:
            assert all(u > log(2.) for u in mass)
        elif b > r+1:
            assert mass[-1] < .29*mass[0]
        else:
            assert mass[-1] > 2*mass[0]

    # Recompressed pulses: net age and derivative norms after the
    # coordinate change. widths j^-5/4 give a C1 example for j^-3.
    for j in (1, 4, 16, 64, 256):
        d, w = j**(-3.), j**(-1.25)
        value = integrate(lambda v: d/w*bump(v/w)/area, 0., w)
        assert abs(value/d-1) < 3e-8
        assert abs(d/w**2-j**(-.5)) < 1e-13
        assert abs(d/w**3-j**.75) < 1e-11
    # Geometric durations and summable polynomial widths. Any fixed
    # derivative order is eventually dominated by the exponential.
    for k in range(9):
        coeff = [2.**(-j)*j**(2*(k+1)) for j in (128,256,512)]
        assert coeff[0] > coeff[1] > coeff[2] and coeff[-1] < 1e-95
    print("F4/F6: 6 dyadic threshold checks; recompressed ages and 9 derivative scales passed")


def regular_age(t):
    # Integral of the strictly positive reference lapse on (0,t).
    if t == 0.:
        return 0.
    return t*exp(-1/t**2)-sqrt(pi)*erfc(1/t)


def regular_jet(t):
    if t == 0.:
        return np.zeros(3)
    return exp(-1/t**2)*np.array([1., 2/t**3, 4/t**6-6/t**4])


def cutoff_jet(t, delta):
    x = t/delta-1
    if not 0 < x < 1:
        return np.array([float(x>=1), 0., 0.])
    f = expit(1/(1-x)-1/x)
    z1 = (1/(1-x)**2+1/x**2)/delta
    z2 = (2/(1-x)**3-2/x**3)/delta**2
    return np.array([f, f*(1-f)*z1, f*(1-f)*(z2+(1-2*f)*z1*z1)])


def target_jet(t):
    j = int(t//2)+1
    return rho_jet(t-2*(j-1))/(j*j)


def closures(state):
    norms = []
    for epsilon, delta in ((.1,.02), (.02,.015), (.004,.01), (.0008,.008)):
        def jet(t):
            ref = regular_jet(t)
            d, dp, dpp = target_jet(t)+(epsilon-1)*ref
            g, gp, gpp = cutoff_jet(t, delta)
            return ref+np.array([d*g, dp*g+d*gp, dpp*g+2*dp*gp+d*gpp])

        # All sample labels below are outside the matching layer. Its
        # small integral correction is included in every cumulative age.
        adjust = integrate(lambda t: jet(t)[0]-pulse(t)-epsilon*regular_jet(t)[0],
                           0., 2*delta)
        grid = np.r_[np.linspace(0, 6., 401), np.linspace(delta,2*delta,49)]
        err = np.max([abs(jet(t)-target_jet(t)) for t in grid], axis=0)
        physical = []
        for t in (.12, .25, .58, 1., 1.44, 2., 2.5, 3.8, 4.5, 5.7):
            t0 = S(t)
            age = t0+epsilon*regular_age(t)+adjust
            f = root(lambda y: regular_age(y)-age, .08, 8.)
            ref = regular_jet(f)
            fp = jet(t)[0]/ref[0]
            assert fp > 0 and abs(regular_age(f)-age) < 1e-12
            # Cross-check inverse-map derivative using centered differences.
            def inv(x):
                v = S(x)+epsilon*regular_age(x)+adjust
                return root(lambda y: regular_age(y)-v, .08, 8.)
            h = 1e-5
            assert abs((inv(t+h)-inv(t-h))/(2*h)-fp) < 2e-6
            a, k, phi = state(regular_age(f))
            b, l, psi = state(t0)
            physical.append(max(abs(a-b),abs(k-l),abs(phi-psi),abs(c/a**3-c/b**3)))
        norms.append([*err,max(physical)])
    norms = np.array(norms)
    assert np.all(norms[1:] < .3*norms[:-1]) and np.max(norms[-1]) < .02

    # G4: a regular arc of the reference crosses the first critical
    # value phi(1) of the target. Give a lower bound on the slope on
    # the full arc by monotonicity of N0 and a, independently of samples.
    left = root(lambda t: regular_age(t)-.9, .2, 5.)
    right = root(lambda t: regular_age(t)-1.1, .2, 5.)
    margin = min(state(1.)[2]-state(.9)[2], state(1.1)[2]-state(1.)[2])
    slope = regular_jet(left)[0]*c/state(1.1)[0]**3
    assert min(margin,slope) > .07490
    assert all(S(x) == 1 and pulse(x) == 0 for x in (1.,1.5,2.))
    for t in np.linspace(left,right,51):
        assert regular_jet(t)[0]*c/state(regular_age(t))[0]**3 >= slope-1e-11
    print("G2/G4: 4 compact-window approximations; reverse scalar"
          " C1 obstruction at phi(1) exceeds 0.07490")


if __name__ == "__main__":
    solution = background()
    parallel(solution)
    thresholds()
    closures(solution)
