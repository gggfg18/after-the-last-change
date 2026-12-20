"""Same-past closed cosmologies, x=alpha*eta. No time-of-run dependencies.

These are checks at finite points and a Monte Carlo cross-check, not proofs
of smooth pasting, maximality or equality in law of infinite causal sets.
"""
import math
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import expit
from scipy.optimize import brentq

L, alpha = 8/5, 1/1000
pi = math.pi


def close(x, y, tol=8e-11):
    np.testing.assert_allclose(x, y, atol=tol, rtol=tol)


def h(s):
    if s <= 0:
        return 0.
    if s >= .5:
        return 1.
    return expit(-4/s + 4/(.5-s))


def hprime(s):
    if not 0 < s < .5:
        return 0.
    z = -4/s + 4/(.5-s)
    return expit(z)*expit(-z)*(4/s**2 + 4/(.5-s)**2)


# The part of the past after s=1/2 in the backward variable s=-x
# solves the forced oscillator exactly with constant force 1.
sol = solve_ivp(lambda s, y: [y[1], h(s)-y[0]], (0, .5), [1., 0.],
                method='DOP853', atol=2e-14, rtol=2e-13, max_step=.005,
                dense_output=True)
assert sol.success
r0, v0 = sol.y[:, -1]
assert math.hypot(r0-1, v0) <= .5


def past(s):
    if s <= .5:
        r, v = sol.sol(s)
    else:
        c, z = math.cos(s-.5), math.sin(s-.5)
        r, v = 1+(r0-1)*c+v0*z, -(r0-1)*z+v0*c
    return r, v, h(s), hprime(s)


for s in (.01, .15, .24, .25, .34, .49, .5, 1., 10., 99.):
    for k, op in enumerate((math.sin, math.cos)):
        val = quad(lambda u: op(s-u)*(1-h(u)), 0, min(s, .5),
                   epsabs=3e-14, epsrel=2e-13)[0]
        close(past(s)[k], (1-k)-val, 3e-12)
close(past(.5), past(.5+2*pi))


def data(kind, x):
    """Return R, derivative, F=R''+R, F' in the local parameter (s or x)."""
    if kind == 'past':
        return past(x)
    d = L-x
    if kind == 'A':
        y = -4*d/(L*x)
        g = -math.cos(L)*math.exp(y)
        # Retain relative accuracy close to the simple zero.
        r = 2*math.sin((x+L)/2)*math.sin(d/2)-math.cos(L)*math.expm1(y)
        w, wp, wpp = 4/x**2, -8/x**3, 24/x**4
    else:
        g = math.exp(-4/x)/d
        r = math.cos(x)+g
        w, wp, wpp = 4/x**2+1/d, -8/x**3+1/d**2, 24/x**4+2/d**3
    v = -math.sin(x)+w*g
    F = g*(1+w*w+wp)
    Fp = w*F+g*(2*w*wp+wpp)
    return r, v, F, Fp


def state(kind, x):
    r, v, F, Fp = data(kind, x)
    assert r > 0 and F > 0
    u = (-1 if kind == 'B' else 1)*math.sqrt(2*F/r)
    du = .5*u*(Fp/F-v/r)
    V = 3*(v*v+r*r)-r*F
    Vphi = (5*v*F-r*Fp)/u
    return r, v, F, u, du, V, Vphi


def diff(f, x, step):
    return (f(x-2*step)-8*f(x-step)+8*f(x+step)-f(x+2*step))/(12*step)


for kind in ('past', 'A', 'B'):
    grid = np.linspace(.01, 3*pi if kind == 'past' else L-.01, 850)
    if kind != 'past':
        grid = np.r_[grid, L-np.geomspace(.01, 1e-9, 241)]
    margin = []
    for x in grid:
        r, v, F, u, du, V, force = state(kind, x)
        if kind == 'A':
            assert v < 0
        if kind == 'past':
            assert .5 <= r <= 1.5
        assert V/r**2 > -1e5
        # Isotropic stress in an orthonormal frame, signature -+++.
        metric = np.diag([-1., 1., 1., 1.])
        pulled = np.diag([0., r*r, r*r, r*r])
        q = np.trace(metric@pulled)/3
        wave = 2*(1-alpha**2)*(pulled-1.5*q*metric)
        close(wave.diagonal()/r**2, (1-alpha**2)*np.array([3., -1., -1., -1.]))
        kin = .5*alpha**2*r*r*u*u
        rho = wave[0, 0]+kin+alpha**2*V
        press = wave[1, 1]+kin-alpha**2*V
        margin.append((rho-abs(press))/rho)
        assert rho >= abs(press)
        H2 = alpha**2*v*v
        Hdot = -alpha**2*r*(F-r)
        close(3*(H2+r*r), rho)
        close(2*(r*r-Hdot), rho+press)
        # Homogeneous Klein-Gordon in the rescaled parameter.
        lhs = (du, -2*v*u/r, force/r**2)
        assert abs(sum(lhs)) < 4e-13*max(1., sum(map(abs, lhs)))
        # Physical density lambda*q^2 times the spacetime volume factor.
        close(q*q/r**4, 1.)
    # Numerical differentiation independent of analytic expressions for F'
    # and for the force dV/dphi. Avoid flat endpoints and pole cancellation.
    xs = [.205, .238, .267, .39, .53, .86, 1.12, 1.44, 1.557]
    for x in xs:
        step = 2e-5
        r, v, F, u, du, V, force = state(kind, x)
        for i, exact in [(0, v), (1, F-r), (3, du), (5, force*u)]:
            close(diff(lambda z: state(kind, z)[i], x, step), exact, 8e-9)
    print(kind, 'Einstein, wave, KG, volume density and DEC pass;',
          'minimum sampled (rho-|p|)/rho = %.7g' % min(margin))


# On both future branches and in the common past, the field velocity and
# the force vanish at zero. The force/field ratio is unbounded.
for kind in ('past', 'A', 'B'):
    xs = [.15, .09, .05, .025]
    forces = [abs(state(kind, x)[6]) for x in xs]
    fields = [quad(lambda z: abs((-1 if kind == 'B' else 1) *
                                  math.sqrt(2*data(kind, z)[2]/data(kind, z)[0])),
                   x/4, x, epsabs=1e-80, epsrel=2e-11)[0] for x in xs]
    # The omitted (0,x/4) tail is exponentially small, used only for ratios.
    assert np.all(np.diff(forces) < 0) and np.all(np.diff(fields) < 0)
    assert np.all(np.diff(np.array(forces)/fields) > 0)
    assert forces[-1] < 1e-25 and fields[-1] < 1e-31


k = math.sin(L)+4*math.cos(L)/L**2
c = math.exp(-4/L)
assert k > 0
for d in (1e-5, 1e-7):
    x = L-d
    r, v, F, u, du, V, force = state('A', x)
    close(r/d, k, 5*d)
    close(V, 3*k*k, 12*d)
    r, v, F, u, du, V, force = state('B', x)
    close(d*r, c, 2*d)
    close(d*d*v, c, 2*d)
    close(d*u, -2, 6*d)
    close(V*d**4, c*c, 5*d)
    close(force*d**4, -2*c*c, 5*d)


def proper_piece(kind, d):
    return quad(lambda z: 1/data(kind, L-z)[0], d, 2*d, epsabs=1e-15,
                epsrel=5e-10)[0]/alpha


for d in (1e-5, 1e-7):
    close(proper_piece('A', d)*alpha*k, math.log(2), 4*d)
    close(proper_piece('B', d)*alpha*c/d**2, 1.5, 10*d)
print('Common flat departure, force ratios and opposite proper-time tails pass')


# On a unit 3-sphere only the latest pi of conformal time can contain maxima,
# relative to the latest point. Earlier points precede that point.
V3, intensity = 2*pi*pi, .03
G = lambda s: pi*(s*s-math.sin(s)**2)
mean = intensity*V3*quad(lambda s: math.exp(-intensity*G(s)), 0, pi)[0]
greatest = math.exp(-intensity*pi**3)
mean += greatest
close(quad(lambda s: 4*pi*s*math.sin(s)**2, 0, pi)[0], pi**3)
gen = np.random.default_rng(510923)
ntrials = 24000
sizes = gen.poisson(intensity*pi*V3, ntrials)+1
maxima = np.empty(ntrials, dtype=int)
for n in np.unique(sizes):
    mask = (sizes == n)
    k = np.count_nonzero(mask)
    coords = gen.normal(size=(k, n, 4))
    coords /= np.linalg.norm(coords, axis=2, keepdims=True)
    age = gen.random((k, n))*pi
    age[:, 0] = 0
    gap = age[:, :, None]-age[:, None, :]
    gram = coords@coords.transpose(0, 2, 1)
    past_of = (gap > 0) & (np.cos(gap) <= gram)
    maxima[mask] = (~past_of.any(axis=2)).sum(axis=1)
assert np.all(maxima >= 1)
for obs, exact in [(maxima, mean), (maxima == 1, greatest)]:
    assert abs(np.mean(obs)-exact) < 5*np.std(obs)/math.sqrt(ntrials)
print('S3 frontier E[M] exact %.8f sampled %.8f; P(greatest) exact %.8f sampled %.8f'
      % (mean, np.mean(maxima), greatest, np.mean(maxima == 1)))


def ball(r):
    """Volume fraction, not volume, on the unit S3."""
    z = np.clip(r, 0., pi)
    t = z*z
    return np.where(z < .02,
                    z**3*(2/3+t*(-2/15+t*(4/315-2*t/2835))),
                    z-np.sin(2*z)/2)/pi


def R_at(kind, s):
    """Conformal depth s in [0,300], so x=L-alpha*s is positive."""
    d = alpha*s
    x = L-d
    if kind == 'A':
        return (2*np.sin((x+L)/2)*np.sin(d/2)
                -math.cos(L)*np.expm1(-4*d/(L*x)))
    return np.cos(x)+np.exp(-4/x)/d


def beta_table(kind, beta, n):
    """Nested Gauss integration. For each s, split the depth u of a
    descendant at s-pi and integrate in sqrt(u). The beta=7/4, 9/4
    endpoint singularities of h are at worst order -1/2.
    """
    nodes, weights = np.polynomial.legendre.leggauss(n)
    p, w = (1+nodes)/2, weights/2

    def density(s):
        return intensity*V3*R_at(kind, s)**(2*beta-4)

    def H(s):
        # u=s*p^2. For s=0 avoid R_at('B',0).
        u = np.asarray(s)[..., None]*p**2
        return np.sum(2*np.asarray(s)[..., None]*p*w*
                      density(np.where(u == 0, 1., u)), axis=-1)

    def cone(s):
        base = np.maximum(0., np.asarray(s)-pi)
        width = (np.sqrt(s)-np.sqrt(base))[..., None]
        t = np.sqrt(base)[..., None]+p*width
        z = np.asarray(s)[..., None]-t*t
        return H(base)+np.sum(2*t*width*w*density(t*t)*ball(z), axis=-1)

    def statistics(cuts):
        # Return expected counts of exactly 0 through 24 descendants
        # and two independent evaluations of the series at z=1/4.
        vals = np.zeros(25)
        laplace = 0.
        for lo, hi in zip(cuts[:-1], cuts[1:]):
            s = lo+(hi-lo)*p*p
            dh = 2*(hi-lo)*p*w*density(s)
            v = cone(s)
            pmf = np.exp(-v)
            for j in range(len(vals)):
                vals[j] += np.sum(dh*pmf)
                pmf = pmf*v/(j+1)
            laplace += np.sum(dh*np.exp(-.75*v))
        gen = np.sum(vals*.25**np.arange(25))
        assert abs(gen-laplace) <= .25**25*H(300)+1e-11
        return vals

    counts = statistics([0, .01, .1, 1, pi, 4, 8, 16, 32, 64, 120, 200, 300])
    # For u>=150, .12<=R<=1.58, including the common past.
    # Hence h(s)/h(s-pi)<9 on s>=300. This gives a tail bound
    # for the *first* entry by changing variables to H(s-pi).
    assert 9*math.exp(-H(300-pi)) < 1e-11

    def check_inverse(s):
        # Evaluate the integral in cumulative intensity via independent
        # scalar root finding. Match ball saturation explicitly at pi.
        mass = H(s)
        edge = H(max(0., s-pi))
        targets = edge+(mass-edge)*p**3
        y = np.array([brentq(lambda u: H(u)-q, 0., s, xtol=2e-15)
                      for q in targets])
        dw = (mass-edge)*3*p**2*w
        def reconstruction(base, previous):
            return edge+np.sum(dw*ball(base-previous))
        val = reconstruction(s, y)
        close(val, cone(s), 4e-10)
        # Uniform shifts cannot be seen in differences. By contrast,
        # a strictly increasing offset has a strict maximum at mass.
        close(val, reconstruction(s+1.5, y+1.5))
        trial = reconstruction(s+.04, y+.04*targets/mass)
        assert trial > val+1e-10

    if n >= 64:
        for s in (.7, 2.5, 6.):
            check_inverse(s)
    return counts


for beta in (7/4, 2., 9/4):
    totals = []
    for kind in ('A', 'B'):
        coarse = beta_table(kind, beta, 40)
        refined = beta_table(kind, beta, 80)
        close(coarse, refined, 2e-9)
        totals.append(refined[0])
    if beta == 2.:
        close(totals, [mean, mean])
    else:
        assert abs(totals[0]-totals[1]) > .1
    print('beta %.2f E[M0] A %.8f B %.8f; moment and inverse checks pass'
          % (beta, *totals))
