"""Finite checks for recovery using a scalar relation on the initial S^3.

Run with python -B -W error. The finite contact sets, samples, and optimizers
check formulae; they do not justify the continuum or all-observer quantifiers.
All inputs are generated locally, with no user data or random external source.
"""
from math import (acos, asinh, atan, atan2, cos, cosh, exp, log, pi, sin,
                  sinh, sqrt, tan)

import numpy as np
from numpy.linalg import norm
from scipy.optimize import brentq, minimize, minimize_scalar


SEED = 397041
J = np.diag([-1., 1., 1., 1., 1.])
E = np.eye(5)
errors = {}


def check(key, actual, expected, tol=2.e-10):
    err = float(np.max(np.abs(np.asarray(actual)-np.asarray(expected)) /
                       (1.+np.abs(np.asarray(expected)))))
    assert err < tol, (key, actual, expected, err)
    errors[key] = max(errors.get(key, 0.), err)


def unit(rng, axis=None):
    v = rng.normal(size=4)
    if axis is not None:
        v -= (v@axis)*axis
    return v/norm(v)


def boost(axis, xi):
    g = np.eye(5)
    g[0, 0] = cosh(xi)
    g[1:, 0] = g[0, 1:] = sinh(xi)*axis
    g[1:, 1:] += (cosh(xi)-1.)*np.outer(axis, axis)
    return g


def transform(rng):
    r = np.eye(5)
    r[1:, 1:] = np.linalg.qr(rng.normal(size=(4, 4)))[0]
    g = boost(unit(rng), rng.uniform(-1.5, 1.5)) @ r
    check("Lorentz", g.T@J@g, J)
    return g


def project(g, x):
    p = g@np.r_[1., x]
    return p[1:]/p[0]


def angle(x, y):
    return 2*atan2(norm(x-y), norm(x+y))


def stamp(U, Y):
    return atan2(1., -U@J@Y)


def Uof(v):
    return np.r_[sqrt(1.+v@v), v]


def rowcap(x, t):
    return np.r_[cos(t), x]/sin(t)


def recover_radius(xi):
    """Return the maximizing cosine and the sup norm kernel distance."""
    C = cosh(xi)
    y = (C+sqrt(C*C+8))/2
    D = (y+sqrt(y*y-4))/2
    z = D*D
    return 1./sqrt(1.+z+z*z), 2*(z*z-1.)/(z*z+z+1.)


def inverse_error(eta):
    assert 0 <= eta < 1.
    z = (eta+sqrt(4.-3.*eta*eta))/(2.*(1.-eta))
    # Write acosh(C) = 2 asinh(sqrt((C-1)/2)) to retain tiny angles.
    r = sqrt(z)
    C = (z*z+1.)/(r*(z+1.))
    s = (r-1.)*sqrt((r*r+r+1.)/(2*r*(z+1.)))
    check("inverse C", 1.+2.*s*s, C)
    return 2.*asinh(s), atan(s)


def kernel(U, p, q):
    return 1.+(p@J@q)/((U@J@p)*(U@J@q))


def norms(rng):
    # Direct evaluation, independent scalar optimization, polynomial root,
    # and closed form for both the kernel and date displacement.
    prev = -1.
    for xi in np.linspace(0., 3.6, 73):
        C, S = cosh(xi), sinh(xi)
        c, delta = recover_radius(xi)
        assert delta > prev
        prev = delta
        dif = lambda u: 2*(1.-u*u)*(1.-1./(C+S*u)**2)
        calc = minimize_scalar(lambda v: -dif(v), bounds=(0., 1.),
                               method='bounded', options={'xatol': 1.e-12})
        assert calc.success
        check("kernel sup", -calc.fun, delta)
        if xi > 0:
            def poly(v):
                D = C+S*v
                return v*(D**3-D)-S*(1.-v*v)
            z = brentq(poly, 0., 1., xtol=1.e-14)
            check("root", z, c)
            # Independent root enumeration of the quartic in c.
            roots = np.roots([S**3, 3*C*S*S, 3*C*C*S, C**3-C, -S])
            admissible = [z.real for z in roots if abs(z.imag) < 1.e-8
                          and 0. <= z.real <= 1.]
            assert len(admissible) == 1
            check("root", admissible[0], c)
        e = unit(rng)
        n = unit(rng, e)
        g = boost(e, xi)
        U = boost(e, -xi)[:, 0]
        x = c*e+sqrt(1.-c*c)*n
        y = c*e-sqrt(1.-c*c)*n
        check("witness", project(g, x)@project(g, y)-x@y, delta)
        check("witness", (g@J@g.T), J)
        A = 2*atan(sinh(xi/2))
        t = 2*atan(exp(xi/2))
        check("date sup", t-stamp(U, rowcap(e, t)), A)
        optimum = minimize_scalar(
            lambda t: stamp(U, rowcap(e, t))-t,
            bounds=(1.e-9, pi-1.e-9), method='bounded',
            options={'xatol': 1.e-12})
        assert optimum.success
        check("date sup", -optimum.fun, A)
        check("inverse", inverse_error(delta/2.), [xi, A/2.])
        for _ in range(50):
            p, q = unit(rng), unit(rng)
            hit = project(g, p)@project(g, q)
            check("Gram", kernel(U, np.r_[1., p], np.r_[1., q]), hit)
            assert abs(hit-p@q) <= delta+2.e-12
            # A midpoint report is compatible with both candidate kernels.
            center = .5*(hit+p@q)
            assert max(abs(hit-center), abs(center-p@q)) <= delta/2+2.e-12
            t = rng.uniform(.001, pi-.001)
            assert abs(t-stamp(U, rowcap(p, t))) <= A+2.e-12
    for eta in [0., .0001, .01, .1, .4, .9, .999, 1.-1.e-8]:
        xi, r = inverse_error(eta)
        check("inverse", recover_radius(xi)[1]/2., eta)
        check("inverse", atan(sinh(xi/2)), r)
    small = 1.e-4
    check("slope", recover_radius(small)[1]/small, 8./(3.*sqrt(3.)), 1.e-7)
    print("73 boosts, 72 quartics, 3650 point pairs, 8 inverse errors")


def cap_rows(rng):
    # Each row specifies which center it belongs to.
    # A cap boundary in three dimensions determines a hyperplane in R^4.
    for i in range(100):
        t = rng.uniform(.22, pi-.22)
        g = transform(rng)
        drow = []
        Yrow = []
        for _ in range(2):
            x = unit(rng)
            p = g@np.r_[1., x]
            p *= rng.uniform(.1, 5.)
            center = p[1:]/p[0]
            sample = []
            for _ in range(9):
                y = cos(t)*x+sin(t)*unit(rng, x)
                sample.append(project(g, y))
            circles = np.column_stack([np.ones(len(sample)), sample])
            _, d, v = np.linalg.svd(circles@J)
            assert d[-1] < 1.e-10 < d[-2]
            u = v[-1]
            Y = u * (np.sign(p@J@u)/sqrt(u@J@u))
            check("cap boundary", Y, g@rowcap(x, t))
            assert Y@J@np.r_[1., center] > 0.
            for _ in range(30):
                y = unit(rng)
                assert (x@y >= cos(t)) == (Y@J@np.r_[1., project(g, y)] >= 0.)
            D = p/(p@J@Y)
            drow.append(D)
            Yrow.append(Y)
            for a in [tan(t/2), .25, 2.]:
                u = (.5*(1.+a*a)*D-Y)/a
                check("single row unit", u@J@u, -1.)
                assert u[0] > 0.
                check("single row fit", stamp(u, Y), 2*atan(a))
                if a == tan(t/2):
                    check("single row known", u, g[:, 0])
        d = drow[0]-drow[1]
        k = d@(Yrow[0]-Yrow[1])/(d@d)
        a = sqrt(2*k-1)
        check("two rows", 2*atan(a), t)
        check("two rows", (k*drow[0]-Yrow[0])/a, g[:, 0])
        # Angular-distance transfer along the two poles of a boost.
        b = .1+(i % 20)/12.
        h = boost(E[1, 1:], b)
        for sign in [-1., 1.]:
            o = sign*E[1, 1:]
            z = cos(t)*o+sin(t)*E[2, 1:]
            out = angle(project(h, o), project(h, z))
            check("threshold shift", out, 2*atan(exp(-sign*b)*tan(t/2)))
            assert sign*(out-t) < 0
        assert angle(project(h, E[2, 1:]), project(h, -E[2, 1:])) < pi
    print("200 recovered cap boundaries, 6000 binary checks, 100 unknown thresholds")


def objective(U, p, q):
    return ((p@J@U)*(q@J@U))/(-np.einsum('ij,ij->i', p@J, q))


def minimax(rng):
    # K(x,y) = (x.y) cos(beta*(x1-y1)) is a Gram kernel. For beta=0
    # and for 0<beta<pi/4 its half-range superlevel set of 1-K is
    # exactly x.y <= 0. The finite orthogonal contacts force its center.
    for i in range(12):
        beta = [0., .36, .70][i % 3]
        g = transform(rng)
        r = np.linalg.qr(rng.normal(size=(4, 4)))[0]
        contacts = [(x, y) for x in np.vstack([r, -r])
                    for y in np.vstack([r, -r]) if abs(x@y) < 1.e-12]
        assert len(contacts)==48
        points = [(E[2, 1:], -E[2, 1:])]
        points.extend(contacts)
        for _ in range(50):
            x, y = unit(rng), unit(rng)
            link = (x@y)*cos(beta*(x[0]-y[0]))
            assert (link <= 0.) == (x@y <= 0.)
            if link <= 0.:
                points.append((x, y))
        x, y = (np.array(v) for v in zip(*points))
        p = np.column_stack([np.ones(len(x)), x])@g.T
        q = np.column_stack([np.ones(len(x)), y])@g.T
        p *= rng.uniform(.2, 3., (len(p), 1))
        q *= rng.uniform(.2, 3., (len(q), 1))
        check("reference", objective(g[:, 0], p, q),
              1./(1.-np.einsum('ij,ij->i', x, y)))
        F = lambda u: max(objective(u, p, q))
        check("minimum", F(g[:, 0]), 1.)
        # Numerical epigraph minimization, starting without the answer.
        s = np.r_[np.zeros(4), 1.+F(E[0])]
        def constraint(z):
            return z[-1]-objective(Uof(z[:4]), p, q)
        result = minimize(lambda z: z[-1], s, method='SLSQP',
                          constraints={'type':'ineq', 'fun':constraint},
                          options={'ftol': 2.e-12, 'maxiter': 500})
        assert result.success, result.message
        check("optimizer", Uof(result.x[:4]), g[:, 0], 5.e-7)
        check("optimizer", result.fun, 1., 5.e-7)
        for _ in range(60):
            U, V = (Uof(rng.normal(size=4)) for _ in range(2))
            M = (U+V)/sqrt(-(U+V)@J@(U+V))
            assert F(M)<.5*(F(U)+F(V))
            assert F(U)>1.
        axis = unit(rng)
        assert F(boost(axis, 6.)[:, 0])>100.
    print("12 scalar kernels with finite contact sets, 720 strict-midpoint checks")


def energy_family(rng):
    # On the unit S^3, the normalized degree-l zonal kernel is
    # P_l(cos t) = sin((l+1)t) / ((l+1)sin t). Use the three-term
    # recurrence to expand ((1+cos t)/2)^j in this basis. Compare against
    # independently evaluating the finite Gram polynomial on many angles.
    for m in (1, 2, 3, 8, 16, 31, 64, 128):
        degree = np.arange(m+1)
        inv = 1./degree[1:]
        H = sum(inv)
        q = np.zeros(m+1)
        q[0] = 1.
        a = np.zeros(m+1)
        for j in range(1, m+1):
            tmp = .5*q
            tmp[1:] += .25*q[:-1]*(degree[:-1]+2)/(degree[:-1]+1)
            tmp[:-1] += .25*q[1:]*degree[1:]/(degree[1:]+1)
            q = tmp
            a += q/(j*H)
        assert min(a) > 0.
        check("weights", sum(a), 1.)
        sigma = m/(2.*H)
        check("gradient", a@(degree*(degree+2))/3., sigma)
        def f(u):
            return (1.-u)**degree[1:]@inv/H
        check("range", [f(0.), f(1.)], [1., 0.])
        for t in np.linspace(.001, pi-.001, 71):
            P = np.sin((degree+1)*t)/((degree+1)*sin(t))
            u = sin(t/2)**2
            check("harmonic", f(u), a@P)
            slope = u*sum((1.-u)**degree[:-1])/H
            check("derivative", slope, (1.-(1.-u)**m)/H)
            assert 0. <= slope <= 1./H+1.e-12
            assert acos(min(1., f(u))) <= sqrt(sigma)*t+1.e-12
        for eta in (.0001, .02, .1, .125, .2, .25):
            xi = eta*H
            B = max(1., .5*m)
            n = int(1./(4*eta))
            assert n>=1 and sigma<=B
            assert xi <= 8*eta*log(12*sqrt(B)/pi)
            # For the displayed lower construction select a pair at angular
            # separation pi symmetric about the attracting axis.
            q1 = 4.*atan(exp(-n*xi))
            assert f(sin(.5*q1)**2) <= 2*n*eta+1.e-12
            assert sqrt(B)*q1 >= pi/3.-1.e-12
            g = boost(unit(rng), xi)
            for _ in range(20):
                x, y = unit(rng), unit(rng)
                u = norm(x-y)**2/4
                v = norm(project(g, x)-project(g, y))**2/4
                assert abs(log(v/u)) <= 2*xi+2.e-12
                assert abs(f(u)-f(v)) <= 2*eta+2.e-12
    print("8 harmonic mixtures, 568 angular checks, 960 paired noise bounds")


if __name__ == '__main__':
    random = np.random.default_rng(SEED)
    print("seed", SEED)
    norms(random)
    cap_rows(random)
    minimax(random)
    energy_family(random)
    print("max |delta|/(1+|reference|)", " ".join(
        f"{k}={v:.3g}" for k, v in sorted(errors.items())))
