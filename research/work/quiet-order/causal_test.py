"""Finite checks of exact order calculations on the unit Einstein half-cylinder.

Each event is (k, theta, X). Its physical coordinates are k*pi+theta and
(-1)**k X. No sampling test here proves a statement about all order maps.
"""
from itertools import permutations
from math import acosh, acos, asinh, atan2, atan, cos, cosh, exp, log, pi, sin, sinh, sqrt, tan

import numpy as np
from numpy.linalg import norm
from scipy.optimize import brentq

SEED = 813572
J = np.diag([-1., 1., 1., 1., 1.])
errs = {}


def check(name, a, b, tol=2.e-10):
    e = np.max(abs(np.asarray(a)-np.asarray(b))/(1.+abs(np.asarray(b))))
    assert e < tol, (name, a, b, e)
    errs[name] = max(errs.get(name, 0.), float(e))


def sphere(rng, axis=None):
    z = rng.normal(size=4)
    if axis is not None:
        z -= (z@axis)*axis
    return z/norm(z)


def arc(x, v, a):
    return cos(a)*x+sin(a)*v


def angle(x, y):
    return 2*atan2(norm(x-y), norm(x+y))


def boost(x, a):
    b = np.eye(5)
    b[0, 0] = cosh(a)
    b[0, 1:] = b[1:, 0] = sinh(a)*x
    b[1:, 1:] += (cosh(a)-1)*np.outer(x, x)
    return b


def motion(rng):
    r = np.eye(5)
    r[1:, 1:] = np.linalg.qr(rng.normal(size=(4, 4)))[0]
    g = boost(sphere(rng), rng.uniform(-1.3, 1.3)) @ r
    check("Lorentz", g.T@J@g, J)
    return g


def phys(p):
    k, t, x = p
    return k*pi+t, (-1)**k*x


def margin(p, q):
    s, x = phys(p)
    t, y = phys(q)
    return (t-s)-angle(x, y)


def move(g, p):
    k, t, x = p
    w = g @ np.r_[cos(t), x]
    scale = sqrt(w[0]**2+sin(t)**2)
    y = w[1:]/scale
    a = atan2(sin(t), w[0])
    check("ambient", norm(y), 1.)
    # Independent lift to unreflected physical coordinates in all layers.
    s, z = phys(p)
    v = g @ np.r_[cos(s), z]
    check("ambient", np.r_[v, sin(s)]/scale,
          np.r_[cos(k*pi+a), (-1)**k*y, sin(k*pi+a)])
    return k, a, y


def layers(rng):
    for i in range(360):
        k = i % 9
        t, h = rng.uniform(.03, pi-.03, 2)
        x, y = sphere(rng), sphere(rng)
        p, q = (k, t, x), (k+i % 3, h, y)
        g = motion(rng)
        gp, gq = move(g, p), move(g, q)
        assert (margin(p, q) > 0) == (margin(gp, gq) > 0)
        pred = (k, 0., y)
        assert (margin(pred, p) >= 0) == (x@y >= cos(t))
        assert (margin(move(g, pred), gp) >= 0) == (margin(pred, p) >= 0)
        # One light refocusing step. Every proper prefix of these two
        # different null rays is a shortest arc, not another refocusing.
        end = (k+1, t, x)
        check("focus", margin(p, end), 0.)
        check("focus", margin(gp, move(g, end)), 0.)
        rays = []
        for direction in (sphere(rng, x), sphere(rng, x)):
            z = arc(x, direction, pi/2)
            mid = (k, t+pi/2, z) if t < pi/2 else (k+1, t-pi/2, -z)
            rays.append(mid)
            for u, v in ((p, mid), (mid, end)):
                check("focus", margin(u, v), 0.)
                check("focus", margin(move(g, u), move(g, v)), 0.)
            check("focus", arc(x, direction, pi), -x)
            for length in (.1, .8, 1.7, 2.65):
                check("arc", angle(x, arc(x, direction, length)), length)
        assert max(margin(*rays), margin(*rays[::-1])) < 0
        # Construct an incomparable pair in a timelike proper prefix.
        # The full interval lies within one layer.
        a, b = sphere(rng, x), sphere(rng, x)
        z = (k, 0., x)
        r = (k, .6*t, x)
        branches = [(k, .3*t, arc(x, v, .15*t)) for v in (a, b)]
        assert margin(r, p) > 0
        assert all(margin(z, v) > 0 and margin(v, r) > 0 for v in branches)
        assert margin(*branches) < 0 and margin(*branches[::-1]) < 0


def chart(x, pole):
    return (x-(x@pole)*pole)/(1-x@pole)


def ball(p, pole, rng):
    _, t, x = p
    d = cos(t)-x@pole
    assert d > 0
    c = (x-(x@pole)*pole)/d
    r = sin(t)/d
    # Three independently sampled points on the 2-sphere boundary.
    for _ in range(3):
        z = arc(x, sphere(rng, x), t)
        check("cap", norm(chart(z, pole)-c), r)
    return c, r


def chi(p, q):
    _, t, x = p
    _, s, y = q
    return (x@y-cos(t)*cos(s))/(sin(t)*sin(s))


def caps(rng):
    for i in range(240):
        k = i % 7
        t = rng.uniform(.2, pi-.6)
        s = rng.uniform(t+.15, pi-.2)
        y = sphere(rng)
        x = arc(y, sphere(rng, y), rng.uniform(0, .9)*(s-t))
        p, q = (k, t, x), (k, s, y)
        g = motion(rng)
        gp, gq = move(g, p), move(g, q)
        assert margin(p, q) > 0 and margin(gp, gq) > 0
        z = chi(p, q)
        assert z > 1
        check("chi", chi(gp, gq), z)
        for _ in range(2):
            pole = arc(-y, sphere(rng, y), rng.uniform(0, .65)*(pi-s))
            gpole = move(g, (0, 0., pole))[2]
            scales = []
            for a, b, n in ((p, q, pole), (gp, gq, gpole)):
                c, r = ball(a, n, rng)
                d, h = ball(b, n, rng)
                dist = norm(c-d)
                assert dist+r < h
                check("chi", (r*r+h*h-dist*dist)/(2*r*h), z)
                scales.append(np.array([r, h, dist]))
            ratio = scales[1][0]/scales[0][0]
            check("similarity", scales[1], ratio*scales[0])
            m, n = sphere(rng), sphere(rng)
            gm, gn = (move(g, (0, 0., v))[2] for v in (m, n))
            check("similarity", norm(chart(gm, gpole)-chart(gn, gpole)),
                  ratio*norm(chart(m, pole)-chart(n, pole)))
        # A midpoint in the positive-length de Sitter arc between p and q.
        a, b = np.r_[cos(t), x]/sin(t), np.r_[cos(s), y]/sin(s)
        w = (a+b)/sqrt(2+2*z)
        mid = (k, atan2(1., w[0]), w[1:]/norm(w[1:]))
        assert margin(p, mid) > 0 and margin(mid, q) > 0
        check("dS", acosh(chi(p, mid))+acosh(chi(mid, q)), acosh(z))


def similarity(rng):
    # Null coordinates u=T-X4, v=T+X4, w=X_1:3. Map z=w/u to d*z+b.
    n = np.array([0., 0., 0., 1.])
    for _ in range(180):
        d, b = exp(rng.uniform(-1, 1)), rng.normal(size=3)

        def transform(a):
            u, v, w = (a[0]-a[4])/d, (a[0]+a[4])*d, a[1:4]
            v += 2*b@w+(b@b)*u
            return np.r_[(u+v)/2, w+b*u, (v-u)/2]

        g = np.column_stack([transform(a) for a in np.eye(5)])
        check("Lorentz", g.T@J@g, J)
        check("pole", move(g, (0, 0., n))[2], n)
        x = sphere(rng)
        y = move(g, (0, 0., x))[2]
        check("pole", chart(y, n)[:3], d*chart(x, n)[:3]+b)


def repeated(rng):
    x = sphere(rng)
    step = .125
    for k in (0, 1, 4):
        vals = []
        for j in range(-32, 32):
            g = boost(x, -j*step)
            p = move(g, (k, pi/2, x))
            q = move(g, (k, 2*atan(exp(step)), x))
            check("axis", p[2], x)
            check("axis", q[2], x)
            check("axis", log(tan(p[1]/2)), j*step)
            check("axis", log(tan(q[1]/2)), (j+1)*step)
            check("axis", acosh(chi(p, q)), step)
            for y in (x, -x):
                check("axis", move(g, (0, 0., y))[2], y)
            if vals:
                check("axis", vals[-1][1], p[1])
            vals.append((p[1], q[1]))
        assert sum(b-a for a, b in vals) < pi
        assert max(b-a for a, b in vals) > 10*min(b-a for a, b in vals)


def frame(xs):
    rays = np.column_stack([np.r_[1., x] for x in xs])
    d = -rays.T@J@rays
    scale = [sqrt(d[j, k]/(d[i, j]*d[i, k]))
             for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1))]
    w = rays*scale
    check("triple", w.T@J@w, np.eye(3)-np.ones((3, 3)))
    u = w.sum(axis=1)/sqrt(6)
    check("triple", u@J@u, -1.)
    assert u[0] > 0
    return u


def age(u, p):
    k, a, x = p
    return k*pi+atan2(sin(a), -u@J@np.r_[cos(a), x])


def marks(rng):
    natural = [np.array([cos(i*2*pi/3), sin(i*2*pi/3), 0., 0.]) for i in range(3)]
    check("triple", frame(natural), np.eye(5)[0])
    offset = 0.
    for i in range(120):
        xs = [sphere(rng) for _ in range(3)]
        u = frame(xs)
        for ordered in permutations(xs):
            check("triple", frame(ordered), u)
        g = motion(rng)
        gu = frame([move(g, (0, 0., x))[2] for x in xs])
        check("triple", gu, g@u)
        n = norm(u[1:])
        rest = boost(u[1:]/n, -asinh(n))
        check("rest", rest@u, np.eye(5)[0])
        s = rng.uniform(.2, 2.)
        k, x = i % 6, sphere(rng)
        p = (k, s, x)
        q = (k, s+.6, arc(x, sphere(rng, x), .4))
        assert age(u, q) > age(u, p)
        for a in (p, q):
            check("rest", age(u, a), phys(move(rest, a))[0])
            check("rest", age(u, a), age(gu, move(g, a)))
            offset = max(offset, abs(age(u, a)-phys(a)[0]))
    assert offset > .1


def cut_frame(p, q):
    _, t, x = p
    _, s, y = q
    a = np.r_[cos(t), x]/sin(t)
    b = np.r_[cos(s), y]/sin(s)
    u = (a-b)/sqrt(2*chi(p, q)-2)
    check("cuts", u@J@u, -1.)
    assert u[0] > 0.
    return u


def recovered(rng):
    # Two strictly nested cuts. Independently, compare antipodal and
    # cyclic free deck actions in deliberately boosted coordinates.
    for i in range(120):
        x, g = sphere(rng), motion(rng)
        t = rng.uniform(.25, 1.25)
        p = (0, t, x)
        check("cuts", cut_frame(p, (0, pi-t, x)), np.eye(5)[0])
        q = (0, t+.8, arc(x, sphere(rng, x), .5))
        check("cuts", cut_frame(move(g, p), move(g, q)), g@cut_frame(p, q))
        # The finite group's average on the cover is the time-axis
        # projector. We recover the axis from just a generator's fixed space.
        m = i % 6+2
        a = 2*pi/m
        rot = np.array([[cos(a), -sin(a)], [sin(a), cos(a)]])
        gen = np.eye(5)
        gen[1:, 1:] = np.kron(np.eye(2), rot)
        if m == 2:
            check("deck", gen, -J)
        lift = g@gen@J@g.T@J
        _, singular, basis = np.linalg.svd(lift-np.eye(5))
        assert singular[-1] < 1.e-11 and singular[-2] > .01
        u = basis[-1]
        u = np.sign(u[0])*u/sqrt(-u@J@u)
        check("deck", u, g[:, 0])
        r = (i % 7, t, x)
        check("deck", age(u, move(g, r)), phys(r)[0])
        check("deck", age(u, move(lift, move(g, r))), phys(r)[0])
        if m == 2:
            y = sphere(rng)
            check("deck", min(angle(x, y), angle(x, -y)), acos(abs(x@y)))


def volume():
    nodes, weights = np.polynomial.legendre.leggauss(48)

    def fraction(t):
        return (t-sin(t)*cos(t))/pi

    def integral(a, b):
        x = a+(nodes+1)*(b-a)/2
        return (b-a)/pi*(weights@(np.sin(x)**2))

    for t in np.linspace(0., pi, 101):
        check("mass", fraction(t), integral(0., t))
        check("mass", fraction(t)+fraction(pi-t), 1.)
        check("mass", integral(0., pi), 1.)
    # A window of a fixed angular width has least mass at either endpoint.
    for eps in (1.e-8, .001, .02, .14, .25, .45, .499, .5, .71):
        target = min(1., 2*eps)
        width = brentq(lambda t: fraction(t)-target, 0., pi)
        check("mass", integral(0., width), target)
        for a in np.linspace(0., pi-width, 81):
            assert integral(a, a+width) >= target-1.e-11
    t = 1.e-6
    check("cubic", integral(0., t)/t**3, 2/(3*pi), 1.e-12)


if __name__ == "__main__":
    rng = np.random.default_rng(SEED)
    for test in (layers, caps, similarity, repeated, marks, recovered):
        test(rng)
    volume()
    print("seed", SEED, "360 ray pairs, 240 nested caps, 180 similarities, "
          "3 x 64 boost intervals, 120 marked triples, 120 cut/deck frames, "
          "101 volume quadratures")
    print("max |delta|/(1+|reference|):",
          " ".join(f"{k}={v:.2e}" for k, v in sorted(errs.items())))
