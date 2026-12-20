"""Recompute the examples in sprinkled.md with Python's standard library.

These checks are not a substitute for the argument over all directions.
Run as python -B -W error work/passage/sprinkled.py
"""
import itertools
import math
import random


def dot(x, y):
    return math.fsum(a*b for a, b in zip(x, y, strict=True))


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y, strict=True))


def times(a, x):
    return tuple(a*q for q in x)


def future(x, y):
    dt, *dx = sub(y, x)
    return dt > math.sqrt(dot(dx, dx))


def boost(x, v, chi):
    t, r = x[0], x[1:]
    c, s, parallel = math.cosh(chi), math.sinh(chi), dot(v, r)
    shifted = (c-1)*parallel - s*t
    return (t*c - parallel*s, *(r[i] + v[i]*shifted for i in range(3)))


def a(v, b):
    return (-b, *times(-1, v))


def bpoint(v, b):
    return (b, *v)


def unit(rng):
    u = [rng.gauss(0, 1) for _ in range(3)]
    return times(1/math.sqrt(dot(u, u)), u)


def simpson(f, x, y, n=8192):
    assert n % 2 == 0
    step = (y-x)/n
    terms = ((2 if j % 2 == 0 else 4)*f(x+j*step) for j in range(1, n))
    return step*(f(x) + f(y) + math.fsum(terms))/3


def sphere_test(b):
    chi = 2*math.atanh(b)
    c, s = math.cosh(chi), math.sinh(chi)

    def density(z):
        return (c+s*z)**(-2)

    assert abs(density(-b)-1) < 1e-12
    # Uniform z on [-1,1] has density 1/2. Split at the sign change.
    l = simpson(density, -1, -b)/2
    r = simpson(density, -b, 1)/2
    tv = 0.5*((l-(1-b)/2) + ((1+b)/2-r))
    assert abs(l+r-1) < 2e-10
    assert abs(tv-b) < 2e-10
    print(f"beta={b:.2f} chi={chi:.8f} TV by quadrature={tv:.11f}")


def geometry_test():
    rng = random.Random(27056)
    cross, norms, substitutions = 0, 0, 0
    for beta in [0.1, 0.3, 0.6, 0.8, 0.9]:
        chi = 2*math.atanh(beta)
        eps = beta/5
        for _ in range(1500):
            v, w = unit(rng), unit(rng)
            nv = times(-1, v)
            assert math.dist(boost(a(v, beta), v, chi), bpoint(nv, beta)) < 2e-13
            assert math.dist(boost(bpoint(v, beta), v, chi), a(nv, beta)) < 2e-13
            cos_half = math.dist(nv, w)/2
            assert future(a(v, beta), bpoint(w, beta)) == (cos_half < beta)
            assert future(a(w, beta), bpoint(v, beta)) == (cos_half < beta)
            cross += 1
            if cos_half <= beta-eps:
                # Unit R. Perturb the midpoint first by the spatial mesh error
                # and then by a vector in the little four-dimensional ball.
                p = times(.5, sub(w, v))
                center = sub((0., *p), (0., *times(eps/4, unit(rng))))
                z = [rng.gauss(0, 1) for _ in range(4)]
                witness = sub(center, times(eps/(4*math.sqrt(dot(z, z))), z))
                assert future(a(v, beta), witness)
                assert future(witness, bpoint(w, beta))
                substitutions += 1
            light = boost((1., *w), v, chi)
            w2 = times(1/light[0], light[1:])
            assert abs(dot(w2, w2) - 1) < 2e-12
            frame = unit(rng)
            q = sub(frame, times(dot(frame, w), w))
            q = times(1/math.sqrt(dot(q, q)), q)
            image = boost((0., *q), v, chi)
            tang = sub(image[1:], times(image[0], w2))
            assert abs(dot(tang, w2)) < 2e-11
            assert abs(dot(tang, tang)-1) < 2e-11
            norms += 1
    assert substitutions > 100
    print(f"Geometry pairs={cross}, diamond witnesses={substitutions}, screen vectors={norms}")


def finite_preorders():
    # Four directions of a regular tetrahedron. The chord test says all
    # distinct pairs are strict cross-relations when beta > 1/sqrt(3).
    beta = .6
    dirs = [times(1/math.sqrt(3), x) for x in itertools.product((-1, 1), repeat=3)
            if math.prod(x)==1]
    assert len(dirs)==4
    for i, j in itertools.product(range(4), repeat=2):
        assert future(a(dirs[i], beta), bpoint(dirs[j], beta)) == (i!=j)
    # All 8! strict orders of the eight endpoints.
    accepted = 0
    max_bad = 0
    for perm in itertools.permutations(range(8)):
        if not all(perm[i] < perm[j+4] for i in range(4) for j in range(4) if i!=j):
            continue
        accepted += 1
        max_bad = max(max_bad, sum(perm[i]>=perm[i+4] for i in range(4)))
    assert max_bad==1 and accepted>0
    # Allowing ties does not increase the maximum here. It is enough to
    # enumerate all preorders of two pairs under the two strict cross-links.
    n_preorders = 0
    for u, v, w, z in itertools.product(range(4),repeat=4):
        if set((u,v,w,z)) != set(range(max(u,v,w,z)+1)):
            continue
        if u<z and v<w:
            n_preorders += 1
            assert not (w<=u and z<=v)
    print(f"Tetrahedron: {accepted} admissible strict orders, max bad={max_bad}. "
          f"Two-pair admissible total preorders={n_preorders}")


def poisson(beta=.6, rho=1.0):
    for R, eps in [(60., .1), (120., .05), (1000., .01)]:
        assert 0<eps<beta
        m = (1+8/eps)**3
        p = min(1., m*math.exp(-rho*math.pi**2*(eps*R)**4/512))
        bound = beta-eps-(1+beta-eps)*p
        assert 0<bound<=beta-eps
        print(f"rho={rho:.1f} beta={beta:.1f} R={R:g} eps={eps:g} "
              f"p_bound={p:.5g} lower_bound={bound:.10f}")


def polygon_test():
    ell = 1.75
    for n in (3, 4, 8, 17, 64, 123):
        beta = (1+math.cos(math.pi/n))/2
        radius = ell/(2*math.sqrt(1-beta*beta))
        vs = [(math.cos(math.tau*i/n), math.sin(math.tau*i/n), 0.) for i in range(n)]
        early = [times(radius,a(v,beta)) for v in vs]
        late = [times(radius,bpoint(v,beta)) for v in vs]
        for i, j in itertools.product(range(n), repeat=2):
            assert future(early[i],late[j]) == (i!=j)
            if i==j:
                dt, *dx = sub(late[i],early[i])
                assert abs(dot(dx,dx)-dt*dt-ell**2)<1e-10
    print("Regular polygon witnesses: N=3,4,8,17,64,123. Common spacelike length 1.75.")


if __name__ == "__main__":
    for beta in [.1, .3, .6, .8, .9]:
        sphere_test(beta)
    geometry_test()
    finite_preorders()
    poisson()
    polygon_test()
