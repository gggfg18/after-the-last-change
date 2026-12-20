"""F1-F4 / G1-G6 in sampling.md and stability.md.

Run: python -B -W error generator.py
Needs NumPy and SciPy. No file output. All random trials use a fixed seed.
The finite examples check formulas and rates for explicit witnesses. They
cannot certify global optimality or decide exact commensurability from floats.
"""

from itertools import product
from math import atan, exp, floor, gcd, pi, sin, sqrt

import numpy as np
from scipy.linalg import expm, logm
from scipy.optimize import minimize_scalar


HSTAR = 2*pi*sqrt(3)
FREQ = 1/(2*sqrt(3))
ORIENT = np.roll(np.eye(3), 1, axis=1)


def op(matrix):
    return float(np.linalg.norm(matrix, ord=2))


def check_near(value, target, *, rtol=1e-9, atol=2e-12):
    np.testing.assert_allclose(value, target, rtol=rtol, atol=atol)


def normalized(weights):
    edges = np.array(weights, dtype=float, copy=True)
    np.fill_diagonal(edges, 0)
    assert edges.min() >= 0 and edges.sum() > 0
    return (edges - np.diag(edges.sum(axis=1)))/edges.sum()


def pair(h):
    """F3. At HSTAR one direction has exactly zero rate."""
    assert h >= HSTAR
    a = (1+HSTAR/h)/6
    b = (1-HSTAR/h)/6
    q = a*(ORIENT-np.eye(3)) + b*(ORIENT.T-np.eye(3))
    check_near(q.sum(axis=1), 0)
    check_near(np.trace(q), -1.)
    return q, q.T


def frequency(q):
    return float(np.max(np.abs(np.linalg.eigvals(q).imag)) / (-np.trace(q)))


def frequency_checks(rng):
    """Separate enumeration of small unweighted digraphs and weighted trials."""
    total = hits = 0
    for n in (2, 3, 4):
        src, dst = np.where(~np.eye(n, dtype=bool))
        for bits in range(1, 1 << src.size):
            edges = np.zeros((n,n))
            edges[src,dst] = (bits >> np.arange(src.size)) & 1
            value = frequency(normalized(edges))
            assert value <= FREQ+1e-12
            # Exactly three unit edges with identical in/out counts and no loops.
            # With three active vertices, this forces one directed triangle.
            triangular = (edges.sum() == 3 and np.count_nonzero(edges.sum(0)) == 3
                          and np.array_equal(edges.sum(0), edges.sum(1)))
            assert bool(abs(value-FREQ) < 1e-11) == bool(triangular)
            hits += int(triangular)
            total += 1
    assert (total, hits) == (4161, 10)

    worst = 0.
    for n in (3, 4, 6, 10, 19):
        for i in range(100):
            edges = rng.lognormal(sigma=1.7, size=(n,n))
            if i % 2:
                edges *= rng.random((n,n)) < .15
                edges[0,1] = 1.
            value = frequency(normalized(edges))
            assert value <= FREQ+1e-12
            worst = max(worst,value)
    # A leaking irreducible diagonal block and two disjoint equal cycles.
    edges = np.zeros((6,6))
    edges[:3,:3] = ORIENT
    edges[0,3] = .5
    assert frequency(normalized(edges)) < FREQ
    edges[0,3] = 0.
    edges[3:,3:] = ORIENT
    check_near(frequency(normalized(edges)), FREQ/2)
    # Embedding a single uniform triangle among frozen states reaches the bound.
    edges[3:,3:] = 0.
    order = [4, 0, 3, 2, 1, 5]
    q = normalized(edges[np.ix_(order,order)])
    check_near(frequency(7*q), FREQ)
    print(f"F2: {total} directed graphs, {hits} equalities, 500 weighted trials.")
    print(f"    weighted max {worst:.10f}, sharp triangle {FREQ:.10f}")


def logdet_length(m):
    sign, value = np.linalg.slogdet(m)
    assert sign == 1
    return -float(value)


def table_checks(rng):
    q, r = pair(HSTAR)
    # Repeated generator eigenvalue in a nontrivial Jordan block.
    jordan = np.array([[-.5,.5,0.],[0.,-.5,.5],[0.,0.,0.]])
    for generator in (q, r, jordan, normalized(rng.random((4,4)))):
        for t in (.3, 2.5, .85*HSTAR):
            table = expm(t*generator)
            check_near(logdet_length(table), t)
            check_near(logm(table)/t, generator, atol=2e-10)
    # F3/F4: a common step at or above the boundary permits ambiguity.
    for h in (HSTAR, 1.2*HSTAR, 2*HSTAR):
        left, right = pair(h)
        assert op(left-right) > .25
        for k in (1, 2, 3):
            check_near(expm((h*k)*left), expm((h*k)*right))
        # Strictly below HSTAR only the synthesized difference is short.
        for factor in (1.5, sqrt(2)):
            t1, t2 = HSTAR, factor*HSTAR
            for true_q in (left, right):
                m1, m2 = expm(t1*true_q), expm(t2*true_q)
                t = logdet_length(m2)-logdet_length(m1)
                assert 0 < t < HSTAR
                synthesized = np.linalg.solve(m1,m2)
                check_near(logm(synthesized)/t, true_q, atol=3e-10)

    # G1: perturb H and H_x at once, with an invertible stochastic base H.
    base = expm(.6*q)
    appended = expm(2.9*q)
    bounds = []
    measured = []
    for table in (base,appended):
        small = rng.normal(size=table.shape)
        small -= small.mean(axis=1, keepdims=True)
        eps = op(small)*1e-5
        measured.append(table + 1e-5*small)
        sigma_min = np.linalg.svd(table,compute_uv=False)[-1]
        assert 0 < eps < sigma_min
        bounds.append(-3*np.log1p(-eps/sigma_min))
    estimate = logdet_length(measured[1])-logdet_length(measured[0])
    assert abs(estimate-2.3) <= sum(bounds)
    print("F1/F3/F4/G1: log-determinant, Jordan block, aliasing and recovery OK.")


def bad_distance(times):
    """G3. Exact finite expression for the capped distance, evaluated in floats.

    For a given integer ray k, the intervals
    [(t_i-d)/k_i, (t_i+d)/k_i] must intersect [HSTAR, infinity).
    Test all lower endpoints against all upper endpoints. Only rays within
    distance one matter. A larger k_i forces k_i*HSTAR > t_i+1.
    """
    d_best = 1.
    ranges = [range(1, floor((t+1)/HSTAR)+1) for t in times]
    for k in product(*ranges):
        if gcd(*k) != 1:
            continue
        d = max(0., max(ki*HSTAR-ti for ki,ti in zip(k,times)))
        for ki,ti in zip(k,times):
            for kj,tj in zip(k,times):
                d = max(d,(kj*ti-ki*tj)/(ki+kj))
        d_best = min(d_best,d)
    return d_best


def witness_inverse(times, q, r):
    """One pair's ratio is a lower bound on the worst inverse Lipschitz constant."""
    norms = [op(expm(t*q)-expm(t*r)) for t in times]
    return op(q-r)/max(norms)


def stability_checks():
    q, r = pair(HSTAR)
    check_near(op(q-r), 2*FREQ)
    check_near(bad_distance([HSTAR,2*HSTAR]), 0.)
    check_near(bad_distance([HSTAR,1.5*HSTAR]), 1.)
    check_near(bad_distance([HSTAR,sqrt(2)*HSTAR]), 1.)
    print("G2/G3: d, d*single inverse, d*two-table inverse, D(+d), D(-d)")
    for d in (.1,.01,.001,.0001):
        single = witness_inverse([HSTAR-d], q,r)
        two = witness_inverse([HSTAR,2*HSTAR+d], q,r)
        plus = bad_distance([HSTAR,2*HSTAR+d])
        minus = bad_distance([HSTAR,2*HSTAR-d])
        check_near(plus, d/3)
        check_near(minus, d)
        check_near(bad_distance([HSTAR-d]), d)
        # Check an interior point of a different ray, perturbed transversely.
        h = 1.1*HSTAR
        check_near(bad_distance([2*h,3*h+d]), 2*d/5)
        # From the two opposite rotations, the exact denominator in G2.
        for t, observed in ((HSTAR-d,single),(2*HSTAR+d,two)):
            closed = FREQ*exp(t/2)/abs(sin(FREQ*t))
            check_near(observed, closed, rtol=2e-5)
        print(f"    {d:.4g}  {d*single:.6f}  {d*two:.6f}  {plus:.8f}  {minus:.8f}")
    check_near(d*single, exp(HSTAR/2), rtol=1e-4)
    check_near(d*two, exp(HSTAR), rtol=1e-4)


def sampling_checks():
    for h in (HSTAR,1.15*HSTAR,2*HSTAR):
        q, r = pair(h)

        def tv(t):
            return float(np.abs(expm(t*q)[0]-expm(t*r)[0]).sum()/2)

        predicted = h/pi*atan(2*pi/h)
        best = minimize_scalar(lambda t: -tv(t), bounds=(0,h), method="bounded",
                               options={"xatol":1e-11})
        assert best.success
        check_near(best.x, predicted, rtol=1e-6)
        check_near(tv(predicted), 2*exp(-predicted/2)*sin(pi*predicted/h)/sqrt(3))
        check_near(tv(predicted+h), exp(-h/2)*tv(predicted))
        if h == HSTAR:
            check_near(predicted/h, 1/6)
            print(f"G5: critical length {h:.9f}, best single read {best.x:.9f}, "
                  f"fraction {best.x/h:.9f}, TV {tv(best.x):.9f}")

    q, r = pair(HSTAR)
    # KL for one observable row scales as z^2 near the first overlap.
    for d in (.1,.01,.001,.0001):
        t = HSTAR-d
        p, alt = expm(t*q)[0], expm(t*r)[0]
        z = exp(-t/2)*abs(sin(pi*t/HSTAR))
        # Use the symmetry between the two directions to avoid cancellation.
        kl = .5*np.dot(p-alt,np.log1p((p-alt)/alt))
        assert 3 < kl/(z*z) < 5
    check_near(kl/(z*z), 4/(1+exp(-HSTAR/2)), rtol=1e-5)

    # G6. The nearest ray to (HSTAR,2 HSTAR-d) has p=HSTAR.
    for d in (.1,.01,.001):
        times = [HSTAR,2*HSTAR-d]
        dist = bad_distance(times)
        for i,j in product(range(17),repeat=2):
            if not i+j:
                continue
            s = i*times[0]+j*times[1]
            residual = abs(sin(pi*s/HSTAR))
            assert residual <= pi*(i+j)*dist/HSTAR+1e-12
    print(f"G5/G6: near-alias KL/z^2 {kl/(z*z):.9f}, concatenated times OK.")


if __name__ == "__main__":
    rng = np.random.default_rng(20261216)
    frequency_checks(rng)
    table_checks(rng)
    stability_checks()
    sampling_checks()
