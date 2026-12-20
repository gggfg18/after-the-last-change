"""Finite formula checks for the zero diamonds on a half-cylinder.

Run with python -B -W error work/hidden-links/recover_test.py.

The interior of the zero set is an analytic input from I2-I3. This file
does NOT infer membership from a floating point kernel value. On rational
grids all strict geometric tests use integer multiples of pi/D. The graph
and 2-D connected-component samples are not proofs for the continuum.
Boundary point clouds used for fitting are generated from the known cap
formula, not inferred by thresholding a finite harmonic expansion.
"""
from math import atan2, cos, exp, pi, sin

import numpy as np
from numpy.linalg import norm
from scipy.ndimage import distance_transform_cdt, label
from scipy.optimize import brentq


SEED = 399173
ERR = {}


def check(key, a, b, tol=3.e-10):
    b = np.asarray(b)
    err = float(np.max(np.abs(np.asarray(a)-b)/(1.+np.abs(b))))
    assert err < tol, (key, a, b, err)
    ERR[key] = max(err, ERR.get(key, 0.))


def unit(rng, pole=None):
    v = rng.normal(size=4)
    if pole is not None:
        v -= pole*(v@pole)
    return v/norm(v)


def angle(x, y):
    return 2*atan2(norm(x-y), norm(x+y))


def distmod(h, D):
    return np.abs((h+D) % (2*D)-D)


def cells(u, theta, D):
    return np.maximum(distmod(theta+u, D), distmod(theta-u, D))


def diamond_grid():
    D = 48
    s = np.arange(6*D+1, dtype=np.int64)[:, None]
    theta = np.arange(D+1, dtype=np.int64)[None, :]
    tested = walls = comps = cases = 0
    for a in (3, 12, 20, 24, 25, 32, 42, 47):
        for t in (0, 1, a-1, a, a+1, D-a, D+a, 2*D, 3*D+7):
            u = s-t
            far = cells(u, theta, D)
            inside = far < a
            pieces = []
            distances = []
            tags = []
            for k in range(-5, 9):
                radial = theta if k % 2 == 0 else D-theta
                d = np.abs(u-k*D)+radial
                distances.append(d)
                if np.any(d < a):
                    pieces.append(d < a)
                    tags.append(k)
            # The two modular inequalities and diamond formula agree,
            # including points on s=0 and the angular end faces.
            assert np.array_equal(np.min(distances, axis=0), far)
            assert np.array_equal(np.sum(pieces, axis=0), inside.astype(int))
            assert np.array_equal(cells(u+2*D, theta, D), far)
            assert np.array_equal(cells(u+D, D-theta, D), far)
            # Four-neighbor connectivity on this finite radial-time grid.
            indices, count = label(inside)
            assert count == len(pieces)
            seen = set()
            for k, piece in zip(tags, pieces):
                labels = np.unique(indices[piece])
                assert labels.size == 1 and labels[0] > 0
                seen.add(int(labels[0]))
                assert (k == 0) == bool(piece[t, 0])
            assert len(seen) == count
            home = indices == indices[t, 0]
            assert np.array_equal(home, np.abs(u)+theta < a)
            assert not home[t+2*D, 0] and inside[t+2*D, 0]
            assert not home[t+D, D] and inside[t+D, D]
            tested += inside.size
            walls += int(np.sum(far == a))
            comps += count
            cases += 1
    print("I2-I4: 8 thresholds, %d finite sections, %d cells, %d strict "
          "boundary exclusions, %d connected pieces" % (cases, tested, walls, comps))


def reached(t, a, D, m):
    """Exact grid graph on a shortest meridian and the nonnegative time axis.

    The extra m-fold subdivision ensures an original-grid endpoint can
    always be split into m equal integer steps. Otherwise a coarse graph
    would discard strict steps arbitrarily close to the radius. Limiting
    the graph to [0,t] x [0,pi] is enough for the chosen monotone paths.
    """
    mask = np.zeros((m*t+1, m*D+1), dtype=bool)
    mask[m*t, 0] = True
    for _ in range(m):
        # Multi-source shortest Manhattan distance to the previous front.
        d = distance_transform_cdt(~mask, metric="taxicab")
        mask = d < m*a
    return mask[0, ::m]


def reachability():
    D = 20
    theta = np.arange(D+1)
    whole = count = full = exact_pi = 0
    for a in (2, 5, 9, 10, 11, 16, 19):
        for t in (0, a-1, a, a+1, 2*a, 3*a-1, 3*a, 3*a+1, 4*a, 4*a+1):
            first = None
            for m in range(1, t//a+4):
                mask = reached(t, a, D, m)
                assert np.array_equal(mask, theta < m*a-t)
                count += 1
                if m*a == t:
                    assert not mask.any()
                if m*a-t == D:
                    assert mask[:-1].all() and not mask[-1]
                    exact_pi += 1
                if m*a-t > D:
                    assert mask.all()
                    full += 1
                if mask.any() and first is None:
                    first = m
                    assert int(np.sum(mask)) == first*a-t
            assert first == t//a+1
            if t % a == 0:
                whole += 1
                assert first*a-t == a
    assert full and exact_pi and whole
    print("I6: %d integer graph fronts, %d dates at whole steps, "
          "%d antipode-only exclusions, %d full cuts" % (count, whole, exact_pi, full))


def paths(rng):
    count = 0
    for a in (5, 15, 30, 36, 45, 54, 68):
        D = 72
        for _ in range(80):
            t = int(rng.integers(0, 5*D))
            theta = int(rng.choice([0, D, int(rng.integers(0, D+1))]))
            m = (t+theta)//a+1
            x = unit(rng)
            v = unit(rng, x)
            # Include diameter paths where the short arc is not unique.
            dates = np.linspace(pi*t/D, 0., m+1)
            arc = np.linspace(0., pi*theta/D, m+1)
            pts = np.outer(np.cos(arc), x)+np.outer(np.sin(arc), v)
            assert min(dates) >= 0.
            lengths = np.abs(np.diff(dates))+np.array(
                [angle(p, q) for p, q in zip(pts[:-1], pts[1:])])
            check("equal segments", lengths, pi*(t+theta)/(D*m))
            assert np.all(lengths < pi*a/D)
            assert (m-1)*a <= t+theta < m*a
            count += 1
    print("I6: %d equal-step spherical paths, including poles" % count)


def cap_data(rng, Q, x, radius):
    # Give the fit only unordered boundary points and one interior point.
    vs = np.array([unit(rng, x) for _ in range(14)])
    edge = cos(radius)*x+sin(radius)*vs
    e = unit(rng, x)
    u = .33*radius
    interior = cos(u)*x+sin(u)*e
    return edge[rng.permutation(len(edge))]@Q.T, Q@interior


def fit(cloud):
    edge, interior = cloud
    # Recover an oriented plane c.y=h from differences only. At pi/2 the
    # unoriented boundary alone cannot select the correct hemisphere.
    _, s, vt = np.linalg.svd(edge-edge.mean(axis=0))
    assert s[-1] < 1.e-11 and s[-2] > 1.e-5
    axis = vt[-1]
    h = float(np.mean(edge@axis))
    if interior@axis < h:
        axis, h = -axis, -h
    assert interior@axis > h
    r = atan2(norm(edge[0]-h*axis), h)
    return axis, r


def infer(calibration, first, cut):
    _, alpha = fit(calibration)
    center, r = fit(cut)
    return alpha, first*alpha-r, center


def hidden_dates(rng):
    D = 300
    z, wt = np.polynomial.legendre.leggauss(64)
    recovered = whole = comparisons = 0
    for a in (15, 75, 102, 149, 150, 151, 196, 225, 281):
        alpha = pi*a/D
        Q = np.linalg.qr(rng.normal(size=(4, 4)))[0]
        if a % 2:
            Q[0] *= -1
        raw = cap_data(rng, Q, unit(rng), alpha)
        # A separate check of the normalized volume of the calibration cap.
        share = alpha/pi*np.dot(wt, np.sin(.5*alpha*(z+1))**2)
        f = lambda r: (r-sin(r)*cos(r))/pi-share
        check("mass inverse", brentq(f, 0., pi), alpha)
        items = []
        dates = [0, a-1, a, a+1, 2*a, 7*a-1, 7*a, 7*a+1, 50*a, 1001*a]
        dates += [int(k) for k in rng.integers(0, 25*a, 30)]
        for t in dates:
            x = unit(rng)
            # Exact membership criterion from I6. No numerical zeros used.
            m = next(m for m in range(1, 1005) if m*a > t)
            radius = pi*(m*a-t)/D
            data = cap_data(rng, Q, x, radius)
            ahat, t_hat, xhat = infer(raw, m, data)
            check("radius", ahat, alpha)
            check("date", t_hat, pi*t/D)
            check("center", xhat, Q@x)
            if t % a == 0:
                assert m == t//a+1 and m*a-t == a
                whole += 1
            items.append((pi*t/D, x, t_hat, xhat))
            recovered += 1
        for t, x, th, xh in items:
            for s, y, sh, yh in items:
                left = s-t-angle(x, y)
                right = sh-th-angle(xh, yh)
                check("causal margin", right, left)
                if abs(left)>1.e-8:
                    assert (left>0.) == (right>0.)
                    comparisons += 1
    print("I5-I7: 9 unknown angles, %d hidden dates (%d whole), "
          "%d order comparisons away from equality" % (recovered, whole, comparisons))


def analytic(theta, u, alpha):
    # A smooth shape with the stated support gap. The amplitude is scaled
    # out. At alpha=pi/2 this agrees with the shape in field_test.py.
    def g(t, derivative=False):
        d = cos(alpha)-cos(t)
        if d <= 0:
            return 0.
        y = 1./d
        if derivative:
            return exp(-y)*(cos(t)+(y*sin(t))**2)
        return exp(-y)*sin(t)
    if theta == 0.:
        return g(u, True)
    if theta == pi:
        return -g(pi+u, True)
    return (g(theta+u)+g(theta-u))/(2*sin(theta))


def periodic_rows(rng):
    n = 0
    for a in (2, 6, 9, 12, 15, 18, 21):
        D = 24
        alpha = pi*a/D
        for _ in range(100):
            t = int(rng.integers(0, 14*D))
            j = int(rng.integers(-8*D, 12*D))
            k = int(rng.choice([0, D, int(rng.integers(1, D))]))
            theta, u = pi*k/D, pi*(j-t)/D
            original = analytic(theta, u, alpha)
            check("2pi", analytic(theta, u-2*pi, alpha), original)
            check("pi flip", analytic(pi-theta, u-pi, alpha), -original)
            # Only one direction is a finite numerical comparison.
            # The bit identifying the open zero region is from integer
            # angular distances, never from a small floating-point value.
            if cells(j-t, k, D) < a:
                check("open residual", original, 0.)
            n += 1
        # At theta=u=pi/2 the two arguments are pi and zero. Both terms
        # vanish by oddness, but this point is NOT in the interior.
        assert cells(D//2, D//2, D) > a
        h = min(.07, (pi-alpha)/4)
        check("thin cancellation", analytic(pi/2, pi/2, alpha), 0.)
        assert analytic((pi-h)/2, (pi-h)/2, alpha) > 0.
        # A row swap on a finite collection leaves the integer gap table
        # alone but fails to preserve adjacency to a third nearby point.
        t = D
        times = np.array([t, t+2*D, t+1, 0, D//2, 3*D+2, 5*D-1])
        pos = np.array([0, 0, 0, 2, D//2, D, 2*D-4])
        th = distmod(pos[:, None]-pos[None, :], D)
        dt = times[:, None]-times[None, :]
        perm = np.array([1, 0, 2, 3, 4, 5, 6])
        bits = cells(dt, th, D) < a
        assert np.array_equal(bits, bits[perm][:, perm])
        home = np.abs(dt)+th < a
        assert home[0, 2] and not home[1, 2]
    print("I2/I8: %d kernel row checks, 7 cancellation witnesses, "
          "7 periodic swaps on integer gap tables" % n)


def lifted_intersections():
    # A great-circle section of the covering space in integer coordinates.
    # At antipodes the two meridians already witness non-uniqueness.
    D = 36
    a_count = b_count = 0
    for a in (1, 7, 15, 18, 19, 28, 35):
        x = np.arange(2*D)[None, :]
        y = np.arange(-a, a+1)[:, None]
        t, k = np.where(abs(y) + distmod(x, D) <= a)
        t -= a
        for v in range(0, 2*a+2):
            for j in range(D+1):
                inside = abs(t-v) + distmod(k-j, D) <= a
                hits = int(np.count_nonzero(inside))
                # Only test uniqueness at exact contact. Slight overlap
                # can be undersampled by a mesh and is proved in J2.
                if v+j == 2*a:
                    assert (hits == 1) == (j == 0 or (v == 0 and j < D))
                    if j == 0:
                        assert t[inside][0] == a and k[inside][0] == 0
                    a_count += 1
                if v+j > 2*a:
                    assert not hits
                step = (v+j)//(2*a)+1
                assert (abs(v-step*a)+j < step*a) == (v > j)
                b_count += 1
    print("J2/J3: %d exact contacts, %d lifted chronological tests" % (a_count, b_count))


def full_table_tests():
    # Fixed amplitude, alpha=pi/2. Test the cotangent stencil at points
    # related by rotations/translations, and a bounded smooth date warp.
    alpha = pi/2
    def four_differences(theta, u):
        # coordinates are time and normal coordinates on the round sphere
        # each row's space anchor is chosen along one of three axes
        h = 1.e-5
        rows = []
        for i in range(3):
            row = np.zeros(4)
            row[0] = (analytic(theta,-h,alpha)-analytic(theta,h,alpha))/(2*h)
            row[i+1] = (analytic(theta-h,0.,alpha)-analytic(theta+h,0.,alpha))/(2*h)
            rows.append(row)
        row = np.zeros(4)
        row[0] = (analytic(theta,u-h,alpha)-analytic(theta,u+h,alpha))/(2*h)
        row[1] = (analytic(theta-h,u,alpha)-analytic(theta+h,u,alpha))/(2*h)
        return np.array(rows+[row])
    s = np.linalg.svd(four_differences(2.32,.37), compute_uv=False)
    assert min(s) > .01
    print("J5: numerical derivative stencil, smallest singular value %.5g" % min(s))
    for eta in (.01,.001,.0001,.00001):
        worst = 0.
        for j in range(52):
            for k in range(52):
                t, v = j*.761, k*.532
                a = analytic(2.32,t-v,alpha)
                b = analytic(2.32,t-v+eta*(sin(t)-sin(v)),alpha)
                worst = max(worst,abs(b-a))
        assert .01 < worst/eta < 10.
        print("J5: sine warp scale %.2g, sampled kernel error / scale %.6g" % (eta,worst/eta))


def logical_checks():
    from itertools import product
    def words(n,k):
        return product(range(-2,n),repeat=k)
    def kind(t):
        return tuple(v if v<0 else t.index(v) for v in t)
    cases = 0
    for k in range(1,5):
        ref = None
        for n in (k,k+1,k+3):
            patterns = {}
            for t in words(n,k):
                sig = kind(t)
                choices = tuple(frozenset(kind(t[:i]+(v,)+t[i+1:]) for v in range(-2,n)) for i in range(k))
                assert patterns.setdefault(sig,choices)==choices
                cases += 1
            if ref is None:
                ref = patterns
            else:
                assert ref==patterns
            if k>=2:
                assert len({kind(t) for t in words(k-1,k)}) < len(ref)
    print("J6: %d assignments, 2 named past elements, 1-4 variables" % cases)


if __name__ == '__main__':
    random = np.random.default_rng(SEED)
    print("seed", SEED)
    diamond_grid()
    reachability()
    paths(random)
    hidden_dates(random)
    periodic_rows(random)
    lifted_intersections()
    full_table_tests()
    logical_checks()
    print("max |delta|/(1+|reference|)", " ".join(
        f"{k}={v:.3g}" for k, v in sorted(ERR.items())))
