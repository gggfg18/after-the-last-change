"""Finite independent checks of I--L. Run with Python 3.9+, standard library only.

The test sensor is the smooth radial bump exp(-1/(1-|x|**2)) in the unit
ball, normalized to mass one. All examples are deterministic. The finite
quadratures, matrices and probability sums are not proofs of the limits.
"""
from functools import lru_cache
from itertools import combinations
from math import (asin, atanh, comb, cos, cosh, exp, expm1, factorial, fsum,
                  isclose, log, log1p, pi, sin, sinh, sqrt, tanh)


def near(a, b, rel=3e-8, abs_tol=1e-13):
    assert isclose(a, b, rel_tol=rel, abs_tol=abs_tol), (a, b, a - b)


@lru_cache(None)
def gauss(n):
    """Legendre quadrature on (0,1)."""
    out = []
    for i in range(1, n + 1):
        x = cos(pi * (i - .25) / (n + .5))
        for _ in range(25):
            p, p0 = 1., 0.
            for k in range(1, n + 1):
                p0, p = p, ((2*k-1)*x*p - (k-1)*p0)/k
            dp = n*(x*p - p0)/(x*x - 1)
            dx = p/dp
            x -= dx
            if abs(dx) < 1e-15:
                break
        out.append(((1+x)*.5, 1/((1-x*x)*dp*dp)))
    near(fsum(w for x, w in out), 1., 1e-13)
    return tuple(out)


def bump(r):
    return exp(-1/((1-r)*(1+r))) if r < 1 else 0.


Z = fsum(w*r*r*bump(r) for r, w in gauss(90))


def radial(n):
    return [(r, w*r*r*bump(r)/Z) for r, w in gauss(n)]


def sensor_energy():
    # Distance kernel. Integrate the angle exactly, then remove the log
    # singularity at t=r by t=r*(1-y**4) on the lower triangle.
    direct = 0.
    for r, w in radial(85):
        for y, v in gauss(75):
            t = r*(1-y**4)
            direct += w*v*4*y**3*t*bump(t)/Z*log((2-y**4)/y**4)
    # L1: independent line-of-sight projection followed by its L2 norm.
    projected = 0.
    for p, w in gauss(76):
        depth = sqrt(1-p*p)
        density = depth * fsum(v*bump(sqrt(p*p+(depth*y)**2))
                               for y, v in gauss(70))/(2*pi*Z)
        projected += 4*pi*pi*w*p*density*density
    near(direct, projected, 2e-10)
    assert direct > 2
    return projected


J = sensor_energy()
NODES = radial(52)
# Stable angular average at fixed radii.
PAIRS = [(r*r, t*t, 2*r*t, w*v/(2*r*t))
         for r, w in NODES for t, v in NODES]


def field_F(u, z):
    e = exp(u)
    return fsum(w*atanh(rt/(z-e*x-y/e)) for x, y, rt, w in PAIRS)


@lru_cache(None)
def rho(h, s):
    # Divide the angular denominator by exp(h*s) to cover very long waits.
    q = exp(-h*s)
    z = s*s if not h else (expm1(-h*s)/h)**2
    return -fsum(w*atanh(q*rt/(z-x-y*q*q)) for x, y, rt, w in PAIRS)/J


def direct_rho(h, s, scale=1.):
    # I1 spacetime integral at times 0 and s. Integrate the cosine separately.
    b = exp(-h*s)
    tau = s if not h else -expm1(-h*s)/h
    nodes = radial(52)
    angles = [(2*x-1, p) for x, p in gauss(10)]
    kernel = fsum(w*v*p/(tau*tau-scale**2*(r*r+(b*t)**2-2*b*r*t*c))
                  for r, w in nodes for t, v in nodes for c, p in angles)
    return -b*kernel/(J/scale**2)


def invert_pair(p1, p2):
    target = [-J*sin(pi*(p-.5)) for p in (p1, p2)]

    def values(v, z):
        u = sqrt(v)
        return field_F(u, z), field_F(2*u, 4*cosh(.5*u)**2*z)

    # Newton in the regular coordinates (u**2, Z). No input h or s.
    v, z = 0., 1/target[0] + 1
    for _ in range(18):
        a, b = values(v, z)
        x, y = values(v+1e-5, z)
        l, m = values(v, z+1e-4)
        ax, bx, az, bz = (x-a)*1e5, (y-b)*1e5, (l-a)*1e4, (m-b)*1e4
        det = ax*bz - az*bx
        assert det < 0 and az < 0
        da, db = target[0]-a, target[1]-b
        if max(abs(da/a), abs(db/b)) < 1e-11:
            break
        v = max(0., v+(da*bz-db*az)/det)
        z += (ax*db-bx*da)/det
    u = sqrt(v)
    h = 2*sinh(u/2)/sqrt(z)
    return h, (u/h if h else sqrt(z))


def check_i():
    for h, s in ((0., 5.), (.025, 5.5), (.16, 5.5), (.31, 6.5)):
        assert s >= 4 and (not h or 2*h < tanh(h*s/2))
        inputs = []
        for k in (1, 2):
            r = direct_rho(h, k*s)
            near(r, direct_rho(h/2.5, 2.5*k*s, 2.5), 5e-13)
            near(r, rho(h, k*s))
            inputs.append(.5+asin(r)/pi)
        hh, ss = invert_pair(*inputs)
        near(hh*hh, h*h, abs_tol=2e-9)
        near(ss, s)
    print(f"I/L1  J={J:.10f} by two integrals. Four two-lag inversions and scaling passed.")


def matrix(times, h):
    return [[1. if i == j else rho(h, abs(x-y))
             for j, y in enumerate(times)] for i, x in enumerate(times)]


def cholesky(c):
    L = []
    for i, row in enumerate(c):
        out = []
        for j in range(i):
            v = row[j] - fsum(x*y for x, y in zip(out, L[j]))
            out.append(v/L[j][j])
        out.append(sqrt(row[i] - fsum(x*x for x in out)))
        L.append(out)
    return L


def likelihood(c, ref, mgf_t=0.):
    """Direct Gaussian density calculation using standard innovations."""
    L, R = cholesky(c), cholesky(ref)
    n = len(c)
    # W=R^{-1}L. The log likelihood under P has quadratic part
    # Z^T(W^T W-I)Z/2, Z standard normal.
    W = []
    for i in range(n):
        W.append([(L[i][j] - fsum(R[i][k]*W[k][j] for k in range(j, i)))
                  / R[i][i] for j in range(i+1)])
    cost = .5*fsum(fsum(x*x for x in row[:-1])
                   + (row[-1]-1)**2 + 2*((row[-1]-1)-log(row[-1])) for row in W)
    hs = fsum((x-y)**2 for a, b in zip(c, ref) for x, y in zip(a, b))
    if mgf_t:
        B = [[fsum(u*v for u, v in zip(W[i], W[j])) - (i == j)
              for j in range(n)] for i in range(n)]
        D = cholesky([[(i == j)-mgf_t*B[i][j] for j in range(n)] for i in range(n)])
        log_mgf = -fsum(log(row[-1]) for row in D) - mgf_t/2*fsum(B[i][i] for i in range(n))
        white_hs = fsum(x*x for row in B for x in row)
        lam = 1-pi*pi/72
        assert 0 < log_mgf <= mgf_t**2*white_hs <= mgf_t**2*hs/lam**2
    return cost, hs

def strip_variance(den, n, step):
    """J2. Evaluate sign fourth moments by integrating the density derivative
    in the three correlations of one coordinate. The conditional two-coordinate
    sign moment on each boundary is the arcsine expression."""
    cor = [1.] + [rho(1/den, step*k) for k in range(1, n)]

    def second(d):
        return 2*asin(cor[abs(d)])/pi

    @lru_cache(None)
    def fourth(a, b, c):
        others = (a, b, c)
        total = 0.
        for j in others:
            k, l = (i for i in others if i != j)
            v, w, q = cor[abs(j-k)], cor[abs(j-l)], cor[abs(k-l)]
            for t, weight in gauss(6):
                r, u, z = t*cor[j], t*cor[k], t*cor[l]
                d = 1-r*r
                var_k = 1-(u*u+v*v-2*r*u*v)/d
                var_l = 1-(z*z+w*w-2*r*z*w)/d
                cov = q-(u*z+v*w-r*(u*w+v*z))/d
                total += weight*cor[j]*asin(cov/sqrt(var_k*var_l))/sqrt(d)
        return total*(2/pi)**2

    edges = [(i, i+k, 1/(n-k)) for k in range(den, 2*den+1) for i in range(n-k)]
    norm2 = .5*fsum(w*w for i, j, w in edges)
    var = fsum(w*w*(1-second(j-i)**2) for i, j, w in edges)
    for (i, j, a), (k, l, b) in combinations(edges, 2):
        points = sorted({i, j} ^ {k, l})
        if len(points) == 2:
            joint = second(points[1]-points[0])
        else:
            joint = fourth(*(x-points[0] for x in points[1:]))
        var += 2*a*b*(joint-second(j-i)*second(l-k))
    b = .4
    factor = 2*(1+pi*pi/18)/(b*pi)
    assert 0 < var < (2+4*factor+4*factor**2)*norm2
    return var/norm2


def check_j():
    step = 5.
    costs, signals = [], []
    for den in (8, 16, 32):
        n, h = 5*den, 1/den
        times = [step*i for i in range(n)]
        P, Q = matrix(times, h), matrix(times, 0.)
        kl, hs = likelihood(P, Q)
        assert 0 < kl <= hs/(4*(1-pi*pi/18)**2)
        costs.append(kl/(n*h**3))
        # Remove the first-lag drift by fitting the flat step at population level.
        lo, hi = 4.1, 7.
        for _ in range(36):
            u = (lo+hi)/2
            if rho(0., u) < rho(h, step):
                lo = u
            else:
                hi = u
        assert abs(u-step) < 10*h*h
        lags = range(den, 2*den+1)
        gap = 2/pi*fsum(asin(rho(h, step*k))-asin(rho(0., step*k)) for k in lags)
        fitted = 2/pi*fsum(asin(rho(h, step*k))-asin(rho(0., u*k)) for k in lags)
        assert gap > 0 and .75 < fitted/gap < 1.01
        signals.append(gap/h)
        assert all(0 < -P[0][k] <= 1/(24*k*k) for k in range(1, n))
    # J3 limiting integral over 1 <= k*h <= 2.
    expected = 2/(pi*J)*(.5/step**2 + (1/tanh(step)-1/tanh(step/2))/(2*step))
    assert abs(signals[-1]/expected - 1) < .06
    assert max(costs)/min(costs) < 1.5
    sign_ratio = strip_variance(6, 30, step)
    print("J     KL/(n*r^3) =", ", ".join(f"{x:.7f}" for x in costs),
          f"  gap/r = {signals[-1]:.7f} (limit {expected:.7f}), sign Var/HS^2={sign_ratio:.6f}.")


def arcsin_series(a):
    """Compose 2*arcsin(x)/pi with a power series whose constant is zero."""
    n, p, b = len(a), list(a), [0.]*len(a)
    square = [fsum(a[j]*a[k-j] for j in range(1, k)) for k in range(n)]
    factor = 2/pi
    for i in range(1, n, 2):
        for j in range(i, n):
            b[j] += factor*p[j]
        p = [fsum(square[j]*p[k-j] for j in range(2, k)) for k in range(n)]
        factor *= i*i/((i+1)*(i+2))
    return b


def discrete_spectrum(h, n):
    # Direct coefficient integration of the rational kernel, including angles.
    series = [0.]*(n+1)
    for r, wr in NODES:
        for t, wt in NODES:
            A, B = 1-(h*r)**2, 1-(h*t)**2
            for c, wc in gauss(13):
                C = 1-(2*c-1)*h*h*r*t
                x, y = 2*C/A, B/A
                prev, cur = 0., h*h*wr*wt*wc/(A*J)
                for j in range(1, n+1):
                    series[j] += cur
                    prev, cur = cur, x*cur-y*prev
    return arcsin_series(series)


def flat_density(n):
    # E |X-Y|^(2m) by integrating the relative orientation. Invert the
    # resulting 1/s^(2m+2) terms as q^(2m+1)/(2m+1)! after arcsine composition.
    series = [0.] + [fsum(w*v*((r+t)**(2*j)-(r-t)**(2*j))/(4*r*t*j)
                           for r, w in NODES for t, v in NODES)/(J)
                     for j in range(1, n+1)]
    return [b/factorial(2*j-1) for j, b in enumerate(arcsin_series(series)) if j]


SHORT, LONG, P_SHORT = 6., 9., .6


def laplace(q):
    return P_SHORT*exp(-q*SHORT)+(1-P_SHORT)*exp(-q*LONG)


@lru_cache(None)
def direct_c(h, k):
    # Sum over the exact binomial distribution of total proper waiting time.
    return -2/pi*fsum(comb(k, j)*P_SHORT**j*(1-P_SHORT)**(k-j)
                      *asin(rho(h, j*SHORT+(k-j)*LONG)) for j in range(k+1))


def check_k():
    h = .31
    b = discrete_spectrum(h, 30)
    assert min(b[1:]) > 0
    for k in (1, 2, 3, 6, 10, 18):
        got = fsum(b[j]*laplace(j*h)**k for j in range(1, len(b)))
        near(got, direct_c(h, k), 4e-10, 1e-28)
    observed_m1 = direct_c(h, 20)/direct_c(h, 19)
    near(observed_m1, laplace(h), 1e-11, 0.)
    observed_b1 = direct_c(h, 19)/observed_m1**19
    near(observed_b1, b[1], 1e-10)
    lo, hi = 0., .45
    for _ in range(40):
        z = .5*(lo+hi)
        leading = (2*z*z/(pi*J))*fsum(w/(1-(z*x)**2) for x, w in NODES)
        if leading < observed_b1:
            lo = z
        else:
            hi = z
    near(z, h, 1e-10)
    # Recover the known-support atom weight without supplying its value.
    recovered_p = (observed_m1-exp(-z*LONG))/(exp(-z*SHORT)-exp(-z*LONG))
    near(recovered_p, P_SHORT, 1e-10)
    coeff = flat_density(18)
    assert min(coeff) > 0
    density = [(14*x, 14*w*fsum(a*(14*x)**(2*j+1) for j, a in enumerate(coeff)))
               for x, w in gauss(128)]
    for k in (1, 2, 3, 6, 10):
        integral = fsum(w*laplace(q)**k for q, w in density)
        near(integral, direct_c(0., k), 2e-9)
    ratio = direct_c(0., 101)/direct_c(0., 100)
    assert .97 < ratio < 1
    print(f"K     Discrete and continuous spectra matched. Inferred h={z:.9f},",
          f"weight={recovered_p:.9f}, flat c101/c100={ratio:.6f}.")

def check_l():
    # L1--3. Integral test for zeta(3), independently of zeta(4)=pi^4/90.
    m = 50000
    z3_upper = fsum(1/k**3 for k in range(1, m+1)) + .5/m**2
    z4 = pi**4/90
    near(fsum(1/k**4 for k in range(1, m+1)), z4, 5e-14)
    lam0 = 1-pi*pi/18
    assert (1-sqrt(z3_upper)/(6*lam0))/2 > .29
    assert (1-sqrt(z3_upper)/(12*lam0))/2 > .39
    lam = 1-pi*pi/72
    cut_error = (1-sqrt(z3_upper)/(48*lam))/2
    assert lam > .862 and cut_error > .486
    D = z4/(2*lam**2*48**2)
    a = .487
    gap = log(2) + a*log(a)+(1-a)*log1p(-a)
    assert D < .000316 < .000338 < gap
    # Direct binomial mass in a Hamming ball versus the exponential bound.
    n = 1000
    mass = sum(comb(n, j) for j in range(488))/2**n
    assert mass < exp(-n*gap)
    # Check the finite Gaussian comparison with increasing outside context,
    # including an alternative in which just one waiting time is changed.
    worst_kl = 0.
    for h in (0., .31):
        for n, pad in ((1, 12), (8, 5), (8, 22), (24, 10)):
            gaps = [SHORT if ((i*i+7*i+1) % 17) < 8 else LONG for i in range(n+2*pad)]
            times = [0.]
            for g in gaps:
                times.append(times[-1]+g)
            c = matrix(times, h)
            ref = [row.copy() for row in c]
            affected = {}
            for i, j in combinations(range(len(c)), 2):
                k = j-i
                assert -1/(24*k*k) <= c[i][j] <= 0
                if i < pad+n and j > pad:
                    ref[i][j] = ref[j][i] = -1/(48*k*k)
                    affected[k] = affected.get(k, 0)+1
            assert all(count <= n+k-1 for k, count in affected.items())
            for row in c+ref:
                assert fsum(abs(x) for x in row) <= 2-lam
            kl, hs = likelihood(c, ref, .125)
            assert 0 < hs <= 2*((n-1)*z4+z3_upper)/48**2
            assert 0 < kl <= hs/(4*lam**2)
            worst_kl = max(worst_kl, kl/n)
            if n == 1:
                change = LONG+SHORT-2*gaps[pad]
                alt = matrix([x + change*(j>pad) for j, x in enumerate(times)], h)
                cost, single_hs = likelihood(c, alt)
                assert single_hs <= 2*z3_upper/24**2
                assert 0 < cost <= single_hs/(4*lam**2)
                assert (1-sqrt(cost/2))/2 >= cut_error
        # L4, checked by integrating uniform direction in a Gaussian plane.
        p1, p2 = [.5 + asin(rho(h, t))/pi for t in (SHORT, LONG)]
        assert cut_error < (1-p2+p1)/2 < .5
        for t, p in ((SHORT, p1), (LONG, p2)):
            r = rho(h, t)
            size = 20000
            angles = (2*pi*(i+.5)/size for i in range(size))
            agree = sum(cos(u)*(r*cos(u)+sqrt(1-r*r)*sin(u)) > 0 for u in angles)
            near(agree/size, p, abs_tol=2/size)
    print(f"K5/L  Single-cut error >= {cut_error:.9f}, D={D:.10f},",
          f"ln2-H(.487)={gap:.10f}, max sample KL/n={worst_kl:.10f}.")


if __name__ == "__main__":
    check_i()
    check_j()
    check_k()
    check_l()
