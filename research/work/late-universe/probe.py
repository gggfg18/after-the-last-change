"""Deterministic, finite checks for B1–B10. Python 3.9+, standard library only."""
from fractions import Fraction as F
from itertools import combinations, product
from math import acos, asin, erfc, exp, expm1, fsum, isclose, log, log2, pi, sqrt, tanh


def near(x, y):
    assert isclose(x, y, abs_tol=3e-12, rel_tol=3e-12), (x, y)


def check_rates():
    for beta_gap in (0.01, 2., 12., 30.):
        a, b = 1 / expm1(beta_gap), -1 / expm1(-beta_gap)
        near(a / b, exp(-beta_gap))
        near(a / (a + b), 1 / (1 + exp(beta_gap)))
    for coupling in (0.1, 0.03, 0.001):
        k, d = coupling**2, coupling**4
        last = 0
        for scaled in (0, .1, 1, 3, 10, 100):
            t = scaled / k
            stopped = (d + k * exp(-(k + d)*t)) / (k + d)
            diff = stopped - exp(-scaled)
            assert last - 1e-14 <= diff <= d / (k + d) + 1e-14
            last = diff
            near(1 - exp(-d*t), -expm1(-scaled*coupling**2))
    print("B1–2  Thermal ratio and the uniform one-date cutoff bound checked.")


def check_weights():
    for gaps in ((.2, .7, 2., .3), (1.,)*6, (.07,)*100):
        r = [exp(-g) for g in gaps]
        w = [1/(1+r[0])] + [1/(1+a)-b/(1+b) for a, b in zip(r, r[1:])] + [1/(1+r[-1])]
        ts = [fsum(gaps[:i]) for i in range(len(w))]
        assert min(w) > 0
        near(fsum(w), 1 + fsum(tanh(g/2) for g in gaps))
        assert fsum(w) <= 1 + len(gaps)*tanh(fsum(gaps)/(2*len(gaps))) + 1e-12
        for s in ts:
            near(fsum(exp(-abs(t-s))*x for t, x in zip(ts, w)), 1)
    print("B3    Minimum-variance weights on three grids checked.")


def extremizer(q, v):
    a = q * (1-q)
    if v <= q*(F(1, 2)-q):
        y = q + v/q
        return [(0, 1-q/y), (y, q/y)], v/(v+q*q)
    return [(0, 1-q-2*(a-v)), (F(1, 2), 4*(a-v)), (1, q-2*(a-v))], 1-4*(a-v)


def check_robust():
    n = 0
    for q in (F(1, 10**6), F(1, 20), F(1, 4), F(2, 5), F(1, 2)):
        a = q*(1-q)
        for v in [a*i/50 for i in range(51)] + [q*(F(1, 2)-q), q*q]:
            law, f = extremizer(q, v)
            assert all(0 <= x <= 1 and 0 <= p <= 1 for x, p in law)
            assert sum(p for x, p in law) == 1
            assert sum(x*p for x, p in law) == q
            assert sum((x-q)**2*p for x, p in law) == v
            assert sum(p for x, p in law if x == 0 or x == 1) == f
            for r in (F(0), F(2, 7), F(1)):
                def cell(x, i, j):
                    p = (1-x, x)
                    return p[i] * (r*(i == j) + (1-r)*p[j])
                tv2 = sum(abs(sum(p*cell(x, i, j) for x, p in law) - cell(q, i, j))
                          for i, j in product((0, 1), repeat=2))
                assert tv2 == 4*v*(1-r)
            if q <= F(1, 4) and v == q*q:
                assert f == F(1, 2)
            n += 1
    print(f"B4    {n} exact rational extremizers checked, including q = 1e-6.")


def mark_prob(word, q, sign, offset):
    xy = q*q + sign*q*q/2
    table = ((1-2*q+xy, q-xy), (q-xy, xy))
    val = (1-q, q)[word[0]] if offset else F(1)
    j = offset
    while j + 1 < len(word):
        val *= table[word[j]][word[j+1]]
        j += 2
    if j < len(word):
        val *= (1-q, q)[word[-1]]
    return val


def check_three():
    q = F(1, 4)
    signs = (-1, 1)
    def prob(word, sign):
        return sum(mark_prob(word, q, sign, d) for d in (0, 1)) / 2
    words = list(product((0, 1), repeat=6))
    mass = {w: sum(prob(w, sign) for sign in signs)/2 for w in words}
    assert sum(mass.values()) == 1
    for indices in combinations(range(6), 3):
        for bits in product((0, 1), repeat=3):
            expected = q**sum(bits) * (1-q)**(3-sum(bits))
            assert sum(mass[w] for w in words if tuple(w[i] for i in indices) == bits) == expected
    assert sum(mass[w] for w in words if all(w[:4])) != q**4
    for sign in signs:
        freq = sum(prob(w, sign) for w in words if w[0] != w[1])
        assert freq == 2*q*(1-q)-sign*q*q/2
    print("B5    All three-mark marginals on a six-mark window checked exactly.")
    print("      At q=1/4 the two possible normalized slopes are 11/32 and 13/32.")


def check_count():
    # Poisson mixing of the exact joint recursion for (last mark, flip count).
    for q in (.05, .25, .5):
        p = 2*q*(1-q)
        for z in (.1, 2., 10., 50.):
            count = [0.] * 201
            a, b = [1-q], [q]
            pk = exp(-z)
            for m in range(201):
                for k in range(m + 1):
                    count[k] += pk*(a[k]+b[k])
                a, b = ([(1-q)*(u+v) for u, v in zip(a+[0], [0]+b)],
                        [q*(u+v) for u, v in zip(b+[0], [0]+a)])
                pk *= z / (m + 1)
            near(fsum(count), 1)
            near(count[0], (1-q)*exp(-q*z) + q*exp(-(1-q)*z))
            near(fsum(k*u for k, u in enumerate(count)), p*z)
            near(fsum((k-p*z)**2*u for k, u in enumerate(count)),
                 p*z + 2*(p/2-p*p)*(z-1+exp(-z)))
            eta = .1
            radius = sqrt(2*p*z/eta)
            d = int(2*radius)+1
            accepted = [k for k in range(len(count)) if abs(k-p*z) <= radius]
            assert len({k % d for k in accepted}) == len(accepted)
            assert fsum(count[k] for k in accepted) >= 1-eta
    print("B5/7  Flip-count moments, silence and cyclic decoding checked in 12 cases.")


def check_blocks():
    # Finite truncation of the dependent speed caps. The proof treats all n.
    b = [.99, .72, .86, .97, .93, .77, .89, .98]
    assert all(x >= 2**(-n/8) for n, x in enumerate(b, 8))
    assert 1/(1-2**(-.5))/16 < .22
    for j in range(1, 16):
        limits = {}
        for e in product((0, 1), repeat=len(b)):
            prob, cap = 1., 1.
            for n, (x, event) in enumerate(zip(b, e), 8):
                prob *= x/200 if event else 1-x/200
                if event and n >= j:
                    cap = min(cap, x*2**((n-j)/2)/16)
            limits[cap] = limits.get(cap, 0.) + prob
        cdf = 0
        for cap, mass in sorted(limits.items()):
            cdf += mass
            assert cdf <= cap + 1e-13
        near(cdf, 1)
    print("B6    Speed cap inequalities checked over 256 event patterns, 15 blocks.")


def check_archive():
    q, r, m = .25, exp(-1), 9
    a, b = q*(1-r), (1-q)*(1-r)
    def h(x):
        return -x*log2(x)-(1-x)*log2(1-x)
    def prob(w):
        p = (1-q, q)[w[0]]
        for i, j in zip(w, w[1:]):
            p *= ((1-a, a), (b, 1-b))[i][j]
        return p
    mass = [prob(w) for w in product((0, 1), repeat=m+1)]
    near(max(mass), (1-q)*(1-a)**m)
    rate = (1-q)*h(a)+q*h(b)
    near(-fsum(p*log2(p) for p in mass), h(q)+m*rate)
    print(f"B7    At q=1/4, kappa*Delta=1 the archive rate is {rate:.8f} bits/step.")


def check_signs():
    # Arbitrary three-coordinate laws. With central symmetry the odd moments
    # vanish, so the one- and two-sign moments determine each orthant.
    tested = 0
    for r in product((0., -.1, -.35, -.5, -.7, -.85), repeat=3):
        x, y, z = r
        if 1 + 2*x*y*z - x*x - y*y - z*z < -1e-13:
            continue
        assert sum(map(abs, r)) <= 1.5 + 1e-13
        law = {}
        for a, b, c in product((-1, 1), repeat=3):
            law[a,b,c] = .125 + (a*b*asin(x)+a*c*asin(y)+b*c*asin(z))/(4*pi)
        assert min(law.values()) > -1e-13 and max(law.values()) <= .25+1e-13
        assert law[1,1,1] <= .125 and law[-1,-1,-1] <= .125
        near(sum(law.values()), 1.)
        near(sum(p * ((a != b) + (b != c)) for (a,b,c), p in law.items()),
             (acos(x) + acos(z))/pi)
        tested += 1
    # Physical-radius condition and a finite conformal-time ball in de Sitter.
    H, gap, radius = .7, .6, .2
    assert 2*radius < -expm1(-H*gap)/H
    for t, u in product((0., .5, 2., 10., 40.), (gap, 1., 2., 10.)):
        travel = (exp(-H*t)-exp(-H*(t+u))) / H
        assert travel > radius * (exp(-H*t)+exp(-H*(t+u)))
        assert radius*exp(-H*t)+(1-exp(-H*t))/H < radius + 1/H
        # Every later point is in the conformal endpoint diamond at t.
        later_distance = (radius+1/H)*exp(-H*(t+u))
        assert later_distance < (radius+1/H)*exp(-H*t)
    # A null plane wave can assign disjoint plateau signs in an infinite
    # conformal future. No independence between errors is used.
    for eps in (.1, .01, 1.e-6):
        last, err = -1., 0.
        for j in range(1, 101):
            left, right = 2*j - .3, 2*j + .4
            assert left > last
            last = right
            threshold = sqrt(2 * (j*log(2)-log(eps)))
            mismatch = .5 * erfc(threshold / sqrt(2))
            assert mismatch <= eps * 2**(-j)
            err += mismatch
        assert err < eps
    print(f"B8–10 {tested} three-sign laws, causal bounds and Gaussian error sums checked.")


if __name__ == "__main__":
    check_rates()
    check_weights()
    check_robust()
    check_three()
    check_count()
    check_blocks()
    check_archive()
    check_signs()
