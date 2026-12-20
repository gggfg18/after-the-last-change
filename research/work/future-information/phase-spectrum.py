"""Offline finite checks for phase-spectrum.md. Python standard library only."""
from cmath import exp
from math import log, log1p, pi, sin, sqrt
from random import Random


def binary_entropy(p):
    return -p*log(p)-(1-p)*log1p(-p) if 0 < p < 1 else 0.


def two_dates():
    for eta in (.1, .01, .001, 1e-5):
        p = eta/pi
        info = log(2)-binary_entropy(.5+sqrt(p*(1-p)))
        assert info <= min(4*eta, 4*p*(1-p), binary_entropy(p))
        print("C2,C6 ET=%.5g I/(ET)=%.7f I/H=%.6f" %
              (eta, info/eta, info/binary_entropy(p)))
    # Arbitrary laws at a binary split of the dates.
    rng = Random(489)
    for _ in range(200):
        p = rng.random()
        x, y = ([rng.random() for j in range(9)] for k in (1, 2))
        u, v = sum(x), sum(y)
        a, b = [t/u for t in x], [t/v for t in y]
        mix = [p*r+(1-p)*s for r, s in zip(a, b)]
        js = sum(p*r*log(r/m)+(1-p)*s*log(s/m) for r, s, m in zip(a, b, mix))
        assert js <= sum((sqrt(r)-sqrt(s))**2 for r, s in zip(a, b))+1e-14


def product(a, b):
    return [[sum(u*v for u, v in zip(row, col)) for col in zip(*b)] for row in a]


def pgm():
    """Construct sqrt(G) by coupled Newton-Schulz iteration, then test it."""
    omega = [j*3.5+.4*sin(j) for j in range(103)]
    times = [0., .23, .31, .47, .59, .76, .90, 1.]
    m = len(times)
    g = [[sum(exp(1j*(a-b)*w) for w in omega)/len(omega) for b in times]
         for a in times]
    ident = [[int(i == j) for j in range(m)] for i in range(m)]
    y, z = [[w/m for w in row] for row in g], ident
    for _ in range(24):
        zy = product(z, y)
        r = [[(3*ident[i][j]-zy[i][j])/2 for j in range(m)] for i in range(m)]
        y, z = product(y, r), product(r, z)
    root = [[w*sqrt(m) for w in row] for row in y]
    test = product(root, root)
    assert max(abs(test[i][j]-g[i][j]) for i in range(m) for j in range(m)) < 1e-12
    prob = [[abs(v)**2 for v in row] for row in root]
    assert max(abs(sum(r)-1) for r in prob) < 1e-12
    err = 1-sum(prob[i][i] for i in range(m))/m
    bound = sum(abs(g[i][j])**2 for i in range(m) for j in range(m) if i != j)/m
    info = sum(v*log(m*v/sum(row)) for row in prob for v in row if v)/m
    assert err <= bound and info >= (1-err)*log(m)-log(2)
    print("C3 nonuniform spectrum m=%d error=%.8f bound=%.8f I=%.6f" %
          (m, err, bound, info))


def moments_and_alias():
    for d in (3, 6, 10):
        m = 2**(d+1)
        v = [exp(1j*j*j)/sqrt(d) for j in range(d)]
        ratios = [abs(sum(x*exp(2j*pi*n*(2**j)/m)
                          for j, x in enumerate(v)))**2 for n in range(m)]
        assert abs(sum(ratios)/m-1) < 1e-11
        moment = sum(t*t for t in ratios)/m
        assert abs(moment-(2-1/d)) < 1e-11
        kl = sum(t*log(t) for t in ratios if t)/m
        assert kl <= log(moment)
        print("C6 d=%d second moment=%.7f directional KL=%.7f" % (d, moment, kl))
    for n in range(5):
        assert max(abs(exp(-2j*pi*k*n)-1) for k in range(20)) < 1e-12


def cycles():
    for j in (1, 2, 3, 6):
        m = j*j
        for n in range(3*m):
            amplitude = sum(exp(2j*pi*k*((n % m)-n)/m) for k in range(m))/m
            assert abs(amplitude-1) < 1e-12
        assert sum((n % m) == n for n in range(3*m)) == m
    for count in (10, 100, 10000):
        hits = sum(j/(j+1) for j in range(1, count+1))
        cost = sum(2*log(j)/(j*(j+1)) for j in range(1, count+1))
        assert hits >= count/2 and cost < 3
        print("C7 first %d cycles: partial E[hits]=%.3f information bound=%.6f" %
              (count, hits, cost))


if __name__ == "__main__":
    two_dates()
    pgm()
    moments_and_alias()
    cycles()
