"""Replicate the calculations. Python >=3.10, standard library, offline."""
from math import ceil, comb, cos, exp, fsum, log, log1p, log2, pi, sin, sqrt
from itertools import product
from statistics import NormalDist
import cmath

KB, PLANCK, EV = 1.380649e-23, 6.62607015e-34, 1.602176634e-19
DAY = 86400
YEAR = 365 * DAY
KT = 300 * KB


def binary(p):
    assert 0 <= p <= 1
    return -p * log(p) - (1 - p) * log1p(-p) if 0 < p < 1 else 0.


def bound(m, p):
    """In nats. m equiprobable time labels, average success at least p."""
    assert m >= 2 and 0 <= p <= 1
    if p <= 1 / m:
        return 0.
    return log(m) - binary(p) - (1 - p) * log(m - 1)


def barrier(n, duration, fail=0.01, attempt=1e9, t=300):
    """No spontaneous jump across n symmetric independent bits."""
    u = max(0, log(n * attempt * duration / -log1p(-fail)))
    return u, u * KB * t / EV


def pmf(n, p):
    return [comb(n, j) * p**j * (1-p)**(n-j) for j in range(n+1)]


def probs(q, short=0.1, long=2.0):
    return tuple(0.5 + (q-0.5) * exp(-2*t) for t in (short, long))


def switches(n, q, short=0.1, long=2.0):
    """Exact Bayes success and conditional successes, maximum worst-case success.
    q = P(frozen copy is correct). In the minimax rule choose short with
    probability a at threshold r, always above r, never below r.
    """
    assert 0.5 < q <= 1 and 0 < short < long
    s, l = probs(q, short, long)
    u, v = pmf(n, s), pmf(n, l)
    assert abs(fsum(u)-1) < 2e-13 and abs(fsum(v)-1) < 2e-13
    best = fsum(map(max, u, v)) / 2
    cut = next(i for i in range(n+1) if u[i] > v[i])
    ss, ll = fsum(u[cut:]), fsum(v[:cut])
    assert abs(best - (ss+ll)/2) < 2e-13
    # By the monotone likelihood ratio, the frontier is made of threshold tests.
    x, y = 0., 1.
    for r in range(n, -1, -1):
        if x + u[r] >= y - v[r]:
            a = (y-x)/(u[r]+v[r])
            w = x + a*u[r]
            assert -1e-12 <= a <= 1+1e-12 and abs(y-a*v[r]-w) < 1e-12
            assert w <= best+1e-12
            return best, cut, ss, ll, w, r, a
        x, y = x+u[r], y-v[r]
    raise AssertionError


def need(q, p=.9, worst=False):
    i = 4 if worst else 0
    lo, hi = 0, 1
    while switches(hi, q)[i] < p:
        lo, hi = hi, hi*2
        if hi > 1024:
            raise ValueError("increase precision for more than 1024 copies")
    while lo + 1 < hi:
        n = (lo + hi)//2
        if switches(n, q)[i] >= p:
            hi = n
        else:
            lo = n
    return hi


def orthogonality():
    """Small ideal clocks. Check time states and free-energy decomposition."""
    for m in [2, 3, 4, 7, 10, 25]:
        for p in [.6, .9, 1.]:
            w = [p] + [(1-p)/(m-1)] * (m-1)
            step = .8 / m  # artificial beta * energy spacing to avoid tiny differences
            z = fsum(exp(-j*step) for j in range(m))
            gibbs = [exp(-j*step)/z for j in range(m)]
            rel = fsum(x*log(x) for x in w if x) - fsum(map(log, gibbs))/m
            corr = log(z/m) + step*(m-1)/2
            assert abs(rel-bound(m,p)-corr) < 1e-12 and corr >= 0
            for k in range(m):
                a = [sum(cmath.exp(2j*pi*j*(t-k)/m) for j in range(m))/m
                     for t in range(m)]
                assert max(abs(abs(z)**2-int(k==t)) for t,z in enumerate(a)) < 1e-12
                assert abs(fsum(x * abs(z)**2 for x,z in zip(w,a))-w[k]) < 1e-12
    # At 300 K and a 1-second gap log cosh x = x**2/2 to displayed precision.
    x = PLANCK / (4 * KT)
    print("ideal two-level correction, J", KT*x*x/2)


def full_enumeration():
    """Cross-check the sufficient statistic by enumerating every M,Y pair."""
    for q, n in product([.75, .9, 1.], [1, 2, 4, 6, 7]):
        s, l = probs(q)
        def raw(bits, c):
            z = 1.
            for m, y in zip(bits[::2], bits[1::2]):
                z *= (1+m*y*c*(2*q-1))/4
            return z
        val = fsum(max(raw(bits, exp(-.2)),raw(bits,exp(-4)))
                   for bits in product([-1,1],repeat=2*n))/2
        assert abs(val - switches(n,q)[0]) < 1e-12


def main():
    orthogonality()
    full_enumeration()
    for p in [.5,.6,.9,.99,1.]:
        print("binary",p,bound(2,p)/log(2),"bits",KT*bound(2,p),"J")
    for m in (2,365,DAY,YEAR,100*YEAR,1000*YEAR):
        print(m, "bins",ceil(log2(m)), "bits", KT*log(m), "J")
    for q in (1.,.99,.95,.9,.8,.75,.7,.6):
        n = need(q)
        nw = need(q,worst=True)
        print("q",q,"one",switches(1,q)[0],"N",n,"N-1",switches(n-1,q)[0],
              "N stats",switches(n,q),"budget",n*bound(2,q)*KT,"J")
        print("worst-case",nw,"previous",switches(nw-1,q)[4],"stats",switches(nw,q))
    assert need(1.)==7 and need(.9)==14
    delta = exp(-.2) - exp(-4)
    print("weak-copy limit B/kT",2*(NormalDist().inv_cdf(.9)/delta)**2)
    for n in (1,25):
        for t in (1, DAY, YEAR, 100*YEAR):
            print("no-flip barrier",n,t,"s",barrier(n,t),"kT, eV")
            u, _ = barrier(n,t)
            assert abs(exp(-n*1e9*exp(-u)*t)-.99) < 1e-14
    power = 3*45e-9
    for hz in (0,1,1024,32768):
        print("clock Hz, J/year", hz,(power + 10e-12*3**2*hz)*YEAR)
    print("annual energy mWh",power*YEAR/3.6,"days/J",1/power/DAY)
    print("drift seconds per ppm",1e-6*YEAR,"ppb for 1s",1e9/YEAR)
    print("absorbed W",240*4*pi*6371008.4**2)
    gw = 31255.9*3.6e15/(366*DAY)
    print("world electric W",gw,"8 billion clocks W",8e9*power,"ratio",8e9*power/gw)
    print("PASS")


if __name__=="__main__":
    main()

