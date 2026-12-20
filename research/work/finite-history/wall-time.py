"""Finite checks for Appendix D. Run python -B -W error wall-time.py."""
from bisect import bisect_left
from cmath import exp, phase
from itertools import combinations_with_replacement
from math import atan, ceil, cos, factorial, log, pi, sin, sinh, sqrt, tanh


def phase_equation(u, ell, w):
    # Exact terminating hypergeometric factor, summed to double precision.
    q = 1/(exp(2*u).real-1)
    total = term = 1+0j
    for m in range(ell):
        term *= q*(ell-m)*(ell+m+1)/((m+1)*(m+1-1j*w))
        total += term
        if abs(term) < 1e-18:
            break
    return w*u-sum(atan(w/j) for j in range(1, ell+1))+phase(total)-pi


def radial_value(u, ell, w):
    # Independent first-order ladder, no gamma or hypergeometric evaluation.
    f, g = sin(w*u), w*cos(w*u)
    c, a = 1/tanh(u), 1/sinh(u)**2
    for j in range(1, ell+1):
        f, g = c*f-g/j, c*g+(w*w/j-j*a)*f
    return f


def frequency(u, ell):
    lo, hi = 0., 3.
    assert phase_equation(u, ell, hi) > 0
    for _ in range(49):
        mid = (lo+hi)/2
        if phase_equation(u, ell, mid) > 0:
            hi = mid
        else:
            lo = mid
    assert abs(radial_value(u, ell, mid)) < 2e-12
    return mid


def modal_checks():
    for u in (6, 7, 8, 9):
        n = int(exp(u/2).real)
        levels = [frequency(u, l) for l in range(2*n+1)]
        assert abs(levels[0]-pi/u) < 1e-13
        for l in range(1, 2*n):
            assert levels[l] < levels[l+1] <= sqrt(1+2/l)*levels[l]
        temp = [u*u*(x-levels[n]) for x in levels[n:]]
        scaled = []
        for order in range(1, 5):
            temp = [y-x for x, y in zip(temp, temp[1:])]
            assert all((-1)**(order-1)*d > 0 for d in temp)
            scaled.append(abs(temp[0])*n**order/factorial(order-1))
        print("U=%d N=%d scaled finite differences" % (u, n),
              [round(x, 5) for x in scaled])


def moment_check():
    # The first Jensen steps in D3, checked by direct signed differences.
    def means(t):
        return sum(t)/len(t)

    grid = range(1, 6)
    terms = [[exp(1j*(.307*y*z+.0051*(y*z)**2)) for z in grid] for y in grid]
    avg = means([means(row) for row in terms])
    first = means([abs(means(row))**2 for row in terms])
    second = means([abs(means([row[j]*row[k].conjugate() for row in terms]))**2
                    for j in range(5) for k in range(5)])
    assert abs(avg)**4 <= first**2 <= second <= 1+1e-13
    # Test the integrable kernel's positive mass against the exact value.
    h = .002
    v = 2*h*sum((1-x*x)*(sin(x)/x)**4 for x in
                ((i+.5)*h for i in range(150000)))
    assert 0 < v-pi/6 < .004


def read(weights, t):
    # DFT on an exactly orthogonal collection of distinct eigenvalues.
    d = len(weights)
    a = [exp(-1j*(w-weights[0])*t) for w in weights]
    probs = [abs(sum(x*exp(2j*pi*k*j/d) for j, x in enumerate(a))/d)**2
             for k in range(d)]
    assert abs(sum(probs)-1) < 1e-11
    return probs


def clock_check():
    u, n = 8, 54
    modes = [frequency(u, l) for l in range(n+1, 2*n+1)]
    # Generate each bosonic multiset once. Magnetic labels do not appear.
    vals = sorted(sum(choice) for choice in combinations_with_replacement(modes, 4))
    center = 4*sum(modes)/len(modes)
    band = [x for x in vals if abs(x-center) < .05]
    assert len(band) > 50000
    max_gap = max(y-x for x, y in zip(band, band[1:]))
    print("four bosons, multisets=%d central band count=%d largest gap=%.7g" %
          (len(vals), len(band), max_gap))
    d, gap = 96, .0009
    ideal = [center+(k-d/2)*gap for k in range(d)]
    actual = []
    for target in ideal:
        i = bisect_left(vals, target)
        actual.append(min(vals[i-1:i+1], key=lambda value: abs(value-target)))
    delta = max(abs(x-y) for x, y in zip(actual, ideal))
    assert delta < gap/10 and len(set(actual)) == d
    period = 2*pi/gap
    readings = [(k if k < d/2 else k-d)*period/d for k in range(d)]
    for t in (.14*period, .19*period, .25*period):
        a, b = read(ideal, t), read(actual, t)
        tv = sum(abs(x-y) for x, y in zip(a, b))/2
        assert tv <= t*delta + 1e-12
        err = sum(p for p, s in zip(b, readings) if abs(t-s) > .25*t)
        z = .25*t*d/period
        assert err <= 1/(2*(z-1))+t*delta
        print("t=%.1f one-shot success=%.6f TV=%.6g" % (t, 1-err, tv))
    # Independently round single-particle frequencies, then sum them.
    eps = .001
    rounded = [ceil(x/eps)*eps for x in modes]
    assert all(0 <= y-x <= eps for x, y in zip(modes, rounded))
    for mode in rounded:
        assert abs(exp(-2j*pi*mode/eps)-1) < 5e-12


if __name__ == "__main__":
    modal_checks()
    moment_check()
    clock_check()
