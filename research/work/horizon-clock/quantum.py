"""Checks for quantum.md. Standard library. Run python -B -W error quantum.py."""
from math import atanh, cos, erf, exp, expm1, hypot, log, log1p, pi, sqrt


def phi(x):
    return (1+erf(x/sqrt(2)))/2


def normal(x):
    return exp(-x*x/2)/sqrt(2*pi)


def integral(f, left, right, count):
    step = (right-left)/count
    return step*sum(f(left+(i+.5)*step) for i in range(count))


def relative(r, s):
    """Qubit relative entropy via log density matrices in the Pauli basis."""
    a, b = hypot(*r), hypot(*s)
    dot = sum(x*y for x, y in zip(r, s))
    return .5*log((1-a*a)/(1-b*b)) + a*atanh(a) - dot*(atanh(b)/b if b else 1)


def balanced():
    """B1/B2. Thermal amplitude damping and separately a protected rotation."""
    equilibrium = (0., 0., .46)

    def t(r, v):
        x, y, z = r
        return x*exp(-v/2), y*exp(-v/2), .46+(z-.46)*exp(-v)

    for r in ((.42, -.23, -.27), (.21, .04, .92), (-.55, .18, .32)):
        f = relative(r, equilibrium)
        prev = f
        for v in (.001, .1, .5, 2., 8., 50.):
            midpoint = relative(t(r, v), equilibrium)
            distance = relative(r, t(r, 2*v))
            assert midpoint <= prev+1e-13
            assert midpoint+distance <= f+1e-13
            prev = midpoint
        assert abs(f-distance) < 1e-12 and abs(midpoint) < 1e-12
    assert abs(sqrt((1-cos(pi))/2)-1) < 1e-14
    print("B1-B2  noncommuting thermal qubits and protected phase passed")


def check_phase():
    """B4. Average phases directly and compare with the integrated equation."""
    for a, b, gap in ((1., 2., .4), (.35, .86, 2.), (2., 10., .5)):
        direct = integral(lambda z: normal(z)*cos(gap*(a+sqrt(b)*z)), -9, 9, 6000)
        assert abs(direct-exp(-gap*gap*b/2)*cos(gap*a)) < 1e-12
    # Random Gaussian offset W of fixed variance, checking the TV sandwich
    # for a classical smoothing kernel independent of the clock.
    for b in (10, 1000, 100000):
        plain = 2*phi(1/2)-1
        smoothed = 2*phi(sqrt(b/(b+1))/2)-1
        assert 0 <= plain-smoothed <= 2/sqrt(2*pi*b)
    print("B4  random-unitary kernel and Gaussian smoothing passed")


def normal_tv(delta, sd):
    """Exact TV of N(0,1), N(delta,sd^2), sd>=1."""
    if sd == 1:
        return 2*phi(abs(delta)/2)-1
    a = sd*sd-1
    root = sd*sqrt(delta*delta+2*a*log(sd))
    l, r = (-delta-root)/a, (-delta+root)/a
    return phi(r)-phi(l)-phi((r-delta)/sd)+phi((l-delta)/sd)


def check_pair():
    for delta, sd in ((2., 1.), (.75, sqrt(2)), (0., sqrt(2)), (4., 2.5)):
        numeric = integral(lambda z: max(0., normal(z)-normal((z-delta)/sd)/sd),
                           -9, 9, 48000)
        assert abs(numeric-normal_tv(delta, sd)) < 2e-8
    asymptotic = phi(.5)
    for t in (1e4, 1e8, 1e12):
        prob = (1+normal_tv(1., sqrt(1+1/sqrt(t))))/2
        assert abs(prob-asymptotic) < .5/sqrt(t)
    print("B5  gamma=z=1 limiting success %.8f" % asymptotic)


def mixture():
    """B7. Old-date mixture versus the broad late distribution."""
    limit = (phi(-.5)-phi(-1))/2
    for n in (2, 4, 6, 8):
        r = exp(n*(n-1)/2)
        end = r*exp(n)
        small = sqrt(r*r-1)/end
        broad = sqrt(1-1/end**2)

        def overlap(x):
            early = 2*(phi(x/small)-phi((x-.5)/small))
            late = normal((x-1)/broad)/broad
            return min(early, late)

        error = .5*integral(overlap, -2, 2, 100000)
        assert abs(error-limit) < 2*small + 1/end**2
        print("B7  n=%d error %.8f  limiting error %.8f" % (n, error, limit))
    assert abs(error-limit) < .0003


def primitive(t, p):
    if p == 1:
        return log1p(t)
    return expm1((1-p)*log1p(t))/(1-p)


def expansion():
    """B8. Finite-time ratios on both sides and at two different thresholds."""
    for p, q in ((.25, 0.), (.5, 0.), (.75, 0.), (.75, 1.), (1., 1.), (1., 2.)):
        ratios = [(primitive(2*t, p)-primitive(t, p))/sqrt(1+primitive(2*t, q))
                  for t in (1e5, 1e10, 1e20)]
        if p < min(1, (1+q)/2):
            assert ratios[-1] > ratios[0]*100
        elif p == .5:
            assert abs(ratios[-1]-(2-sqrt(2))) < 1e-8
        elif p == 1 and q == 2:
            assert abs(ratios[-1]-log(2)/sqrt(2)) < 1e-8
        else:
            assert ratios[-1] < ratios[0]
        print("B8  p=%.2f q=%.1f  ratios %s" % (p, q, [round(r, 6) for r in ratios]))
    for p in (.5, .7, 1.):
        area = integral(lambda u: (1+u)**(-p), 4., 8., 5000)
        assert abs(primitive(8., p)-primitive(4., p)-area) < 2e-9


if __name__ == "__main__":
    balanced()
    check_phase()
    check_pair()
    mixture()
    expansion()
