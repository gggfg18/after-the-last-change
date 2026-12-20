"""Finite numerical checks for resource.md. All logarithms are natural."""

from itertools import product
from math import ceil, exp, expm1, log, prod, sqrt


def pmf(rows):
    return [prod(vals) for vals in product(*rows)]


def distance(left, right):
    assert abs(sum(left) - 1) < 1e-11 and abs(sum(right) - 1) < 1e-11
    return sum(abs(x - y) for x, y in zip(left, right)) / 2


def finite_check():
    initial = [1., 0.5, 0.2, 1., 0.99, 0.08, 0.75, 0.4]
    rates = [0.7, 3., 0.1, 2., 0.5, 0.15, 0.25, 0.06]

    def row(t):
        return [(p, exp(-rate * t)) for p, rate in zip(initial, rates)]

    def laws(t):
        terminal = pmf([(1 - p * r, p * r) for p, r in row(t)])
        endpoints = pmf([(1 - p, p * (1 - r), p * r) for p, r in row(t)])
        return terminal, endpoints

    for t in [0.15, 1., 4., 16., 25.]:
        end, both = laws(t)
        b = sum(p * r * (1 - r) for p, r in row(t))
        j = sum(p * r * (1 - r)**2 / (1 - p * r) for p, r in row(t))
        assert 0 < j <= b
        diameter = 1 - prod(1 - p * r for p, r in row(t))
        assert abs(distance(end, laws(1e4)[0]) - diameter) < 1e-12
        assert abs(distance(both, laws(1e4)[1]) - diameter) < 1e-12
        for a in [1.01, 1.25, 1.6, 2.]:
            end_late, both_late = laws(a * t)
            d, d_both = distance(end, end_late), distance(both, both_late)
            assert d <= d_both + 1e-12
            assert -expm1(-(a - 1)**2 * j / 16) <= d <= sqrt(-expm1(-4 * j / 3))
            no_event = prod(1 - p * r * (1 - r**(a - 1)) for p, r in row(t))
            assert d_both <= 1 - no_event + 1e-12
            assert no_event >= exp(-4 * b / 3)
            affinity = sum(sqrt(l * r) for l, r in zip(end, end_late))
            assert (a - 1)**2 * j / 16 <= -log(affinity) <= 2 * j / 3

        # G5: empty events for consecutive disjoint windows.
        gap = 0.125
        quiet1, quiet2, quiet_both = 1., 1., 1.
        for p, r in row(t):
            one = p * r**1.5 * (1 - r**gap)
            two = p * r**3 * (1 - r**(2 * gap))
            assert one <= gap * p * r * (1 - r)
            quiet1 *= 1 - one
            quiet2 *= 1 - two
            quiet_both *= 1 - one - two
        assert quiet_both <= quiet1 * quiet2
        assert quiet1 >= exp(-2 * gap * b)
    print("G2-G5: 20 finite comparisons of 256 terminal and 6561 two-snapshot outcomes passed")


def dyadic():
    # n_k <= k^2 + 1. Omitted B tail <= sum (k^2+1)*2^(m-k).
    def mass(k, power):
        return ceil(log(1 + k)**power)

    def kernel(x):
        return exp(-x) * -expm1(-x)

    print("G6: m, B(2^m) for multiplicities 1, ceil(log), ceil(log^2)")
    for m in [8, 32, 128, 512, 2048, 8192]:
        values = []
        for power in [0, 1, 2]:
            # k < m-10 gives at most m*(m^2+1)*exp(-2048).
            kmax = m + 110
            partial = sum(mass(k, power) * kernel(2.**(m - k))
                          for k in range(max(1, m - 10), kmax + 1))
            tail = (kmax**2 + 4 * kmax + 7) * 2.**(m - kmax)
            assert tail < 1e-22
            assert log(m * (m**2 + 1)) - 2048 < -1000
            assert kernel(1) * mass(m, power) <= partial < 5 * mass(m, power)
            if power == 0:
                reference = 1 - exp(-2.**m) if m < 1024 else 1.
                assert abs(partial - reference) < 1e-12
            values.append(partial)
        print(m, *values)


def mixed():
    # For k >= 8 the sum of the deterministic energy budgets is < 2*2^-256.
    blocks = [(2.**(3 * 2**k), 2.**(-4 * 2**k)) for k in range(8)]
    tail_energy = 2.**-255
    energy = sum(n * rate for n, rate in blocks)
    assert energy + tail_energy < 1
    print("G7: total excitation energy ceiling in selected units (approx.)", energy)
    print("k, J upper, terminal binary success upper, event-count relative failure upper (a=1.1)")
    for k in range(6):
        u = blocks[k][1]
        t = -2 * log(u) / u
        b, j, variance, m = 0., 0., 0., 0.
        for n, rate in blocks:
            x = rate * t
            r = exp(-x)
            death = -expm1(-x)
            b += n * 0.5 * r * death
            j += n * 0.5 * r * death**2 / (1 - 0.5 * r)
            variance += n * 0.5 * death * (1 - 0.5 * death)
            m += n * 0.5 * death
        # Omitted J <= omitted B <= omitted mean. The same mean bounds the
        # omitted variance. B in the denominator only needs a lower bound.
        tail_mean = t * tail_energy / 2
        j_upper = j + tail_mean
        variance_upper = variance + tail_mean
        success_upper = (1 + sqrt(-expm1(-4 * j_upper / 3))) / 2
        count_error = min(1., variance_upper / ((1 - 1 / 1.1) * b)**2)
        assert variance <= m and j_upper <= b + tail_mean
        assert j_upper < 20 * (u**1.25 + sqrt(u) * log(1 / u)**2)
        print(k, j_upper, success_upper, count_error)
        if k == 4:
            late_b, late_variance = 0., 0.
            for n, rate in blocks:
                probability = -expm1(-2 * t * rate) / 2
                late_b += n * probability * exp(-2 * t * rate)
                late_variance += n * probability * (1 - probability)
            late_error = (late_variance + 2 * tail_mean) / ((1 - 1 / 1.1) * late_b)**2
            assert success_upper < 0.500782 and count_error < 2.36e-7 and late_error < 5.90e-8
            print("k=4 date and 2t count-error upper bound:", t, late_error)
    assert success_upper < 0.500001 and count_error < 1e-7


if __name__ == "__main__":
    finite_check()
    dyadic()
    mixed()
