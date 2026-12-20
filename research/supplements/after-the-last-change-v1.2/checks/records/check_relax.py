"""Finite checks of the two-switch bound. Run python -B check_relax.py.

Requires the adjacent check_bound.py. The interval and initial signal X are
independent and fair. The initial memory has E[M0 | X=x] = a + d*x. It can
be biased. Signal and memory then evolve independently. The observation is
the final memory and a possibly misread final signal.

The budget counts the initial joint free-energy excess over independent,
uniform bits in units of k_B T. Physical preparation losses and the cost of
the final measurement are outside this idealized calculation.
"""

from itertools import product
from math import exp, fsum, log
from random import Random

from check_bound import TOL, close, info_floor as F, map_success, max_tv, tv


TS, TL = 0.1, 2.0  # dimensionless times lambda * tau
SIGNS = (1, -1)


def cost(a, d):
    """Average conditional free energy of the initialized binary memory."""
    if abs(a) + abs(d) > 1:
        raise ValueError("Infeasible binary writing channel")
    return (F(abs(a + d)) + F(abs(a - d))) / 2


def joint_at(t, g, epsilon, a, d):
    """Enumerate all 32 paths to the four outcomes (m_final, y_read)."""
    if t < 0 or g < 0 or not 0 <= epsilon <= 1 or abs(a) + abs(d) > 1:
        raise ValueError("Invalid time, rate, error probability or channel")
    c, r = exp(-2 * t), exp(-2 * g * t)
    paths = {pair: [] for pair in product(SIGNS, repeat=2)}
    for x, m0, y, m, read in product(SIGNS, repeat=5):
        write = (1 + m0 * (a + d * x)) / 2
        signal = (1 + c * x * y) / 2
        memory = (1 + r * m0 * m) / 2
        detector = 1 - epsilon if read == y else epsilon
        paths[m, read].append(0.5 * write * signal * memory * detector)
    return tuple(fsum(terms) for terms in paths.values())


def enumerated(g, epsilon, a, d):
    return map_success(joint_at(TS, g, epsilon, a, d),
                       joint_at(TL, g, epsilon, a, d))


def gains(g, epsilon):
    """Return the coefficients for memory bias and recorded correlation."""
    if g < 0 or not 0 <= epsilon <= 1:
        raise ValueError("Invalid rate or error probability")
    rs, rl = exp(-2 * g * TS), exp(-2 * g * TL)
    cs, cl = exp(-2 * TS), exp(-2 * TL)
    return rs - rl, abs(1 - 2 * epsilon) * (rs * cs - rl * cl)


def predicted(g, epsilon, a, d):
    bias, record = gains(g, epsilon)
    return 0.5 + max(abs(a) * bias, abs(d) * record) / 4


def budget_bound(g, epsilon, b):
    if b < 0:
        raise ValueError("Negative budget")
    return 0.5 + max_tv(b) * max(gains(g, epsilon)) / 4


def crossover(epsilon=0.0):
    """Bisect the equality of the two gains, independently of the budget."""
    def difference(g):
        bias, record = gains(g, epsilon)
        return bias - record

    if difference(0) == 0:
        return 0.0
    lo, hi = 0.0, 1.0
    while difference(hi) < 0:
        hi *= 2
    for _ in range(60):
        mid = (lo + hi) / 2
        if difference(mid) < 0:
            lo = mid
        else:
            hi = mid
    root = (lo + hi) / 2
    eta = abs(1 - 2 * epsilon)
    ratio = (1 - eta * exp(-2 * TL)) / (1 - eta * exp(-2 * TS))
    close(root, log(ratio) / (2 * (TL - TS)))
    return root


def endpoints(g, epsilon, v):
    """Directly test attainability by retaining the bias or recording X."""
    bias = enumerated(g, epsilon, v, 0)
    record = enumerated(g, epsilon, 0, v)
    best = budget_bound(g, epsilon, F(v))
    close(max(bias, record), best)
    return bias, record, best


def stress(count=5000, seed=20261213):
    rng = Random(seed)
    worst = 0.0
    for i in range(count):
        plus, minus = rng.uniform(-1, 1), rng.uniform(-1, 1)
        a, d = (plus + minus) / 2, (plus - minus) / 2
        g, epsilon = 5 * rng.random(), rng.random()
        exact = enumerated(g, epsilon, a, d)
        formula = predicted(g, epsilon, a, d)
        close(exact, formula)
        worst = max(worst, abs(exact - formula))
        b = cost(a, d)
        if b + TOL < max(F(abs(a)), F(abs(d))):
            raise AssertionError("Free-energy inequality failed")
        if exact > budget_bound(g, epsilon, b) + TOL:
            raise AssertionError("Budget bound failed")
        if i % 10 == 0:
            endpoints(g, epsilon, rng.random())
            crossover(epsilon)
    print(f"Two switches: {count} tests, seed={seed}, max MAP error={worst:.2e}")


def check_frozen(write, short, long):
    """Compare TV of interval laws on (M,Y) and (X,Y) for arbitrary alphabets.

    Each argument consists of its two conditional distributions given X.
    The frozen write channel is the same for both intervals. M and Y are
    conditionally independent given X and the interval.
    """
    for channel in (write, short, long):
        if len(channel) != 2 or len(channel[0]) != len(channel[1]):
            raise ValueError("Expected two rows on a common alphabet")
        for row in channel:
            if any(p < 0 for p in row):
                raise ValueError("Negative probability")
            close(fsum(row), 1)
    if len(short[0]) != len(long[0]):
        raise ValueError("Y alphabets must agree")
    for (p, q), (u, v) in zip(zip(*short), zip(*long)):
        close((p + q) / 2, (u + v) / 2)

    def xy(signal):
        return tuple(0.5 * p for row in signal for p in row)

    def my(signal):
        return tuple(0.5 * (a * p + b * q)
                     for a, b in zip(*write) for p, q in zip(*signal))

    observed = tv((my(short), my(long)))
    expected = tv((xy(short), xy(long))) * tv(write)
    close(observed, expected)
    return observed, expected


def stress_frozen(count=3000, seed=20261214):
    rng = Random(seed)

    def simplex(k):
        weights = [rng.expovariate(1) for _ in range(k)]
        total = fsum(weights)
        return tuple(w / total for w in weights)

    def signal(marginal):
        # Center the contrast to preserve both row sums and the Y marginal.
        raw = [rng.uniform(-1, 1) for _ in marginal]
        mean = fsum(w * z for w, z in zip(marginal, raw))
        scale = max(1, max(abs(z - mean) for z in raw))
        return tuple(tuple(w * (1 + x * (z - mean) / scale)
                           for w, z in zip(marginal, raw)) for x in SIGNS)

    worst = 0.0
    for _ in range(count):
        k = rng.randint(2, 10)
        marginal = simplex(rng.randint(2, 10))
        observed, predicted_tv = check_frozen((simplex(k), simplex(k)),
                                               signal(marginal), signal(marginal))
        worst = max(worst, abs(observed - predicted_tv))
    print(f"Frozen, finite alphabets: {count} tests, seed={seed}, max TV error={worst:.2e}")


def main():
    v = 2 * 0.9 - 1
    print(f"lambda*tau=({TS}, {TL}), epsilon=0, q=0.9, b={F(v):.6f}")
    print("     g    keep bias     record X         best")
    for g in (0, 0.05, 0.25, 0.5, 1, 2, 5):
        bias, record, best = endpoints(g, 0, v)
        print(f"{g:6.2f}  {bias:11.8f}  {record:11.8f}  {best:11.8f}")
    root = crossover()
    bias, record, _ = endpoints(root, 0, v)
    close(bias, record)
    print(f"Crossover g={root:.12f}, success={bias:.8f}")
    for epsilon in (0.0, 0.5, 1.0):
        for g in (0, crossover(epsilon), 5):
            for strength in (0, 1):
                endpoints(g, epsilon, strength)
    stress()
    stress_frozen()


if __name__ == "__main__":
    main()
