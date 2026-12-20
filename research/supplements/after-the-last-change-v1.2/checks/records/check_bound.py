"""Check a binary-clock discrimination bound by finite enumeration.

Run: python check_bound.py  (standard library only)

Bit 0 represents +1, bit 1 represents -1. A channel is a pair of rows
P(M=m|X=x), ordered by x=0,1. X is uniform, both intervals have prior 1/2,
and M and Y are conditionally independent given X and the interval. All
information is in nats. Energies are expressed in units of k_B T.

The numerics test the probability and information inequalities. The premise
B/(k_B T) >= I(X:M) requires a separate physical resource accounting.
"""

from math import exp, fsum, isclose, log
from random import Random


LN2 = log(2)
TOL = 2e-12


def close(a, b):
    if not isclose(a, b, abs_tol=TOL, rel_tol=0):
        raise AssertionError(f"{a} != {b}")


def h(p):
    """Binary entropy, including the two deterministic endpoints."""
    if not 0 <= p <= 1:
        raise ValueError("Probability outside [0,1]")
    return -fsum(t * log(t) for t in (p, 1 - p) if t)


def info_floor(v):
    """Smallest I(X:M) at fixed total variation v for a uniform input."""
    return LN2 - h((1 - v) / 2)


def max_tv(b):
    """Invert the information requirement, saturating at one bit."""
    if b <= 0:
        return 0.0
    if b >= LN2:
        return 1.0
    lo, hi = 0.0, 1.0
    for _ in range(55):
        mid = (lo + hi) / 2
        if info_floor(mid) < b:
            lo = mid
        else:
            hi = mid
    return hi


def tv(channel):
    return 0.5 * fsum(abs(a - b) for a, b in zip(*channel))


def mutual_info(channel):
    """Direct sum over P(X,M), including channels with unused symbols."""
    return 0.5 * fsum(p * log(2 * p / (a + b))
                      for a, b in zip(*channel) for p in (a, b) if p)


def joint(channel, c):
    """Enumerate the joint law P(M,Y | interval) in (m,y) order."""
    return tuple(fsum(0.5 * channel[x][m] * (1 + (1 if x == y else -1) * c) / 2
                      for x in (0, 1))
                 for m in range(len(channel[0])) for y in (0, 1))


def map_success(short, long):
    """Optimal equal-prior decision, choosing the larger mass per outcome."""
    if len(short) != len(long):
        raise ValueError("Outcomes must match")
    close(fsum(short), 1.0)
    close(fsum(long), 1.0)
    return 0.5 * fsum(max(a, b) for a, b in zip(short, long))


def success(v, cs, cl):
    return 0.5 + (cs - cl) * v / 4


def check_channel(channel, cs, cl):
    """Check the MAP identity and information bound for a frozen record."""
    if len(channel) != 2 or len(channel[0]) != len(channel[1]):
        raise ValueError("Expected two conditional distributions on one alphabet")
    if not 0 <= cl <= cs <= 1:
        raise ValueError("Expected 0 <= c_long <= c_short <= 1")
    for row in channel:
        if any(p < 0 for p in row):
            raise ValueError("Negative probability")
        close(fsum(row), 1.0)
    v = tv(channel)
    information = mutual_info(channel)
    exact = map_success(joint(channel, cs), joint(channel, cl))
    close(exact, success(v, cs, cl))
    if information + TOL < info_floor(v) or information > LN2 + TOL:
        raise AssertionError("Information bound failed")
    return v, information, exact


def xor_write(q):
    """Reversible (X,A) -> (X,M=X xor A), with an independent biased bit A.

    The two levels have equal energy. Relative to the uniform thermal bit,
    the initial free-energy surplus is ln(2)-h(q). The output marginal is
    uniform and the surplus is now stored in correlations with X.
    """
    if not 0.5 <= q <= 1:
        raise ValueError("Accuracy must lie in [0.5,1]")
    channel = [[0.0, 0.0], [0.0, 0.0]]
    for x in (0, 1):
        for a, mass in enumerate((q, 1 - q)):
            m = x ^ a
            if x ^ m != a:
                raise AssertionError("XOR inversion failed")
            channel[x][m] += mass
    marginal = tuple((p + r) / 2 for p, r in zip(*channel))
    for p in marginal:
        close(p, 0.5)
    return channel, marginal, LN2 - h(q)


def flip_readout(channel, epsilon):
    """Independent readout noise, identical under both interval hypotheses."""
    if not 0 <= epsilon <= 1 or any(len(row) != 2 for row in channel):
        raise ValueError("Expected a binary readout and a valid flip probability")
    return tuple(((1 - epsilon) * a + epsilon * b,
                  (1 - epsilon) * b + epsilon * a) for a, b in channel)


def stress(count=6000, seed=20261213):
    """Sample asymmetric 3- to 12-symbol channels, including zero entries."""
    rng = Random(seed)

    def draw(k):
        weights = [rng.expovariate(1) for _ in range(k)]
        if rng.random() < 0.4:
            weights[rng.randrange(k)] = 0.0
        total = fsum(weights)
        return tuple(w / total for w in weights)

    worst = 0.0
    for _ in range(count):
        k = rng.randint(3, 12)
        channel = draw(k), draw(k)
        cl, cs = sorted((rng.random(), rng.random()))
        v, information, exact = check_channel(channel, cs, cl)
        worst = max(worst, abs(exact - success(v, cs, cl)))
        if exact > success(max_tv(information), cs, cl) + TOL:
            raise AssertionError("Inverted information bound failed")
    print(f"Random channels: {count}, seed={seed}, max MAP error={worst:.2e}")


def ticking_memory(cs, cl):
    """Counterexample outside the frozen-record model.

    M starts at 0 independently of X and flips at rate lambda throughout
    the unknown interval. Y remains uniform and need not be observed.
    The known initial state is itself a resource.
    """
    def distribution(c):
        return (1 + c) / 2, (1 - c) / 2

    short, long = distribution(cs), distribution(cl)
    for row in (short, long):
        close(mutual_info((row, row)), 0.0)
        close(tv((row, row)), 0.0)
    exact = map_success(short, long)
    close(exact, success(1.0, cs, cl))
    return exact


def main():
    cs, cl = exp(-2 * 0.1), exp(-2 * 2.0)
    print("lambda*tau = (0.1, 2)    b = B/(k_B T)    I in nats")
    print("   q       v          b          I     P_MAP   P(M=0) P(M=1)")
    for q in (0.50, 0.51, 0.75, 0.90, 0.99, 1.00):
        channel, marginal, b = xor_write(q)
        v, information, exact = check_channel(channel, cs, cl)
        close(v, 2 * q - 1)
        close(information, b)
        close(v, max_tv(b))
        for epsilon in (0.0, 0.1, 0.5, 0.9, 1.0):
            noisy = flip_readout(channel, epsilon)
            noisy_v, _, _ = check_channel(noisy, cs, cl)
            close(noisy_v, abs(1 - 2 * epsilon) * v)
        print(f"{q:5.2f}  {v:6.3f}  {b:9.6f}  {information:9.6f}  {exact:8.6f}"
              f"   {marginal[0]:.2f}   {marginal[1]:.2f}")
    print("Independent readout flips: 30 checks passed")
    stress()
    _, _, frozen = check_channel(((1.0, 0.0), (1.0, 0.0)), cs, cl)
    close(frozen, 0.5)
    print(f"Without recording X: frozen P_MAP={frozen:.6f}, "
          f"ticking memory P_MAP={ticking_memory(cs, cl):.6f}")


if __name__ == "__main__":
    main()
