"""Exact rational bounds for the three-state clock described in README.md."""

from fractions import Fraction as Q


# Rates are ordered A->B, B->A, B->C, C->B. Time is in seconds.
NOMINAL = (Q(3), Q("0.5"), Q(4), Q("0.1"))
RATE_ERROR = Q("0.05")
SHORT, LONG = Q("0.1"), Q(2)
JITTER = Q("0.01")
TV, FLIP = Q("0.01"), Q("0.01")
UNIFORM_RATE = Q(5)
DEGREE = 64


def check(condition, message):
    # Keep checks active even with python -O.
    if not condition:
        raise ArithmeticError(message)


def generator(rates):
    a, b, c, d = map(Q, rates)
    check(min(a, b, c, d) > 0, "positive path rates required")
    return ((-a, a, Q(0)), (b, -b-c, c), (Q(0), d, -d))


def equilibrium(rates):
    a, b, c, d = map(Q, rates)
    # Unnormalized weights avoid a possible division by small rates.
    weights = (b*d, a*d, a*c)
    return tuple(w / sum(weights) for w in weights)


def check_balance(rates):
    L, pi = generator(rates), equilibrium(rates)
    check(min(pi) > 0 and sum(pi) == 1, "invalid equilibrium")
    for i in range(3):
        check(sum(L[i]) == 0, "nonzero generator row sum")
        for j in range(3):
            check(pi[i]*L[i][j] == pi[j]*L[j][i], "detailed balance")


def exp_sum(x, n=DEGREE):
    """Return S_n(x) and an upper bound on exp(x) - S_n(x)."""
    x = Q(x)
    check(0 <= x < n+2 and n >= 0, "Taylor domain")
    term = total = Q(1)
    for k in range(1, n+1):
        term *= x / k
        total += term
    tail = term * x / (n+1) / (1-x/(n+2))
    return total, tail


def p_ac(rates, time, n=DEGREE):
    """Enclose P_time(A,C) by conditioning on the uniformization count."""
    time = Q(time)
    L = generator(rates)
    W = tuple(tuple(Q(i == j) + L[i][j]/UNIFORM_RATE for j in range(3))
              for i in range(3))
    check(all(min(row) >= 0 and sum(row) == 1 for row in W),
          "uniformization requires a stochastic matrix")
    x = UNIFORM_RATE * time
    total, tail = exp_sum(x, n)
    row = (Q(1), Q(0), Q(0))
    partial = row[2]
    term = Q(1)
    for k in range(1, n+1):
        row = tuple(sum(p*w for p, w in zip(row, col)) for col in zip(*W))
        term *= x/k
        partial += term*row[2]
    check(0 <= partial <= total, "uniformized partial sum")
    # Lower-bound the event and its complement separately.
    return partial/(total+tail), 1-(total-partial)/(total+tail)


def endpoints():
    low = tuple(k*(1-RATE_ERROR) for k in NOMINAL)
    high = tuple(k*(1+RATE_ERROR) for k in NOMINAL)
    fast = (high[0], low[1], high[2], low[3])
    slow = (low[0], high[1], low[2], high[3])
    return low, high, fast, slow


def certify():
    low, high, fast, slow = endpoints()
    for rates in (NOMINAL, fast, slow):
        check_balance(rates)
    check(equilibrium(NOMINAL) == tuple(Q(k, 247) for k in (1, 6, 240)),
          "nominal equilibrium")
    nominal_s, nominal_l = p_ac(NOMINAL, SHORT), p_ac(NOMINAL, LONG)
    nominal_lo = (1+nominal_l[0]-nominal_s[1])/2
    nominal_hi = (1+nominal_l[1]-nominal_s[0])/2
    check(Q(".9544730338328") < nominal_lo <= nominal_hi < Q(".9544730338329"),
          "nominal accuracy")

    # The order coupling in README.md covers the entire continuous box.
    short_hi = p_ac(fast, SHORT+JITTER)[1]
    long_lo = p_ac(slow, LONG-JITTER)[0]
    check(short_hi < Q(".060311"), "upper bound on short C probability")
    check(long_lo > Q(".947002"), "lower bound on long C probability")
    accuracy = (1-short_hi-TV+long_lo)/2-FLIP
    check(accuracy > Q(".9283455"), "robust accuracy")

    # D(mu||pi) <= log(1/min(pi)). Here pi_A is always smallest.
    check(low[0] > high[1] and low[2] > high[3], "equilibrium order")
    z_max = 1/equilibrium(fast)[0]
    check(z_max < Q("300.818") < exp_sum(Q("5.707"))[0], "initial KL")

    # Expected physical jumps, excluding self-loops of W.
    exit_max = max(high[0], high[1]+high[2], high[3])
    short_jumps = exit_max*(SHORT+JITTER)
    cb = high[3]*(LONG+JITTER)
    ba = high[1]/low[2]*(1+cb)
    long_jumps = 2+2*(ba+cb)
    jumps = (short_jumps+long_jumps)/2
    check(short_jumps == Q(".51975") and long_jumps < Q("2.757")
          and jumps < Q("1.639"), "expected jump bound")

    # At the most favorable pair for a two-state clock, d^64 is rational.
    ratio = (SHORT-JITTER)/(LONG+JITTER)
    check(ratio == Q(3, 67) and ratio/(1-ratio) == Q(3, 64), "time ratio")
    check((1-ratio)**64 * ratio**3 < (2*Q(".913")-1)**64,
          "two-state upper bound")
    return {
        "short_hi": short_hi, "long_lo": long_lo,
        "accuracy_lo": accuracy, "jumps_hi": jumps, "z_max": z_max,
    }


if __name__ == "__main__":
    certify()
    print("PASS   nominal accuracy in (0.9544730338328, 0.9544730338329)")
    print("PASS   P_short(A,C) < 0.060311 and P_long(A,C) > 0.947002")
    print("PASS   worst-case accuracy > 0.9283455 including all four errors")
    print("PASS   initial KL < 5.707 nats")
    print("PASS   expected jumps <= 0.51975 (short), < 2.757 (long), < 1.639 (mean)")
    print("PASS   two-state accuracy < 0.913 under the same timing windows")
