"""One-sided finite-n tests with Decimal bounds, no asymptotic tails or 1-CDF."""
from decimal import Context, Decimal as D, ROUND_CEILING, ROUND_FLOOR
from preregister import ALPHA, MAX_N, require, seconds

# The smallest p allowed in this project is 0.5. Wide exponents also
# protect p**n when probabilities are far from the rejection region.
LO = Context(prec=55, rounding=ROUND_FLOOR, Emin=-999999999, Emax=999999999)
HI = Context(prec=55, rounding=ROUND_CEILING, Emin=-999999999, Emax=999999999)
ZERO, ONE = D(0), D(1)
P91 = D("0.91")


def two_state_cap(short_min="0.1", long_max="2"):
    """Uniform upper bound for all times in the windows (not fitted to the CSV)."""
    a, d = seconds(short_min), seconds(long_max)
    require(a < d, "separated positive windows required")
    # sup_r exp(-ra)-exp(-rd) = (1-a/d) exp(-a ln(d/a)/(d-a)).
    # Decimal.ln and .exp use correctly rounded nearest results, even
    # with directed rounding selected. Enlarge by one decimal unit.
    log_lo = max(ZERO, LO.next_minus(LO.ln(LO.divide(d, a))))
    fac_lo = LO.divide(a, HI.subtract(d, a))
    x_lo = LO.multiply(fac_lo, log_lo)
    decay_hi = HI.next_plus(HI.exp(x_lo.copy_negate()))
    size_hi = HI.subtract(ONE, LO.divide(a, d))
    return min(ONE, HI.divide(HI.add(ONE, HI.multiply(size_hi, decay_hi)), D(2)))


def nulls(plan):
    windows = plan["windows_s"]
    return {"two_state": two_state_cap(windows["short"][0], windows["long"][1]),
            "over_91": P91}


def _validate(n, p):
    require(type(n) is int and 1 <= n <= MAX_N, "invalid n")
    require(isinstance(p, D) and p.is_finite() and ZERO <= p <= ONE
            and (p == 0 or p.adjusted() >= -100), "invalid decimal probability")


def _pow_positive(base, exponent, ctx):
    product = ONE
    while exponent:
        if exponent % 2:
            product = ctx.multiply(product, base)
        base = ctx.multiply(base, base)
        exponent //= 2
    return product


def _tails(n, p, stop):
    """Yield j, outward lower and upper bounds for P(K >= j) from n down to stop."""
    lo_term = _pow_positive(p, n, LO)
    hi_term = _pow_positive(p, n, HI)
    lo_odds = LO.divide(LO.subtract(ONE, p), p)
    hi_odds = HI.divide(HI.subtract(ONE, p), p)
    lo = hi = ZERO
    for j in range(n, stop - 1, -1):
        lo = LO.add(lo, lo_term)
        hi = HI.add(hi, hi_term)
        yield j, lo, min(hi, ONE)
        # P(j-1) / P(j) = (j/(n-j+1)) ((1-p)/p), all terms nonnegative.
        if j > stop:
            r_lo = LO.multiply(LO.divide(j, n-j+1), lo_odds)
            r_hi = HI.multiply(HI.divide(j, n-j+1), hi_odds)
            lo_term = LO.multiply(lo_term, r_lo)
            hi_term = HI.multiply(hi_term, r_hi)


def upper_tail(n, k, p):
    """Enclose the *inclusive* one-sided binomial tail P(X >= k); k=n+1 is allowed."""
    _validate(n, p)
    require(type(k) is int and 0 <= k <= n+1, "invalid threshold")
    if k == 0 or (p == ONE and k <= n):
        return ONE, ONE
    if k > n or p == ZERO:
        return ZERO, ZERO
    for _, lo, hi in _tails(n, p, k):
        if lo > D("0.9999999999999999999999999999999999999999"):
            return lo, ONE
    return lo, hi


def critical(n, p, alpha=ALPHA):
    """Smallest k with certified tail upper bound <= alpha, n+1 if none."""
    _validate(n, p)
    require(isinstance(alpha, D) and ZERO < alpha < ONE, "invalid alpha")
    if p == ZERO:
        return 1
    if p == ONE:
        return n+1
    for j, _, hi in _tails(n, p, 1):
        if hi > alpha:
            return j+1
    return 1


def test_record(n, correct, p):
    low, high = upper_tail(n, correct, p)
    cutoff = critical(n, p)
    reject = high <= ALPHA
    require(reject == (correct >= cutoff), "test and critical value disagree")
    return {"null_upper": str(p), "alpha": str(ALPHA),
            "critical_successes": cutoff, "p_lower": str(low), "p_upper": str(high),
            "reject": reject,
            "decision": "reject_under_protocol" if reject else "insufficient_evidence"}

