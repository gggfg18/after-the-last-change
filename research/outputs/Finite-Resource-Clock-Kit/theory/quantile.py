"""Finite-support quantile relaxation. Python >=3.10, no dependencies.

lower(n,w) estimates the necessary KL cost at normalized advantage w=v/V.
This is a floating-point calculation, not a directed interval certificate.
The optimizer describes the relaxation only, not a dynamical device.
"""
from math import exp, expm1, fsum, isfinite, log, log1p


def _validate(n, w):
    if type(n) is not int or n < 2:
        raise ValueError("n must be an integer >= 2")
    if not isfinite(w) or not 0 <= w < 1:
        raise ValueError("require 0 <= w < 1")


def _log_remainder(a):
    # a-log(1+a), with no subtraction of nearly equal terms for small a.
    if a >= .125:
        return a - log1p(a)
    y = 1/20
    for j in range(19, 1, -1):
        y = 1/j - a*y
    return a*a*y


def _exp_remainder(t):
    # exp(t)-1-t
    if abs(t) >= .125:
        return expm1(t) - t
    y = 1.
    for j in range(14, 2, -1):
        y = 1 + y*t/j
    return .5*t*t*y


def _next(a):
    """Return b in (0,1) solving (1+a)e^-a = (1-b)e^b.

    Put y=-log(1-b). The increasing convex function y+exp(-y)-1
    must equal A=a-log(1+a). Both a and A+1 are upper brackets.
    Newton from above avoids the steep derivative in b near 1.
    """
    if a >= 45:
        return 1.  # 1-b is below half an ulp here
    A = _log_remainder(a)
    y = min(a, A+1)
    for _ in range(12):
        delta = (_exp_remainder(-y) - A)/(-expm1(-y))
        y -= delta
        if abs(delta) <= 2e-15*y:
            break
    return -expm1(-y)


def _partition(n, first):
    a = [first]
    for _ in range(n-1):
        a.append(_next(a[-1]))
    # d_i=u(1-h_i)=a_i+2*sum_{j>i} a_j. Sum the small cells first.
    d = [0.]*n
    tail = 0.
    for i in range(n-1, -1, -1):
        d[i] = a[i] + 2*tail
        tail += a[i]
    return fsum(a), a, d


def _value(n, first, w):
    u, a, d = _partition(n, first)
    if u < 1:
        # Under the reference weights a_i/u, the exact mean of h_i is 0.
        # Avoid catastrophic cancellation in both mean and log-mgf.
        t = [u-v for v in d]
        log_extra = fsum((p/u)*_exp_remainder(x) for p, x in zip(a, t))
        slope = fsum((p/u)*(x/u)*expm1(x) for p, x in zip(a, t))/(1+log_extra)
        return slope-w, w*u-log1p(log_extra)
    # Keep 1-w rather than evaluating 1-(close to 1). Never form exp(u).
    weights = [p*exp(-x) for p, x in zip(a, d)]
    s = fsum(weights)
    deficit = fsum(p*x for p, x in zip(weights, d))/(u*s)
    return (1-w)-deficit, (w-1)*u+log(u)-log(s)


def _solve(n, w):
    _validate(n, w)
    if w < 1e-9:
        # The optimal partition tends to the equal partition. The omitted
        # terms are O(w^4) in the cost and O(w^3) in the tilt parameter.
        u = 3*w/(1-1/n**2)
        return .5*w*u, None
    lo, hi = 0., (8*w/n)/(1-w)
    while _value(n, hi, w)[0] < 0:
        hi *= 2
    for _ in range(64):
        mid = (lo+hi)/2
        if mid == lo or mid == hi:
            break
        if _value(n, mid, w)[0] < 0:
            lo = mid
        else:
            hi = mid
    first = (lo+hi)/2
    return _value(n, first, w)[1], first


def lower(n, w):
    """Necessary KL lower bound, advantage w normalized by the Gamma TV."""
    return _solve(n, float(w))[0]


def optimizer(n, w):
    """Return (tilt, equilibrium weights, tilted weights), sorted by mu/pi."""
    w = float(w)
    _, first = _solve(n, w)
    if first is None:
        u = 3*w/(1-1/n**2)
        pi = [(1+(n-1-2*i)*u/(3*n))/n for i in range(n)]
        d = [u*(2-(2*i+1)/n) for i in range(n)]
    else:
        u, a, d = _partition(n, first)
        pi = [v/u for v in a]
    raw = [p*exp(-z) for p, z in zip(pi, d)]
    total = fsum(raw)
    return u, pi, [v/total for v in raw]


if __name__ == "__main__":
    import argparse
    import json
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    parser.add_argument("w", type=float, help="normalized advantage v/V")
    args = parser.parse_args()
    try:
        print(json.dumps(dict(n=args.n, w=args.w, necessary_B=lower(args.n, args.w))))
    except ValueError as e:
        parser.error(str(e))
