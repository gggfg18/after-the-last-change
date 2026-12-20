"""Reproduce the finite examples in After the Last Change. Python 3.9+, standard library.

Run 'python reproduce.py' to print canonical JSON. Use '--check' to compare
with results.json. No files are changed by either command.
"""
import argparse
import json
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, log
from pathlib import Path

HALF = F(1, 2)


def powerset_sums(pi):
    """All deterministic rules 'predict long on B', with their mass."""
    return {sum(b, F(0)) for k in range(len(pi)+1) for b in combinations(pi, k)}


def sharp(pi, b=HALF):
    """Range of oracle accuracy for fixed duration-label and record marginals."""
    pi, b = tuple(map(F, pi)), F(b)
    if not pi or sum(pi) != 1 or min(pi) < 0 or not 0 <= b <= 1:
        raise ValueError("Expected a probability vector and a probability.")
    return max(b, 1-b), 1-min(abs(p-b) for p in powerset_sums(pi))


def oracle(long_row, short_row):
    """Rows are JOINT probabilities in the same column order."""
    if len(long_row) != len(short_row) or not long_row:
        raise ValueError("Mismatched tables.")
    if min((*long_row, *short_row)) < 0 or sum(long_row)+sum(short_row) != 1:
        raise ValueError("Not a joint probability table.")
    return sum(max(x, y) for x, y in zip(long_row, short_row))


def kernel(a, u):
    """Probability of red given the duration quantile u = 1-exp(-lambda*t)."""
    a, u = F(a), F(u)
    if abs(a) > 1 or not 0 <= u <= 1:
        raise ValueError("Parameter out of range.")
    return HALF+a*(u-HALF)


def light_table(a):
    """Rows short, long. Columns red, blue. Midpoint integration is exact for affine q."""
    rows = []
    for midpoint in [F(1,4), F(3,4)]:
        red = HALF*kernel(a, midpoint)
        rows.append((red, HALF-red))
    return tuple(rows)


def calendar():
    """A bit is 1 when the region is frozen. Numbers and elapsed times are not recorded."""
    rows = [tuple(int(t % p == 0) for p in (3,4,5)) for t in range(1,61)]
    log60 = [r for r in rows if not all(r)]
    log59 = rows[:59]
    def live(rs):
        return [len(rs)-sum(column) for column in zip(*rs)]
    return {"seen_rows": len(log60), "same_order": log60 == log59,
            "live_60": live(rows), "live_59": live(log59)}


def compositions(n, k):
    """Positive ordered compositions. Distinct columns are labelled."""
    if k == 1:
        yield (n,)
        return
    for cuts in combinations(range(1, n), k-1):
        ends = (0,)+cuts+(n,)
        yield tuple(y-x for x, y in zip(ends, ends[1:]))


def grid_check(n=12, max_k=4):
    """Exhaust all integer 2-by-k tables of total n with positive column sums.

    For each (column sums, long row total), the upper bound is attainable on
    this grid. The independent lower-bound witness may need denominator n^2.
    It is checked separately, without rounding its entries to the grid.
    """
    if n < 1 or not 1 <= max_k <= n:
        raise ValueError("Require 1 <= max_k <= n.")
    groups = tables = lower_witnesses = 0
    for k in range(1, max_k+1):
        for cols in compositions(n,k):
            maximum = [-1]*(n+1)
            for row in product(*(range(c+1) for c in cols)):
                score = sum(max(x, c-x) for x,c in zip(row,cols))
                r = sum(row)
                maximum[r] = max(maximum[r], score)
                tables += 1
            pi = tuple(F(c,n) for c in cols)
            for r, score in enumerate(maximum):
                groups += 1
                b = F(r,n)
                lo, hi = sharp(pi,b)
                if hi != F(score,n):
                    raise ArithmeticError((cols,r,hi,score))
                val = oracle(tuple(b*p for p in pi), tuple((1-b)*p for p in pi))
                if val != lo:
                    raise ArithmeticError(("independent",cols,r,lo,val))
                lower_witnesses += 1
    return {"n":n, "max_k":max_k, "groups":groups, "tables":tables,
            "independent_witnesses":lower_witnesses, "failed":0}


def binomial_upper(n, k):
    """One-sided fair-binomial tail, from k through n successes."""
    return F(sum(comb(n,j) for j in range(k,n+1)), 2**n)


def constrained(pi, b, eps):
    """Eq. (6) and a witness. T is exponential, long iff T > m, P(long)=b.

    The two rows are joint masses. Divide by b or 1-b to get the mark law
    for a given duration class. Column order is that of pi.
    """
    pi, b, eps = tuple(map(F, pi)), F(b), F(eps)
    if (not pi or min(pi) < 0 or sum(pi) != 1
            or not 0 < b < 1 or not 0 <= eps <= 1):
        raise ValueError("Expected a probability vector, 0 < b < 1, 0 <= eps <= 1.")
    best = F(-1)
    for mask in product((False, True), repeat=len(pi)):
        p = sum((v for v, keep in zip(pi, mask) if keep), F(0))
        x = min(p, b, b*(p+eps))
        score = 1-b + 2*x-p
        if score > best:
            best = score
            inside = x/p if p else F(0)
            outside = (b-x)/(1-p) if p < 1 else F(0)
            long_row = tuple(v*(inside if keep else outside)
                             for v, keep in zip(pi, mask))
    short_row = tuple(v-z for v, z in zip(pi, long_row))
    return best, long_row, short_row


def step_defect(long_row, short_row):
    """Supremum in Eq. (4) for the two-piece model of Appendix B only."""
    b = sum(long_row)
    if not 0 < b < 1:
        raise ValueError("Both duration classes must have positive probability.")
    return (1-b)*sum(abs(u/b-v/(1-b)) for u, v in zip(long_row, short_row))/2


def check_constructions(n=9, max_k=4):
    """Check witnesses and limits. Does not discretize the continuous age variable."""
    count = 0
    for k in range(1, max_k+1):
        for cols in compositions(n, k):
            pi = tuple(F(c, n) for c in cols)
            for r in range(1, n):
                b = F(r, n)
                lower, upper = sharp(pi, b)
                prev = lower
                for eps in (F(0), F(1,20), F(1,4), F(1)):
                    best, long_row, short_row = constrained(pi, b, eps)
                    valid = (sum(long_row) == b and sum(short_row) == 1-b
                             and tuple(map(sum, zip(long_row, short_row))) == pi
                             and oracle(long_row, short_row) == best
                             and step_defect(long_row, short_row) <= eps
                             and prev <= best <= upper
                             and (eps != 0 or best == lower)
                             and (eps != 1 or best == upper))
                    if not valid:
                        raise ArithmeticError((pi, b, eps, best))
                    prev = best
                    count += 1
    return {"n": n, "max_k": max_k, "witnesses": count,
            "eps": ["0", "1/20", "1/4", "1"], "failed": 0}


def report():
    marks = {}
    for a in [-1, -HALF, 0, HALF, 1]:
        sh,lo = light_table(a)
        marks[str(a)] = {"joint_short_red_blue":list(map(str,sh)),
                         "joint_long_red_blue":list(map(str,lo)),
                         "red_marginal":str(sh[0]+lo[0]),
                         "oracle":str(oracle(lo,sh)),
                         "red_means_long":str(sh[1]+lo[0])}
    examples = {}
    for weights in [(1,1),(4,3,3),(1,1,1),(8,1,1),(1,)]:
        pi = tuple(F(x,sum(weights)) for x in weights)
        examples[",".join(map(str,pi))] = list(map(str,sharp(pi)))
    return {"calendar":calendar(), "light_models":marks, "bounds":examples,
            "grid":grid_check(), "median_for_rate_1":round(log(2),10),
            "constructions":check_constructions(),
            "balanced_at_epsilon_0.05":str(constrained([HALF, HALF], HALF, F(1,20))[0]),
            "illustrative_one_sided_p_75_of_100":float(binomial_upper(100,75))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    data = report()
    if args.check:
        saved = json.loads(Path(__file__).with_name("results.json").read_text(encoding="utf-8"))
        if data != saved:
            raise SystemExit("Mismatch with results.json")
        print("OK. Exact tables and illustrative values match results.json.")
    else:
        print(json.dumps(data, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
