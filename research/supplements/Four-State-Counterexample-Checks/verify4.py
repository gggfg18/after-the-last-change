"""Certified four-state example for the single-read clock problem.

Python >=3.10, standard library only. Run with ``python verify4.py``.
All decimal inputs are exact. Every interval endpoint is an integer divided
by SCALE. Each product and reciprocal rounds outwards using integer division.
See log_pos() and expm() for explicit series remainder bounds.
No root finder, stochastic simulation or floating-point approximation is used.
"""
from fractions import Fraction

DIGITS = 72
SCALE = 10**DIGITS
TERMS = 56


def ceil_div(a, b):
    return -((-a)//b)


def decimal_string(n):
    s = str(abs(n)).zfill(DIGITS + 1)
    return ('-' if n < 0 else '') + s[:-DIGITS] + '.' + s[-DIGITS:]


class Interval:
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi):
        if lo > hi:
            raise ValueError('empty interval')
        self.lo, self.hi = lo, hi

    def __str__(self):
        return f'[{decimal_string(self.lo)}, {decimal_string(self.hi)}]'

    def __add__(self, other):
        b = I(other)
        return Interval(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-I(other))

    def __rsub__(self, other):
        return I(other) + (-self)

    def __mul__(self, other):
        b = I(other)
        p = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return Interval(min(p)//SCALE, ceil_div(max(p), SCALE))

    __rmul__ = __mul__

    def reciprocal(self):
        if self.lo <= 0 <= self.hi:
            raise ZeroDivisionError
        return Interval(SCALE**2//self.hi, ceil_div(SCALE**2, self.lo))

    def __truediv__(self, other):
        return self * I(other).reciprocal()

    def __rtruediv__(self, other):
        return I(other) * self.reciprocal()

    def mag(self):
        return max(abs(self.lo), abs(self.hi))


def I(x):
    if isinstance(x, Interval):
        return x
    if not isinstance(x, (int, str, Fraction)):
        raise TypeError('use an integer, decimal string or exact fraction')
    z = Fraction(x)*SCALE
    return Interval(z.numerator//z.denominator, ceil_div(z.numerator, z.denominator))


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def log_pos(x):
    # log x = 2 sum_{j>=0} z^(2j+1)/(2j+1), z=(x-1)/(x+1).
    # After reducing x by a power 2^k into [1/2,2], |z|<=1/3.
    # Tail from j=N on is at most 2 |z|^(2N+1)/(1-z^2).
    def reduced(y):
        z = (y-1)/(y+1)
        require(z.mag()*3 <= SCALE+3, 'logarithm range')
        zz = z*z
        term, partial = z, I(0)
        for j in range(86):
            partial += term/(2*j+1)
            term *= zz
        remainder = (2*term/(1-zz)).mag()
        return 2*partial + Interval(-remainder, remainder)

    y, k = I(x), 0
    require(y.lo > 0, 'positive argument required')
    while y.lo > 2*SCALE:
        y, k = y/2, k+1
    while 2*y.hi < SCALE:
        y, k = 2*y, k-1
    return reduced(y) + k*reduced(I(2))


def product(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def expm(matrix):
    # For X = matrix / 2^k, require the induced infinity norm <= 1/2.
    # exp(X) - sum_{j=0}^N X^j/j! has norm at most
    # 2*(1/2)^(N+1)/(N+1)! by the geometric series. This applies entrywise.
    from math import factorial
    n = len(matrix)
    norm = max(sum(x.mag() for x in row) for row in matrix)
    k = 0
    while norm*2 > SCALE * (2**k):
        k += 1
    # Bound refers to the exact scaled matrix before interval rounding.
    x = [[v/(2**k) for v in row] for row in matrix]
    total = term = [[I(int(i == j)) for j in range(n)] for i in range(n)]
    for j in range(1, TERMS+1):
        term = [[v/j for v in row] for row in product(term, x)]
        total = [[a+b for a, b in zip(row, step)] for row, step in zip(total, term)]
    err = ceil_div(SCALE, 2**TERMS * factorial(TERMS+1))
    total = [[v + Interval(-err, err) for v in row] for row in total]
    for _ in range(k):
        total = product(total, total)
    return total


def exp(x):
    return expm([[I(x)]])[0][0]


def verify():
    u, e, v = I('1.575'), I('0.0002'), I('1.57499987860245')
    s, ell = I('0.1'), I(2)
    r = log_pos(ell/s)/(ell-s)
    d = exp(-r*s)-exp(-r*ell)
    eu = exp(u)
    q = 1/u-1/(eu-1)
    p = q*eu/(1+q*(eu-1))
    b = u*p-log_pos(1+q*(eu-1))
    binary = (1+d*(p-q))/2
    pi = [44*e/126, 82*e/126, q-e, 1-q]
    L = [[I(0) for _ in range(4)] for _ in range(4)]
    forward = [I(82), I(302), r*(1-q)*q/(q-e)]
    require(all(x.lo > 0 for x in pi + forward + [d]), 'invalid witness')
    # The formulas imply sum(pi)=1 and detailed balance exactly.
    for i, rate in enumerate(forward):
        L[i][i+1] = rate
        L[i+1][i] = rate*pi[i]/pi[i+1]
    for i in range(4):
        L[i][i] = -sum(L[i])

    def last(t):
        P = expm([[a*t for a in row] for row in L])
        return [row[3] for row in P]

    # Guess short on states 1, 2, 3. The difference of last-column
    # probabilities has the reverse sign by row stochasticity.
    y = [(l-h)/d for l, h in zip(last(ell), last(s))]
    z = [w*exp(v*x) for w, x in zip(pi, y)]
    Z = sum(z)
    mean = sum(x*t for x, t in zip(y, z))/Z
    cost = v*mean-log_pos(Z)
    success = (1+d*mean)/2
    margin, gain = b-cost, success-binary
    for key, interval in [('u', u), ('b', b), ('D(mu || pi)', cost),
                          ('b - D(mu || pi)', margin), ('A_2(b)', binary),
                          ('A_rule', success), ('A_rule - A_2(b)', gain)]:
        print(key, interval)
    require(margin.lo > 0, 'budget not certified')
    require(gain.lo > 0, 'strict improvement not certified')
    require(b.hi < I('0.280745').lo, 'budget cutoff')
    require(margin.lo > I('3.22e-14').hi and margin.hi < I('3.24e-14').lo,
            'reported margin interval')
    require(gain.lo > I('1.07e-12').hi and gain.hi < I('1.09e-12').lo,
            'reported gain interval')
    print('PASS: strict gain at strictly smaller cost than the budget.')
    return margin, gain


if __name__ == '__main__':
    verify()

