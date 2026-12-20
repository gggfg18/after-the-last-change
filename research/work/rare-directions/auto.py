"""Exact rational checks for autonomous all-count 100-step bounds."""
from fractions import Fraction as F
from math import factorial


def exp_bracket(x, n=64):
    """Taylor through n, then sum the geometric majorant to the remainder."""
    assert 0 < x < n + 2
    lo = sum(x**i / factorial(i) for i in range(n + 1))
    hi = lo + x**(n + 1) / factorial(n + 1) / (1 - x / (n + 2))
    return lo, hi


def h(a):
    return (1 - F(1, a))**(a - 1) / a


def max_upper(a, s):
    assert s > 1 and exp_bracket(s)[1] < 1 + a * s
    return (1 - F(1, 1 + a*s))**a / s


def lower():
    p = F(19, 20)
    a = 1933
    m = max_upper(a, F("9.8548"))
    assert 2 * p**a > 3976 * 10**323 * m * h(a)**99
    a = 1952
    m = max_upper(a, F("9.8657"))
    q = p - F(1, 2**100)
    assert 2 * q**a > 2098 * 10**327 * m * h(a)**100
    print("Exact lower bounds B>3.976e326, T>2.098e330")


def chain(r, rho, t, e_floor):
    p, q = rho/(1+rho), 1/(1+rho)
    z = sum(rho**i for i in range(99)) + rho**98
    a = (1-r) / z
    pi = [r] + [a*rho**min(i, 98) for i in range(100)]
    k = q*a/r
    right = [k] + [p]*99 + [0]
    left = [0] + [q]*99 + [p]
    assert sum(pi) == 1
    assert all(l+u <= 1 for l, u in zip(left, right))
    assert all(pi[i]*right[i] == pi[i+1]*left[i+1] for i in range(100))
    A = sum(pi[i]*(right[i]+left[i]) for i in range(101))
    assert A == 2*q*a*sum(rho**i for i in range(100))
    assert exp_bracket(t)[0] > e_floor
    assert exp_bracket(F(10))[0] > 20000 and 2**99 * 10**8 < 20000**10
    success = r*(1-F(1, e_floor))*p**99*(1-F(1, 10**8))
    assert success > F(19, 20)
    T = t/k + 200
    return A*T, T, success


if __name__ == "__main__":
    lower()
    B, _, p = chain(1-F(1, 10**8), F("1931.556"), F("9.855"), 19053)
    _, T, q = chain(F(1951, 1952), F("1951.052"), F("9.865"), 19244)
    assert B < 3979 * 10**323 and T < 2101 * 10**327
    assert F(3979,3976) < F(10008,10000) and F(2101,2098) < F(10015,10000)
    print("B example (scaled by 10^326), success lower", float(B/10**326), float(p))
    print("T example (scaled by 10^330), success lower", float(T/10**330), float(q))
