"""Run from this directory with python -B -m unittest -v."""

import unittest
from fractions import Fraction as Q
from itertools import product
from math import factorial

import certificate as cert


def polynomial(x, degree):
    return sum(Q(x**k, factorial(k)) for k in range(degree+1))


class ClockTests(unittest.TestCase):
    def test_full_certificate(self):
        bounds = cert.certify()
        self.assertTrue(all(isinstance(x, Q) for x in bounds.values()))
        self.assertGreater(bounds["accuracy_lo"], Q(".9283455"))
        self.assertLess(bounds["jumps_hi"], Q("1.639"))

    def test_zero_time(self):
        self.assertEqual(cert.p_ac(cert.NOMINAL, 0), (0, 0))

    def test_independent_symmetric_formula(self):
        # For unit rates the eigenvalues of -L are 0, 1, 3.
        # P_1(A,C) = 1/3 - exp(-1)/2 + exp(-3)/6.
        # Odd and even polynomials at negative arguments give a second enclosure.
        lo = Q(1, 3)-polynomial(-1, 130)/2+polynomial(-3, 129)/6
        hi = Q(1, 3)-polynomial(-1, 129)/2+polynomial(-3, 130)/6
        left, right = cert.p_ac((1, 1, 1, 1), 1)
        self.assertTrue(left < lo < hi < right)
        self.assertLess(right-left, Q(1, 10**45))

    def test_independent_rate_corners(self):
        low, high, fast, slow = cert.endpoints()
        first = cert.p_ac(slow, 1)
        last = cert.p_ac(fast, 1)
        for rates in product(*zip(low, high)):
            cert.check_balance(rates)
            if rates not in (slow, fast):
                left, right = cert.p_ac(rates, 1)
                self.assertTrue(first[1] < left < right < last[0])

    def test_invalid_inputs(self):
        with self.assertRaises(ArithmeticError):
            cert.p_ac((3, 2, 4, 1), 1)  # Exit rate exceeds uniformization rate.
        with self.assertRaises(ArithmeticError):
            cert.p_ac((3, 0, 4, 1), 1)
        with self.assertRaises(ArithmeticError):
            cert.p_ac(cert.NOMINAL, -1)
        with self.assertRaises(ArithmeticError):
            cert.exp_sum(66, 64)


if __name__ == "__main__":
    unittest.main()
