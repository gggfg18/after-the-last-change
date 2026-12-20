"""Checks of the finite-atom entropy bound, without frontier.py."""
import math
import random
import unittest
from decimal import Decimal as D, localcontext

from quantile import lower, optimizer


def binary_reference(w):
    # Minimize binary KL directly over q, keeping p-q=w. The derivative
    # along this line is log(p(1-q)/(q(1-p)))-w/(q(1-q)).
    with localcontext() as c:
        c.prec = 70
        v = D.from_float(w)
        lo, hi = D(0), 1-v
        for _ in range(185):
            q = (lo+hi)/2
            p = q+v
            if (p*(1-q)/(q*(1-p))).ln() < v/(q*(1-q)):
                lo = q
            else:
                hi = q
        return float(p*(p/q).ln()+(1-p)*((1-p)/(1-q)).ln())


def midpoints(p):
    return [2*math.fsum(p[:i])+v-1 for i, v in enumerate(p)]


def mgf(p, u):
    return math.fsum(a*math.exp(u*h) for a, h in zip(p, midpoints(p)))


class FiniteQuantiles(unittest.TestCase):
    def test_binary_minimum(self):
        for w in (1e-8, 1e-4, .10, .50, .80, .91, .95, .99):
            ref = binary_reference(w)
            self.assertAlmostEqual(lower(2, w)/ref, 1, delta=5e-13)

    def test_limits(self):
        for n in (2, 3, 17, 128):
            self.assertEqual(lower(n, 0), 0)
            for w in (1e-20, 1e-10, 1e-9, 1e-8):
                self.assertAlmostEqual(lower(n,w)/(w*w), 1.5/(1-1/n**2), delta=3e-13)
        w = math.nextafter(1., 0.)
        self.assertAlmostEqual(lower(2, w), -math.log1p(-w), delta=1e-13)
        self.assertTrue(math.log(2/(1-w))-1 <= lower(128, w) < lower(3, w))

    def test_primal_dual(self):
        for n in (2, 3, 5, 12, 32):
            for w in (.001, .05, .30, .75, .97, .9999, math.nextafter(1.,0.)):
                u, pi, mu = optimizer(n, w)
                self.assertGreater(u, 0)
                self.assertTrue(all(p > 0 for p in pi))
                self.assertTrue(all(q >= 0 for q in mu))
                self.assertAlmostEqual(math.fsum(pi), 1, delta=2e-15)
                self.assertAlmostEqual(math.fsum(mu), 1, delta=2e-15)
                # Evaluate the original pairwise overlap, not the midpoint sum.
                gain = 1-math.fsum(min(pi[i]*mu[j], pi[j]*mu[i])
                                  for i in range(n) for j in range(n))
                self.assertAlmostEqual(gain, w, delta=3e-14)
                cost = math.fsum(q*math.log(q/p) for p, q in zip(pi,mu) if q)
                self.assertAlmostEqual(cost, lower(n, w), delta=1e-12)

    def test_global_partition(self):
        rng = random.Random(614)
        for n in (2, 3, 4, 7):
            for w in (.15, .50, .90):
                u, p, _ = optimizer(n,w)
                peak = mgf(p, u)
                self.assertLess(peak, math.sinh(u)/u)
                for a, b in zip(p, p[1:]):
                    lhs, rhs = (1+u*a)*math.exp(-u*a), (1-u*b)*math.exp(u*b)
                    self.assertAlmostEqual(lhs, rhs, delta=2e-14)
                for _ in range(300):
                    points = [0.] + sorted(rng.random() for _ in range(n-1)) + [1.]
                    other = [b-a for a,b in zip(points, points[1:])]
                    self.assertLessEqual(mgf(other,u), peak*(1+1e-14))

    def test_monotonicity(self):
        for w in (.01, .5, .90, .9999):
            costs = [lower(n,w) for n in range(2,11)]
            self.assertTrue(all(a > b for a,b in zip(costs,costs[1:])))
        values = [lower(5,w) for w in (0., .1, .5, .7, .98, .99)]
        self.assertTrue(all(a < b for a,b in zip(values,values[1:])))

    def test_first_relevant_threshold(self):
        # d=2, ratio 20. Use 70-digit direct arithmetic for the Gamma gap.
        with localcontext() as c:
            c.prec = 70
            y = 2*D(20).ln()/19
            v = (-y).exp()*(1+y)-(-20*y).exp()*(1+20*y)
            w = float(D(".82")/v)
        self.assertTrue(1.83340304515 < lower(3, w) < 1.83340304516)

    def test_bad_arguments(self):
        for n,w in ((1,.5),(3.0,.2),(0,.3),(2,-1),(2,1),(2,math.nan),(2,math.inf)):
            with self.assertRaises(ValueError):
                lower(n,w)


if __name__ == "__main__":
    unittest.main()
