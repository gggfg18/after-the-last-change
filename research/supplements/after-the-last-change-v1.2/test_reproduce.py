"""Checks independent of the argument in the manuscript. No third-party packages."""
import math
import unittest
from fractions import Fraction as F
from itertools import product
import reproduce as r


class Tests(unittest.TestCase):
    def test_distribution_and_scores(self):
        for i in range(-10,11):
            a = F(i,10)
            s,l = r.light_table(a)
            self.assertEqual(sum(s), F(1,2))
            self.assertEqual(sum(l), F(1,2))
            self.assertEqual(s[0]+l[0], F(1,2))
            self.assertEqual(r.oracle(l,s), F(1,2)+abs(a)/4)
            self.assertEqual(l[0]+s[1], F(1,2)+a/4)

    def test_density_on_original_time_axis(self):
        # Integrate in t, independently of the quantile midpoint calculation.
        n = 20000
        for rate in [0.1, 1., 10.]:
            median = math.log(2)/rate
            step = median/n
            for a in (-1,0,0.4,1):
                area = 0.
                for i in range(n):
                    t = (i+.5)*step
                    v = math.exp(-rate*t)
                    area += rate*v*(0.5+a*(0.5-v))*step
                self.assertAlmostEqual(area, float(r.light_table(F(str(a)))[0][0]), places=9)

    def test_log(self):
        c = r.calendar()
        self.assertEqual(c["seen_rows"],59)
        self.assertTrue(c["same_order"])
        self.assertEqual(c["live_60"], [40,45,48])
        self.assertEqual(c["live_60"],c["live_59"])

    def test_unlabeled_history_cannot_choose_a_sign(self):
        # Section 7.2. Each number is P(predict long | color). Conditioning
        # on any independent, unlabeled history gives another such rule.
        positive, negative = r.light_table(1), r.light_table(-1)
        for model in (positive, negative):
            self.assertEqual(r.oracle(*model), F(3, 4))
            self.assertEqual(tuple(map(sum, zip(*model))), (F(1, 2), F(1, 2)))
        for rule in product([F(i, 10) for i in range(11)], repeat=2):
            def accuracy(model):
                return sum((1-q)*short + q*long
                           for q, short, long in zip(rule, *model))
            self.assertEqual(accuracy(positive) + accuracy(negative), 1)

    def test_joint_tv_at_nonnegative_ages(self):
        # Integrate over the residual quantile u=1-exp(-lambda W). Given
        # survival to s, the original duration quantile is 1-exp(-lambda s)*(1-u).
        # Integrate piecewise at all jumps. Midpoints are exact on each piece.
        half = F(1, 2)
        for survival in [F(1), F(4, 5), half, F(1, 4), F(1, 100)]:
            cut = max(F(0), 1-half/survival)
            for a in [F(-1), F(0), F(1, 10), F(4, 5), F(1)]:
                linear_tv = step_tv = F(0)
                def red(u):
                    return half + (a/2 if u > half else -a/2)
                for left, right in [(0, cut), (cut, half), (half, 1)]:
                    u = (left+right)/2
                    v = 1-survival*(1-u)
                    linear_tv += (right-left)*abs(r.kernel(a, v)-r.kernel(a, u))
                    step_tv += (right-left)*abs(red(v)-red(u))
                self.assertEqual(linear_tv, abs(a)*(1-survival)/2)
                self.assertLessEqual(step_tv, abs(a)/2)
                if survival <= half:
                    self.assertEqual(step_tv, abs(a)/2)
                    self.assertEqual(half+step_tv, r.constrained([half, half], half, step_tv)[0])

    def test_bayes_by_all_decoders(self):
        for weights in [(1,1,1),(4,3,3),(7,1,1,1)]:
            best = -1
            n = sum(weights)
            for counts in product(*(range(w+1) for w in weights)):
                if 2*sum(counts) != n:
                    continue
                best = max(best, max(sum(c if b else w-c for c,w,b in zip(counts,weights,rule))
                                    for rule in product((0,1), repeat=len(weights))))
            if n%2 == 0:
                self.assertEqual(F(best,n), r.sharp([F(w,n) for w in weights])[1])
            else:
                self.assertEqual(r.sharp([F(1,3)]*3)[1], F(5,6))

    def test_degenerate(self):
        self.assertEqual(r.sharp([1]),(F(1,2),F(1,2)))
        self.assertEqual(r.sharp([F(1,4),F(3,4)],0),(1,1))
        self.assertEqual(r.sharp([F(1,4),F(3,4)],1),(1,1))
        self.assertEqual(r.sharp([F(1,4),F(3,4)],F(3,4)),(F(3,4),1))
        self.assertRaises(ValueError,r.sharp,[1,1])
        self.assertRaises(ValueError,r.kernel,2,0)

    def test_small_grid(self):
        g = r.grid_check(6,3)
        self.assertEqual(g["groups"], (1+5+10)*7)
        self.assertEqual(g["failed"],0)

    def test_balance_and_limits(self):
        half = F(1,2)
        for weights in [(1,), (1,1), (1,1,1), (4,3,3), (8,1,1), (0,4,0,6)]:
            pi = tuple(F(v,sum(weights)) for v in weights)
            upper = r.sharp(pi)[1]
            for i in range(21):
                eps = F(i,20)
                acc, a, c = r.constrained(pi, half, eps)
                self.assertEqual(acc, min(upper, half+eps))
                self.assertEqual(r.oracle(a,c), acc)
                self.assertEqual(r.step_defect(a,c), acc-half)
        self.assertEqual(r.constrained([half,half], half, F(1,20))[0], F(11,20))
        self.assertRaises(ValueError, r.constrained, [1], 1, 0)
        self.assertRaises(ValueError, r.constrained, [1], half, 2)

    def test_constrained_by_direct_search(self):
        # Search all tables on a finer grid where a maximizing table exists.
        # Compare the oracle score with Eq. (6), using TV from the long row
        # against the marginal, independently of the step_defect function.
        for cols in [(12,12), (6,18), (6,6,12), (12,6,6)]:
            pi = tuple(F(c,24) for c in cols)
            for total in (8,12,16):
                b = F(total,24)
                for eps in (F(0),F(1,4),F(1,2),F(1)):
                    best = -1
                    for row in product(*(range(c+1) for c in cols)):
                        if sum(row) != total:
                            continue
                        tv = sum(abs(F(x,total)-p) for x,p in zip(row,pi))/2
                        if tv <= eps:
                            score = sum(max(x,c-x) for x,c in zip(row,cols))
                            best = max(best,score)
                    self.assertEqual(r.constrained(pi,b,eps)[0],F(best,24))

    def test_calibration(self):
        self.assertEqual(r.binomial_upper(5,3),F(1,2))
        self.assertEqual(r.binomial_upper(100,75),r.binomial_upper(100,74)-F(math.comb(100,74),2**100))
        s1,l1 = r.light_table(1)
        s2,l2 = r.light_table(F(4,5))
        tv = sum(abs(x-y) for x,y in zip(s1+l1,s2+l2))/2
        self.assertEqual(tv,F(1,20))
        self.assertEqual(l2[0]+s2[1],F(7,10))


if __name__ == "__main__":
    unittest.main()
