"""Exact algebra and finite examples for the A-root histogram bounds."""
from fractions import Fraction as F
from itertools import permutations, product, combinations
from math import factorial
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import chemical_histogram as h


class Histogram(unittest.TestCase):
    def test_repeats(self):
        for l in range(1, 25):
            marked = set(range(2, l-2))
            m = [int(i in marked)+int(i+1 in marked) for i in range(l-1)]
            self.assertEqual(sum(m), 2*max(l-4, 0))
            self.assertEqual(m.count(2), max(l-5, 0))
            self.assertEqual(sum(k*k for k in m), sum(m)+2*m.count(2))

    def test_perfect_pair_bound(self):
        # Ordered quadruples of labelled (and possibly repeated) edges.
        for n in range(1, 10):
            for edges in product(range(n), repeat=4):
                def near(i, j):
                    return abs(edges[i]-edges[j]) <= 1
                if all(any(i != j and near(i, j) for j in range(4))
                       for i in range(4)):
                    self.assertTrue((near(0, 1) and near(2, 3)) or
                                    (near(0, 2) and near(1, 3)) or
                                    (near(0, 3) and near(1, 2)))

    def test_density(self):
        L, r = F(47, 20), F(1, 5000)
        self.assertEqual(h.probability_mass(0, 3, L, r), 1)
        q = [h.probability_mass(L+i*r/64, L+(i+1)*r/64, L, r)
             for i in range(-128, 128)]
        self.assertTrue(all(type(t) is F and 0 < t < F(3, 128) for t in q))
        self.assertEqual(sum(q), 1)
        self.assertEqual(h.contrast(dict(enumerate(q))), {0: 0, 1: 0})

    def test_signs(self):
        for k in range(7):
            self.assertEqual(sum(s*j**k for j, s in enumerate(h.SIGNS)), 0)
        self.assertNotEqual(sum(s*j**7 for j, s in enumerate(h.SIGNS)), 0)

    def test_known_disjoint_records(self):
        for n5, n6 in ((63, 530), (183, 470)):
            read = [1]*(2*n5+2*n6)+[2]*n6
            counts = {128*i: n for i, n in enumerate(read)}
            # Trim three duplicate groups.  Clipped H3 loses 6/S.
            self.assertEqual(h.estimate(counts, 9000), F(n6-6, 9000))
            self.assertEqual(h.calibrated(counts, 9000, lambda _: 0, 0, 1),
                             n6/9000)
            self.assertLess(h.calibrated_bound(counts, 9000, 1.e-8, 1, 0, 1),
                            0.1)
        self.assertEqual(h.estimate({}, 100), 0)
        with self.assertRaises(ValueError):
            h.estimate({2: 1}, 100)

    def test_rate_coefficients(self):
        a, b, d = F(623, 2000), F(1, 8), F(1, 4)
        center = 4*d*(a-d)/a
        def coeffs(x):
            p = max(F(), -x)
            u = a-d-x-max(x, F())
            v = d+x
            total = 4*u+16*v-(2*u+4*v)**2/a+4*p*(1-p/b)
            return u+p, v, total
        self.assertEqual(coeffs(F())[2], center)
        for j in range(1, 101):
            s = F(j, 40000)
            plus, minus = coeffs(s), coeffs(-s)
            self.assertEqual(plus[2], center+8*s)
            self.assertEqual(minus[2], center+8*d*s/a-4*s*s*(1/a+1/b))
            self.assertTrue(all(y > 0 and abs(x/y-1) <= 66*s
                                for x, y in zip(plus, minus)))
        # Uniform rational bounds on the full interval, not a grid test.
        self.assertLess(4/(a-d), 66)
        self.assertLess(2/(d-F(1, 400)), 66)
        self.assertGreater(8*d/a-4*F(1, 400)*(1/a+1/b), 0)
        self.assertLess((8*(1-d/a)+4*F(1, 400)*(1/a+1/b))/center, 10)

    def test_rate_constants(self):
        self.assertLess(F(66, 400), F(1, 6))
        # Bound square roots in (HR8) upwards by rational numbers.
        self.assertGreater(F(283, 100)**2, 8)
        self.assertGreater(F(232, 100)**2, F(129, 24))
        self.assertLess(F(66, 2500)*F(615, 100), F(1, 6))
        self.assertGreater(F(5, 12*6*1800**2), F(5, 10**9))
        self.assertGreater(F(5, 12*11250**2), F(3, 10**9))

    def test_post_noise_binning(self):
        self.assertLess(288, 17**2)
        self.assertLess(F(66, 8000)*19, F(1, 6))
        self.assertGreater(F(5, 12*6*36000**2), F(5, 10**11))
        self.assertEqual(4*16*F(3, 2), 96)

    def test_bins(self):
        self.assertEqual(h.width(F(2), F(1, 10)), 8)
        self.assertEqual(h.aggregate({-1: 2, 0: 4, 1: 3, 4: 1}, 3),
                         {-1: 2, 0: 7, 1: 1})
        self.assertGreater(h.gaussian_lower(1, 10), 0.13)
        self.assertLess(h.gaussian_lower(1, 10), 0.14)


    def test_two_width_inverse(self):
        last = 2
        for i in range(401):
            t = i/200
            a, b = h.overlap_profile(t), h.overlap_profile(t/2)
            self.assertLess(a/b, last)
            last = a/b
            for gamma in (1/6, .217, 1/3):
                fit = h.two_width_fit(gamma*a, gamma*b)
                self.assertAlmostEqual(fit[0], t, places=11)
                self.assertAlmostEqual(fit[1], gamma, places=11)

    def test_hidden_matchings(self):
        for l in range(1, 8):
            for m in range(l+1):
                # By symmetry the first matching has edges i -> i, 0 <= i < m.
                # Each second matching is an injection on a left subset.
                tally = 0
                for left in combinations(range(l), m):
                    for right in permutations(range(l), m):
                        succ = {i:j for i,j in zip(left,right) if i<m and j<m}
                        circles = 0
                        while succ:
                            path = set()
                            i = next(iter(succ))
                            while i in succ:
                                path.add(i)
                                i = succ.pop(i)
                            circles += int(i in path)
                        tally += 3**circles
                total = factorial(l)**2//(factorial(l-m)**2*factorial(m))
                self.assertEqual(F(tally,total),h.matching_second(l,m,3))
                if m == 1:
                    self.assertEqual(h.matching_second(l,m,F(7,3)),
                                     1+F(4,3*l*l))

    def test_finite_risk_bounds(self):
        a, b, d, s = F(623,2000), F(1,8), F(1,4), F(1,100000)
        for u in (F(),s):
            # p is increasing and exceeds .8.
            p = (d-u)/(a-3*u)
            self.assertTrue(p > F(4,5) and p*(1-p) > F(15,100))
            self.assertTrue(623*(1-p) >= 120)
            common = 1-3*u/a
            self.assertEqual(common*(1-p)+3*u/a,(a-d+u)/a)
            self.assertEqual(common*(1-p),(a-d-2*u)/a)
            self.assertEqual(common*p+2*u/a,(d+u)/a)
        self.assertLess(F(2*8000,623)*F(100,15),14**2)
        self.assertLess(14**2*s,(F(45,1000)-20*s)**2)
        self.assertLess(F(623,4*63**2),F(4,100))
        self.assertLess(F(72,9999-72),F(1,100))
        self.assertLess(F(4000,1)*s/F(3,10),F(134,1000))
        self.assertGreater(F(94,100)*F(2,100)*F(98,100),F(18,1000))
        self.assertGreater(F(1,100*4*10**8*80001),F(1,10**16))
        sigma = F(1,100)
        self.assertLess((1/sigma + 4/(a-d-2*sigma)+1/(d+sigma))/a,650)
        self.assertLess(F(623*650,10**8),F(1,100))
        self.assertGreater(F(9,20*9**2*10**8),F(5,10**11))

    def test_root_alignment(self):
        for n in range(1,15):
            for pos_short, neg_long in product(range(n+1), repeat=2):
                for k in range(n+1):
                    m = pos_short+neg_long
                    if k+m+pos_short>n:
                        continue
                    five_pos=n-k-m-pos_short
                    five_neg=n-k+neg_long
                    self.assertEqual(five_pos+2*(k+m),five_neg+2*k)
                    self.assertEqual(five_pos+2*m,five_neg)


if __name__ == '__main__':
    unittest.main()
