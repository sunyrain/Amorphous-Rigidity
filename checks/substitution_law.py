"""Theorem 77. Fixed-size Gibbs law and direct integer checks."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, log
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import substitution_law as s


class FixedComposition(unittest.TestCase):
    def test_geometric_patch(self):
        d = s.read_geometry()
        self.assertEqual(s.contacts(d), (5542551780389, 5555453182589, 8855816328049))
        self.assertEqual(s.check_motion(d, 65537),
                         (564, [9]*8, [11]*3+[15]*7+[13]*12))

    def test_radial_selection(self):
        ga, gb = s.shells(s.read_geometry())
        for x in product(range(2), repeat=8):
            y = s.paired(x)
            self.assertEqual(s.dot(ga, (1, *x))-21, sum(x[:3]))
            self.assertEqual(s.dot(gb, (1, *y))-5, sum(x[:3]))
            self.assertEqual(s.dot(gb, (1, *x))-5, sum(y[:3]))

    def test_position_permutation(self):
        z = s.B/(1-s.B)
        r = s.RATIO
        self.assertEqual(s.favor(s.B, r), s.A)
        self.assertEqual(3*s.A+5*s.B, s.S)
        self.assertEqual((s.S+76)/388, F(1, 5))
        self.assertEqual(2+2*(s.S+76)/388, F(12, 5))
        mass = F(0)
        for x in product(range(2), repeat=8):
            y = s.paired(x)
            self.assertEqual(s.paired(y), x)
            k = sum(x)
            self.assertEqual(k, sum(y))
            self.assertEqual(sum(x[:3]), y[3]+y[6]+y[7])
            self.assertEqual(sum(y[:3]), x[3]+x[6]+x[7])
            h = s.histogram(k)
            self.assertEqual(sum(h.values()), 2*(76+k))
            self.assertEqual(sum(t*v for t, v in h.items()), 388-76-k)
            mass += z**k*r**sum(x[:3])
        self.assertEqual(mass, (1+z*r)**3*(1+z)**5)

    def test_conditioned_counts(self):
        hist = Counter()
        for bits in product(range(2), repeat=8):
            for bits2 in product(range(2), repeat=8):
                hist[sum(bits)+sum(bits2), sum(bits[:3])+sum(bits2[:3])] += 1
        for k in range(17):
            counts = s.canonical_weights(2, k, F(1))
            self.assertEqual(sum(counts.values()), comb(16, k))
            tilted = s.canonical_weights(2, k)
            for j in counts:
                self.assertEqual(counts[j], hist[k, j])
                self.assertEqual(tilted[j], counts[j]*s.RATIO**j)

    def test_activation_marginals_at_finite_size(self):
        # At fixed k, the labels in each class are conditionally uniform.
        n = 200
        weights = s.canonical_weights(n, 320)
        mean = sum(j*v for j, v in weights.items())/sum(weights.values())
        pA = mean/(3*n)
        pB = (320-mean)/(5*n)
        self.assertLess(abs(pA-s.A), F(1, 1000))
        self.assertLess(abs(pB-s.B), F(1, 1000))
        self.assertGreater(pA, s.Q_HI)
        self.assertLess(pB, s.Q_LO)

    def test_rigorous_intervals(self):
        lo, hi, r = s.Q_LO, s.Q_HI, s.RATIO
        self.assertLess(121*F(20218, 100000)**3, 1)
        # Stronger finite-memory geodesic estimate, checked in composition_onset.
        self.assertEqual(lo, F(216, 1000))
        self.assertGreater(3*hi-hi**3, 1)
        self.assertLess(s.B, lo)
        self.assertGreater(s.A, hi)
        self.assertLess(1, s.selectivity(lo))
        self.assertLess(s.selectivity(hi), r)
        self.assertEqual(s.selectivity(s.A), r)
        # The gap has positive derivative, whose minimum is at the right end.
        self.assertGreater(2+3*r/(1+(r-1)*hi)**2-5*r/(r-(r-1)*hi)**2, 0)
        u, v = s.thresholds(lo)
        w, z = s.thresholds(hi)
        self.assertGreater(u, F("0.19831"))
        self.assertLess(w, F("0.19997"))
        self.assertGreater(v, F("0.20287"))
        self.assertLess(z, F("0.20576"))
        self.assertGreater(100*(v-u), F("0.456"))
        self.assertLess(100*(z-w), F("0.579"))
        self.assertEqual(s.thresholds(F(0)), (F(76, 388),)*2)
        self.assertEqual(s.thresholds(F(1)), (F(84, 388),)*2)

    def test_entropy_and_printed_estimates(self):
        x = s.Q_MC
        self.assertAlmostEqual(float(s.selectivity(x)), 1.609017648, 8)
        self.assertAlmostEqual(log(s.selectivity(x)), 0.475623836, 8)
        self.assertAlmostEqual(float(100*s.thresholds(x)[0]), 19.87106024, 7)
        self.assertAlmostEqual(float(100*s.thresholds(x)[1]), 20.36496753, 7)
        self.assertAlmostEqual(s.cost(x), 0.035067206, 8)
        self.assertAlmostEqual(s.cost(F(1, 5)), 0)
        dx = F(1, 10**5)
        diff = (s.cost(x+dx)-s.cost(x-dx))/(2*float(dx))
        self.assertAlmostEqual(diff, 3*log(s.selectivity(x)), 6)
        # Fisher tilting of the hypergeometric coefficient.
        n = 500
        k = int(s.S*n)
        j = round(3*n*x)
        exact = log(comb(8*n, k))-log(comb(3*n, j))-log(comb(5*n, k-j))
        self.assertLess(abs(exact/n-s.cost(F(j, 3*n))), .009)


if __name__ == "__main__":
    unittest.main()
