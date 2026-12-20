"""Theorem 78. Verify positive and negative tests for the radial problem."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys
import unittest
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import radial_inference as t


class RadialInverse(unittest.TestCase):
    def test_gaps(self):
        limits = [43971, 35001, 34607, 29980, 29772, 25084, 23096]
        for r, k, (_, _, _, lo, hi) in zip(t.CUTOFFS, limits, t.gaps()):
            self.assertTrue(t.wider(lo, hi, 2*k))
            self.assertFalse(t.wider(lo, hi, 2*k+2))
            self.assertTrue(lo < (r-k+1)**2 and hi > (r+k-1)**2)

    def test_all_corner_inversions(self):
        for p in product((0, 1), repeat=8):
            m = t.symbol(sum(p), p)
            self.assertEqual(t.solve(t.rows(), m), (32, p))
            self.assertEqual(t.law.dot((2, 4, -4, 6, -1, 0, -6, -1), m), 8*sum(p[:3]))
            self.assertEqual(m[5]-m[3], 2*(p[3]+p[6]+p[7]))
            if len(set(p[:3])) == 1:
                self.assertEqual(t.recover_p(m), p[0])
                if len(set(p[3:])) == 1:
                    self.assertEqual(t.recover_p(m, True), p[0])

    def test_nullspaces(self):
        for k, v in [(6, [2, 2, 2, -8, -11, 5, -6, 14]),
                     (7, [-1, 9, -6, -11, -2, 0, 3, 8])]:
            w = t.symbol(0, v)
            self.assertEqual(w[:k], [0]*k)
            self.assertNotEqual(w[k], 0)
            self.assertNotEqual(sum(v[:3]), 0)

    def test_equal_broadened_histograms(self):
        # The examples use the numerical reference q solely to exercise the
        # transport routine. The manuscript proofs allow every q in the bounds.
        q = F(1, 4)
        r = (t.law.S-3*q)/5
        for v, k in [([5]*3+[-3]*5, 43971),
                     ([2, 2, 2, -8, -11, 5, -6, 14], 25084),
                     ([-1, 9, -6, -11, -2, 0, 3, 8], 23096)]:
            p = [q]*3+[r]*5
            h = F(1, 100000)
            a = [w+h*j for w, j in zip(p, v)]
            b = [w-h*j for w, j in zip(p, v)]
            self.assertFalse(t.compatible(a, b, k))
            self.assertTrue(t.compatible(a, b, k+1))
            self.assertTrue(t.compatible(b, a, k+1))

    def test_fixed_crossing(self):
        self.assertEqual(t.fixed_gap(), (24623135552885, 25534169936566))
        a = [F(7, 20)]*3+[F(11, 100)]*5
        b = t.law.paired(a)
        self.assertFalse(t.compatible(a, b, 45482))
        self.assertTrue(t.compatible(a, b, 45483))

    def test_removed_peaks(self):
        a = [F(0)]*8
        self.assertTrue(t.compatible(a, a, 0))
        self.assertFalse(t.compatible(a, [F(1)]*8, 59000))
        with self.assertRaises(ValueError):
            t.law.selectivity(F(1))


if __name__ == "__main__":
    unittest.main()
