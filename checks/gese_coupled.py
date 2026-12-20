"""Local transport dual, orientation and two-frequency checks. Standard library only."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import isclose, pi, sqrt
from pathlib import Path
import random
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import gese_coupled as sites, gese_coupled_modes as modes


class SiteTests(unittest.TestCase):
    def test_public_entries(self):
        miss, result = sites.bounds("M13-20", F(".347"))
        self.assertEqual(miss, F(9,80))
        self.assertEqual(result["=="][0], F(359,3000))
        self.assertEqual(result["--"][0], F(71,1200))
        self.assertEqual(min(x[0] for x in result.values()), F(157,3000))
        miss, result = sites.bounds("M13-25", F(".154"))
        self.assertTrue(miss > F(".0568"))
        self.assertEqual(min(x[0] for x in result.values()), F(".01365"))
        self.assertEqual(sites.target(F(1,5), F(105,304)), (F(105,304), F(94,304), F(105,304)))
        with self.assertRaises(ValueError):
            sites.target(F(1,10), F(1,2))

    def test_lower_endpoint_certificates_are_nondecreasing(self):
        for t in (20, 25):
            _, result = sites.bounds("M13-"+str(t), sites.NMR[t][1])
            for bound, v in result.values():
                self.assertGreaterEqual(v[0]-2*v[1]+v[2], 0)
                self.assertGreater(bound, 0)

    def test_budget_inversion_and_nonideal_cap(self):
        self.assertEqual(sites.pure_se_cap(sites.shares("M13-20")),
                         (F(".297"), F(".294")))
        self.assertEqual(sites.pure_se_cap(sites.shares("M13-25")),
                         (F(".1475"), F(".140")))
        for t in (20,25):
            name = f"M13-{t}"
            allowed = [sites.permitted(name,F(".01"),r) for r in sites.REGIMES[1:]]
            self.assertEqual(sum(a is not None for a in allowed), 4 if t==20 else 1)
            self.assertEqual(max(a[1] for a in allowed if a is not None),
                             F(457,1500) if t==20 else F(2699,18000))
            for regime, part in zip(sites.REGIMES[1:], allowed):
                self.assertIsNone(sites.permitted(name,F(0),regime))
                if part is not None:
                    for j, q in enumerate(part):
                        p = sites.shares(name)
                        self.assertEqual(sites.edit_bound(p,F(t,100),q,regime)[0], F(".01"))
                        off = q + (2*j-1)*F(1,10**6)
                        self.assertGreater(sites.edit_bound(p,F(t,100),off,regime)[0], F(".01"))

    def test_against_explicit_assignments(self):
        # Six equal masses, 3/4/2-fold and missing cells. Directly assign
        # target classes, and count necessary edited incidences at each site.
        rng = random.Random(321)
        for qn in range(4):
            t = [0]*qn + [2]*qn + [1]*(6-2*qn)
            perms = set(permutations(t))
            src = [rng.choice([(1,0), (2,1), (1,1), (2,2), (0,3)])
                   for _ in range(5)] + [None]
            p = {k: F(n,6) for k, n in Counter(src).items() if k is not None}
            for regime in sites.REGIMES:
                def best_at_old(u, v, direction):
                    if direction == "=":
                        return abs(u-v)
                    candidates = range(u+1) if direction == "-" else range(u, max(u,v)+1)
                    return min(abs(k-v) for k in candidates)

                def brute(perm):
                    n = 0
                    for old, j in zip(src, perm):
                        if old is None:
                            continue
                        n += 2*best_at_old(old[0], j, regime[0])
                        n += best_at_old(old[1], 2-j, regime[1])
                    return F(n,18)

                value, _ = sites.edit_bound(p, F(1,5), F(qn,6), regime)
                self.assertEqual(value, min(map(brute, perms)))

    def test_certificate_bound_if_printing_margins_change(self):
        for name in ("M13-20", "M13-25"):
            q = sites.NMR[sites.SOURCE[name][0]][0]
            original = sites.bounds(name, q)[1]
            relaxed = sites.bounds(name, q, "1")[1]
            for k in sites.REGIMES:
                self.assertGreaterEqual(original[k][0], relaxed[k][0])
                self.assertGreater(relaxed[k][0], 0)


class ResonanceTests(unittest.TestCase):
    def test_direction_reversal_and_order(self):
        for ge, delay in ((20, F("2.08")), (25, F("1.494"))):
            rows = modes.ROWS[ge]
            (a,_), (b,_), *_ = modes.extremes(rows)
            self.assertTrue(a > 1 > b)
            self.assertGreater(modes.drift(a,b,.1), 1.23)
            self.assertEqual(modes.thermal_order(ge, rows)[0], delay)
            self.assertTrue(modes.extremes(rows, F(".01"))[1][0] > 1)
        self.assertEqual(modes.extremes(modes.ROWS[30])[2:], (0,0))

    def test_storage_difference(self):
        for r in (1.1, 1.6, 3., 10.):
            for branches in ([(1.,1/sqrt(r))], [(1.,.01),(2.,1.),(.1,20.)]):
                a, x = modes.evaluate(branches, 1.)
                b, y = modes.evaluate(branches, r)
                self.assertTrue(1 < b/a < r*r)
                lhs, rhs = b-a, (r-1)*sqrt(x*y/r)
                self.assertLessEqual(lhs, rhs+1.e-12)
                if len(branches) == 1:
                    self.assertTrue(isclose(lhs, rhs))

    def test_two_times(self):
        for lo, hi in ((5000.,8000.), (1000.,5000.), (3500.,8800.)):
            a, b, eta = 4.304e9, 4.38e9, 10**10.81
            w = modes.two_times(a,b,eta,lo,hi)
            self.assertTrue(all(m > 0 and t > 0 for m, t in w))
            self.assertTrue(isclose(sum(m*t for m,t in w), eta, rel_tol=1e-13))
            for hz, wanted in ((lo,a), (hi,b)):
                s, d = modes.evaluate(w, 2*pi*hz)
                self.assertTrue(isclose(s, wanted, rel_tol=1e-13))
                self.assertLess(d/s, .1)
            _, fastest, slowest, span = modes.spectrum_bounds(20, "1.080", 10**10.8)
            self.assertLess(w[0][1], fastest)
            self.assertGreater(w[1][1], slowest)
            self.assertGreater(w[1][1]/w[0][1], span)


if __name__ == "__main__":
    unittest.main()
