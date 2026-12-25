"""Finite algebra checks for SMOOTH_SHEAR. No thermodynamic extrapolation."""
from fractions import Fraction
from itertools import combinations, product
from math import ceil, sqrt
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from checks.shear_limits import alternating, expectation, extremes, tilt


C = .9


def prism(height, braced, jitter=0.):
    rng = np.random.default_rng(31 + height)
    points = [(x, y, z) for z in range(height+1) for x, y in product(range(2), repeat=2)]
    # Use all even columns, close the odd one outside braced layers.
    marks = [x == 0 or z in braced for x, y, z in points]
    xyz = np.asarray(points)*[1., 1., C] + rng.uniform(-jitter, jitter, (len(points), 3))
    rows = []
    for i, j in combinations(range(len(points)), 2):
        diff = xyz[i] - xyz[j]
        norm = np.linalg.norm(diff)
        if norm <= (1.48 if marks[i] and marks[j] else 1.38):
            row = np.zeros_like(xyz)
            row[i] = diff/norm
            row[j] = -diff/norm
            rows.append(row.ravel())
    return np.stack(rows), xyz


class SmoothShear(unittest.TestCase):
    def test_one_and_two_braces(self):
        for d in (2, 3, 5, 8):
            for fixed, nullity in (([], 8), ([0], 7), ([0, d], 6), ([1, d], 6)):
                a, xyz = prism(d, fixed)
                self.assertEqual(xyz.size-np.linalg.matrix_rank(a, tol=1.e-11), nullity)
            a, xyz = prism(d, [0, d], .0002)
            self.assertEqual(xyz.size-np.linalg.matrix_rank(a, tol=1.e-10), 6)
            for k in np.eye(3):
                np.testing.assert_allclose(a@np.cross(xyz, k).ravel(), 0., atol=2.e-14)

    def test_exact_cutoff_margins(self):
        # The total perturbation of a displacement with l1-length j is
        # bounded by j*epsilon for the step part, plus two endpoint jitters.
        eps = 1./2000
        for e in product(range(-2, 3), repeat=3):
            if e == (0, 0, 0):
                continue
            n = sum(map(abs, e))
            r = np.linalg.norm(np.multiply(e, [1, 1, C]))
            lo, hi = r-eps*(n+2), r+eps*(n+2)
            if n == 1 or (n == 2 and abs(e[2]) == 1):
                self.assertLess(hi, 1.38)
            elif n == 2 and abs(e[0]) == abs(e[1]) == 1:
                self.assertGreater(lo, 1.38)
                self.assertLess(hi, 1.48)
            else:
                self.assertGreater(lo, 1.48)
        self.assertGreater(3*(C-sqrt(3)*eps)-2*eps, 1.48)

    def test_second_difference_is_an_integer_identity(self):
        # Use coordinates (x,y,z/10) with z increasing by 9 per level.
        rng = np.random.default_rng(221)
        for d in (3, 7, 23):
            field = rng.integers(-40, 41, (d+1, 2, 2, 3))
            def first(axis, comp):
                return np.diff(field[..., comp], axis=axis)
            s = first(1, 1)[:, 0, 0] + first(2, 0)[:, 0, 0]
            # q13=9*s13, q23=9*s23.
            q13 = 9*first(1, 2)[:-1, 0, :] + 10*first(0, 0)[:, 0, :]
            q23 = 9*first(2, 2)[:-1, :, 0] + 10*first(0, 1)[:, :, 0]
            q33 = 10*first(0, 2)
            sides = np.diff(q23, axis=1)[:, 0] + np.diff(q13, axis=1)[:, 0]
            xyz = np.diff(np.diff(q33, axis=1), axis=2)[:, 0, 0]
            np.testing.assert_array_equal(100*np.diff(s, n=2),
                                          10*np.diff(sides)-18*xyz[:-1])

    def test_stationary_korn_identity_on_rectangular_tori(self):
        rng = np.random.default_rng(271)
        field = rng.normal(size=(5, 7, 11, 3))
        length = [1, 1, C]
        g = np.stack([(np.roll(field, -1, axis=j)-field)/length[j]
                      for j in range(3)], axis=-1)
        adj_trace = sum((np.roll(field[..., j], 1, axis=j) - field[..., j])/length[j]
                        for j in range(3))
        sym = .5*(g + np.swapaxes(g, -1, -2))
        self.assertAlmostEqual(2*np.sum(sym**2), np.sum(g**2)+np.sum(adj_trace**2), places=9)

    def test_exact_marks_and_finite_view_moments(self):
        a = Fraction(1, 1024)
        plus, minus = alternating([Fraction(0), a, a+(1-a)/4, a+3*(1-a)/4, Fraction(1)])
        d = 10**7
        h = Fraction(1, 3)
        mu = expectation(plus, lambda x: x)
        p = Fraction(d, 5*(d-1))
        beta = (1-p-h)/(1-mu)
        # Keep rational values even when the support lacks zero.
        laws = []
        for nu in (plus, minus):
            pi = {x: beta*w for x, w in nu.items()}
            pi[0] = pi.get(0, 0)+h
            pi[1] = pi.get(1, 0)+1-h-beta
            self.assertGreaterEqual(min(pi.values()), 0)
            self.assertEqual(sum(pi.values()), 1)
            self.assertEqual(expectation(pi, lambda x: x)*Fraction(d-1, 2*d), Fraction(1, 10))
            laws.append(pi)
        for i in range(4):
            for j in range(4-i):
                probs = [expectation(pi, lambda x: x**i*(1-x)**j) for pi in laws]
                self.assertEqual(*probs)

    def test_upper_and_lower_targets(self):
        for m in (2, 12, 25):
            a = 1.e-4/m**2
            d = ceil(1.e6/a)
            p = .2/(1-1/d)
            plus, minus = extremes(m, a)
            for g in (.05, .4, .75):
                h = g*C/2 + .001
                beta = (1-p-h)/(1-expectation(plus, lambda x: x))
                high, low = [tilt(nu, beta, h) for nu in (plus, minus)]
                q1, q0 = [1/d + (1-1/d)*pi[0] for pi in (high, low)]
                self.assertGreater(2*q0/C, g)
                self.assertLess(q0/C + 40/(a*d), g/2+.002)
                self.assertGreater(q1/C, 8/9-.001)


if __name__ == "__main__":
    unittest.main()
