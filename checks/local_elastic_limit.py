"""Exact lattice identities, geometry and numerical elasticity for Theorem 96."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys
import unittest
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from research import local_elastic_limit as lm


def diff(f, j):
    return np.roll(f, -1, axis=j)-f


def adjoint(f, j):
    return np.roll(f, 1, axis=j)-f


class LocalLimit(unittest.TestCase):
    def test_korn_and_divergence(self):
        rng = np.random.default_rng(1709)
        for shape in [(1, 3, 2), (5, 2, 6), (5, 7, 3)]:
            b = rng.integers(-3, 4, (*shape, 3))
            g = np.stack([diff(b, j) for j in range(3)], axis=-1)
            twice_sym = g+np.swapaxes(g, -2, -1)
            self.assertGreaterEqual(np.sum(twice_sym**2), 2*np.sum(g**2))
            f = rng.integers(-7, 8, (*shape, 3, 3, 3))
            f -= np.swapaxes(f, -1, -2).copy()
            h = np.stack([sum(adjoint(f[..., i, j], i) for i in range(3))
                          for j in range(3)], axis=-1)
            h += rng.integers(-5, 6, (3, 3))
            self.assertEqual(np.sum(h*g), 0)
            self.assertFalse(np.any(sum(adjoint(h[..., j], j) for j in range(3))))

    def test_real_chemical_geometry(self):
        pts, edges = lm.cell()
        self.assertEqual(len(set(map(tuple, pts % 120))), 40)
        deg = Counter()
        for i, j, q in edges:
            deg[i] += 1
            deg[j] += 1
        self.assertEqual([deg[i] for i in range(40)], [4]*8+[2]*32)
        self.assertEqual(Q(sum(deg.values()), len(pts)), Q(12, 5))
        closures = {(i, j, tuple((pts[j]-pts[i]+120*np.array(q)).tolist()))
                    for i, j, q in edges}
        index = {tuple(x % 120): i for i, x in enumerate(pts)}
        for s, t in product([-1, 1], repeat=2):
            a = np.array([s, t, s*t])
            for i, j, q in edges:
                d = a*(pts[j]-pts[i]+120*np.array(q))
                self.assertIn((index[tuple(a*pts[i] % 120)],
                               index[tuple(a*pts[j] % 120)], tuple(d)), closures)
        self.assertEqual(Counter(t for t, row in lm.rows()),
                         {'stretch': 48, 'bend': 80, 'twist': 112})

    def test_affine_and_stress_identity(self):
        mat, b = lm.array()
        m = mat.toarray()
        self.assertEqual(np.linalg.matrix_rank(m), 117)
        x, *_ = np.linalg.lstsq(m, b[:, 3], rcond=None)
        w = b[:, 3]-np.einsum("ij,j->i", m, x)
        np.testing.assert_allclose(np.einsum("i,ij->j", w, m), 0., atol=1.e-9)
        c = lm.stiffness()
        self.assertGreater(np.min(np.linalg.eigvalsh(c)), 0.1)
        np.testing.assert_allclose(c[3], np.einsum("i,ij->j", w, b), atol=1.e-8)
        np.testing.assert_allclose(np.delete(c[3], 3), 0., atol=1.e-9)
        self.assertAlmostEqual(c[3, 3]/2, 3.705986836, places=7)
        y = sum(w[r]*sum(np.outer(u, h-g) for i, j, g, h, x, u in legs)
                for r, (_, legs) in enumerate(lm.rows()))
        np.testing.assert_allclose(y[:, 2], 0., atol=1.e-8)
        self.assertAlmostEqual(y[1, 0]*4*np.sqrt(2), c[3, 3], places=7)

    def test_half_and_half_attainment(self):
        for k in (Q(3, 2), Q(4), Q(13, 5)):
            h = 2*k/(1+k)
            a = (k+1)/2
            self.assertEqual((h+h/k)/2, 1)
            self.assertEqual(sum(weight*(h/weight)**2 for weight in (1, k))/2, h)
            self.assertEqual(sum(2*h-h*h/weight for weight in (1, k))/2, h)
            self.assertGreater(a, h)
        low, high = 1.6, 2.5
        # A separate periodic finite-period check; the clamped limit is analytic.
        lo1, hi1 = lm.sample(1)
        lo8, hi8 = lm.sample(8)
        self.assertTrue(low < lo8 < lo1 < hi1 < hi8 < high)
        self.assertLess(max(lo8-low, high-hi8), .031)


if __name__ == '__main__':
    unittest.main()
