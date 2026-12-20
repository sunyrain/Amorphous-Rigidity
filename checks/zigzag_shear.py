"""Theorem 99: exact minors and independent enumeration of the atomic cell."""
from fractions import Fraction as Q
from itertools import combinations, product
from collections import Counter
from pathlib import Path
import sys
import unittest
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from research import local_elastic_limit as le
from research import zigzag_shear as zs


def positions(h=Q(0), ratio=Q(1)):
    p, q = zs.geometry(h)
    q = zs.mul(ratio, q)
    d = np.array(zs.span(p, q), dtype=object)
    aa = [d*2*n for n in np.array(list(product([0, 1], repeat=3))) if not sum(n) % 2]
    pts = aa+[x+d for x in aa]
    for x in aa:
        for s, t in product([-1, 1], repeat=2):
            a = np.array([s, t, s*t])
            pts.extend([x+a*p, x+a*(d-p)])
    return np.asarray(pts, dtype=object), d


def squared_distances(h=Q(0), ratio=Q(1)):
    # Keep all images. Some pairs have two images in the second shell.
    pts, d = positions(h, ratio)
    pts = pts % (4*d)
    n = np.lcm.reduce([int(Q(v).denominator) for v in pts.ravel()])
    pts = np.asarray(pts*n, dtype=np.int64)
    d = np.asarray(d*n, dtype=np.int64)
    a, b = np.triu_indices(len(pts), k=1)
    dr = pts[a]-pts[b]
    result = Counter()
    for s in product([-1, 0, 1], repeat=3):
        sq = np.sum((dr+4*d*s)**2, axis=1)
        for i in np.where(sq < 11*n*n)[0]:
            result[(int(a[i] < 8)+int(b[i] < 8), Q(int(sq[i]), int(n*n)))] += 1
    return result


def full(h, ratio, lam, shear=3):
    # Build the uncompressed 240 x 117 real cell, including all endpoint
    # image vectors. Solve directly without using the reflection group.
    pts, d = positions(h, ratio)
    pts = np.asarray(pts, dtype=float)
    L = 4*np.asarray(d, dtype=float)
    return full_cell(pts, np.diag(L), lam, shear)


def full_cell(pts, L, lam, shear=3):
    def image(g):
        return np.einsum('ij,j->i', L, np.asarray(g))
    _, edges = le.cell()
    adj = [[] for _ in pts]
    for i, j, g in edges:
        line = pts[j]+image(g)-pts[i]
        adj[i].append((j, line))
        adj[j].append((i, -line))
    mat, affine = [], []

    def put(legs, weight=1.):
        f = np.zeros_like(pts)
        k = np.zeros(6)
        for i, j, x, dx in legs:
            f[i] -= dx
            f[j] += dx
            k += le.mandel(x, dx)
        mat.append(weight*f[1:].ravel())
        affine.append(weight*k)

    for i, j, g in edges:
        x = pts[j]+image(g)-pts[i]
        put([(i, j, x, x/np.linalg.norm(x))])
    for i, a in enumerate(adj):
        for (j, x), (k, y) in combinations(a, 2):
            dx, dy = le.d_bend(x, y)
            put([(i, j, x, dx), (i, k, y, dy)])
    for j, k, g in edges:
        m = pts[k]+image(g)-pts[j]
        for i, x in adj[j]:
            for l, y in adj[k]:
                if i == k or l == j:
                    continue
                dx, dh, dy = le.d_twist(x, m, y)
                put([(j, i, x, dx), (j, k, m, dh), (k, l, y, dy)], np.sqrt(lam))
    a, b = np.array(mat), np.array(affine)
    assert a.shape == (240, 117)
    x = np.linalg.lstsq(a, b, rcond=1.e-12)[0]
    e = b-np.einsum('ij,jk->ik', a, x)
    return np.sum(e[:, shear]**2)/2, np.linalg.matrix_rank(e, tol=1.e-9)


class TestZigzag(unittest.TestCase):
    def test_exact_identities_and_primitive(self):
        self.assertEqual(zs.verify(), 252)
        self.assertTrue(zs.verify_ratio())
        for h in [0, Q(1, 100), Q(1, 200)]:
            p, q = zs.geometry(h)
            self.assertEqual(zs.norm2(q), 3)
            self.assertEqual(zs.dot(q, p), 1)
            self.assertEqual(zs.norm2(zs.span(p, q)), 19)

    def test_all_images(self):
        self.assertEqual(squared_distances(),
                         {(1, 3): 32, (0, 3): 16, (0, 8): 80, (1, 8): 32})
        k = Q(235, 237)
        wanted = {(1, 3): 32, (0, 3*k*k): 16, (0, 8): 48, (1, 3+3*k*k+2*k): 32}
        for h in [Q(-1, 100), 0, Q(1, 300), Q(1, 100)]:
            data = squared_distances(h, k)
            self.assertEqual({i: n for i, n in data.items() if i[1] < Q(284, 100)**2},
                             wanted)
            q = zs.geometry(h)[1]
            extra = Q(4)+(6+4*k*q[2])**2
            self.assertEqual(data[(0, extra)], 32)

    def test_no_symmetry_reduction(self):
        for h in [Q(0), Q(1, 100)]:
            for k in [Q(1), Q(235, 237)]:
                p, q = zs.geometry(h)
                mat = zs.forms(p, zs.mul(k, q))
                got, rank = full(h, k, 0.)
                self.assertEqual(rank, 2+int(h == 0))
                if h:
                    self.assertLess(got, 1.e-18)
                else:
                    self.assertAlmostEqual(got, float(32*(2+k)**2/(3*k*k-4*k+12)), places=9)
                lam = Q(1, 100000)
                got, rank = full(h, k, float(lam))
                self.assertEqual(rank, 6)
                a, b = zs.minors(mat, lam)
                self.assertAlmostEqual(got, float(16*a/b), places=7)

    def test_squared_scale(self):
        for h in [Q(1, 2000), Q(1, 1000), Q(1, 200)]:
            a, b, m, n = zs.rates(h)
            self.assertTrue(0 < a < .4 < b < 1)
            self.assertTrue(m > 0 and n > 0)
            self.assertLess(abs(a/float(h*h)-64/891), 1.e-4)
            self.assertLess(abs(m-1/22), 2.e-5)
            self.assertLess(abs((m/a+n/b)*float(h*h)-81/128), 1.e-3)


if __name__ == '__main__':
    unittest.main()
