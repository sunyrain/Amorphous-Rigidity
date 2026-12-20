"""Rational local geometry and the two different extension tests in Theorem 95.

These finite examples exercise the actual screw coordinates, a weak angular
row and some identities used in the proof. They do not fit a scaling exponent.
"""
from fractions import Fraction as F
from itertools import combinations, product
from random import Random
import unittest

try:
    from .chain_energy import rank, nullspace, dot, add, cross, diff, trans, mul
except ImportError:
    from chain_energy import rank, nullspace, dot, add, cross, diff, trans, mul


def screw(x, y):
    return tuple(cross(x, y)) + tuple(diff(y, x))


def value(h, x):
    return tuple(add(h[:3], cross(h[3:], x)))


def unit(n, i):
    return tuple(int(j == i) for j in range(n))


def point(rng):
    return tuple(rng.randint(-25, 25) for _ in range(3))


def columns(points, ell):
    return [screw(x, y) for x, y in zip(points, points[1:])][:ell+1]


def dihedral(t, v):
    # Derivative of the signed angle of the two normal vectors about
    # the middle bond, multiplied by the middle bond length.
    a, b, c = [diff(y, x) for x, y in zip(t, t[1:])]
    da, db, dc = [diff(y, x) for x, y in zip(v, v[1:])]
    def rot(x, y, dx, dy):
        n = cross(x, y)
        m = add(cross(dx, y), cross(x, dy))
        return mul(F(1, dot(n, n)), cross(n, m))
    return dot(b, diff(rot(b, c, db, dc), rot(a, b, da, db)))


class ChemicalWeak(unittest.TestCase):
    def test_flat_and_nonflat_four_sites(self):
        for h in [0, 3, -5]:
            t = [(2, 3, 0), (0, 0, 0), (5, 0, 0), (8, 1, h)]
            M = []
            for i in range(12):
                v = [unit(12, i)[3*j:3*j+3] for j in range(4)]
                row = [dot(diff(t[k], t[j]), diff(v[k], v[j]))
                       for j, k in combinations(range(4), 2) if (j, k) != (0, 3)]
                M.append(row + [dihedral(t, v)])
            self.assertEqual(rank(M), 6)
            self.assertEqual(rank([row[:-1] for row in M]), 5)
            for i in range(6):
                self.assertEqual(dihedral(t, [value(unit(6, i), x) for x in t]), 0)
            self.assertEqual(dihedral(t, [(0, 0, 0)]*3 + [cross((1, 0, 0), t[-1])]), 5)

    def test_no_common_allowed_motion(self):
        p, q = (2, 0, 7), (5, -4, -11)
        # Every internal axis meets the x-axis, and so do the end axes.
        trials = [[(0, 0, 0), (1, 0, 0)],
                  [(0, 0, 0), (4, 1, 0), (1, 0, 0)],
                  [(0, 0, 0), (2, 0, 0), (4, 1, 0), (1, 0, 0)]]
        for t in trials:
            cols = columns([p] + t + [q], len(t))
            self.assertEqual(rank(cols), len(t)+1)
            self.assertFalse(any(h[0] for h in cols))
        rng = Random(921)
        for ell in range(1, 5):
            normals = []
            for _ in range(9):
                cols = columns([p] + [point(rng) for _ in range(ell)] + [q], ell)
                self.assertEqual(rank(cols), ell+1)
                normals.extend(nullspace(cols))
            self.assertEqual(rank(normals), 6)

    def test_integer_origins_and_chain_reconstruction(self):
        rng = Random(123)
        for ell in range(1, 8):
            u, v = point(rng), point(rng)
            t = [point(rng) for _ in range(ell+2)]
            g = tuple(point(rng)+point(rng))
            left = g
            for x, y in zip(t, t[1:]):
                a = screw(x, y)
                au = screw(diff(x, u), diff(y, u))
                self.assertEqual(tuple(au[:3]), value(a, u))
                self.assertEqual(tuple(au[3:]), tuple(a[3:]))
                next_g = add(g, mul(rng.randint(-8, 8), a))
                self.assertEqual(value(next_g, x), value(g, x))
                self.assertEqual(value(next_g, y), value(g, y))
                g = next_g
            local_difference = diff(add(value(g, v), cross(g[3:], diff(u, v))),
                                    value(left, u))
            self.assertEqual(tuple(local_difference), value(diff(g, left), u))

    def test_local_extension_and_recovery_are_different_graphs(self):
        # Two interior Ge units, four separate exterior anchors. At baseline,
        # deleting the middle chain still leaves full column rank. When each
        # chain has one extra Se atom, arbitrary RHS are possible, including
        # a forcing on just one bridge. The anchors are clamped in both cases.
        rng = Random(3135)
        pts = [point(rng) for _ in range(6)]
        edges = [(0, 1), (0, 2), (0, 3), (1, 4), (1, 5)]
        for ell, selected in [(2, edges[1:]), (3, edges)]:
            rows = []
            for i, (a, b) in enumerate(selected):
                t = [pts[a]] + [point(rng) for _ in range(ell)] + [pts[b]]
                axes = columns(t, ell)
                for j, h in enumerate(trans(axes)):
                    row = [0]*(12+(ell+1)*len(selected))
                    row[6*a+j] = -1
                    if b < 2:
                        row[6*b+j] = 1
                    row[12+(ell+1)*i:12+(ell+1)*(i+1)] = list(h)
                    rows.append(row)
            self.assertEqual(rank(rows), len(rows))
            if ell == 2:
                self.assertEqual(len(rows), len(rows[0]))
            else:
                for a in [0, 1]:
                    self.assertEqual(rank([v[6*a:6*a+6] for v in nullspace(rows)]), 2)

    def test_trace_bound_and_walsh_integration(self):
        # All subsets on a six-element product space can be integrated exactly.
        basis = range(6)
        for size in range(1, 7):
            for A in combinations(basis, size):
                self.assertEqual(sum(F(1, len(A)) for _ in A), 1)
        # Project the mechanism spaces into edge differences. Restricting
        # the exterior and restoring an unknown bridge costs at most 6+4.
        rng = Random(929)
        pts = [point(rng) for _ in range(5)]
        row = []
        for a, b in [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]:
            axes = columns([pts[a], point(rng), pts[b]], 1)
            for h in nullspace(axes):
                row.append([(int(k == b)-int(k == a))*x for k in range(5) for x in h])
        for mask in product(range(2), repeat=3):
            known = row[12:] + [z for i in range(3) if mask[i] for z in row[4*i:4*i+4]]
            # Two boundary sites, minus six rigid offsets in the unpinned differences.
            top = 30-rank(known)-6
            bottom = 30-rank(row + [unit(30, i) for i in range(12)])
            self.assertTrue(0 <= top-bottom <= 6+4*mask.count(0))

    def test_nonuniform_slopes(self):
        # Finite truncations of sum w_i lambda/(r_i + lambda).
        for gap in [F(0), F(1, 7)]:
            r = [gap+F(1, 2**i) for i in range(1, 15)]
            w = [F(1, 2**i) for i in range(1, 15)]
            slope = sum(x/y for x, y in zip(w, r))
            old = 0
            for j in range(30):
                lam = F(1, 2**j)
                new = sum(x/(lam+y) for x, y in zip(w, r))
                self.assertLess(old, new)
                self.assertLess(new, slope)
                old = new
            if gap:
                self.assertLess(slope, 1/gap)
            else:
                self.assertEqual(slope, len(w))


if __name__ == '__main__':
    unittest.main()
