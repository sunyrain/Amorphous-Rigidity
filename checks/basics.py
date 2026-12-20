"""Exact finite checks of conventions in DEFINITIONS.md. No external packages.

These are tests of logical implications and linear algebra, not infinite materials.
Run with: python3 checks/basics.py
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations
import unittest


def rank(rows):
    """Row elimination over Q. No tolerance, valid for the small rational fixtures."""
    basis = {}
    for row in rows:
        v = list(map(F, row))
        for j in sorted(basis):
            a = v[j]
            v = [x - a*y for x, y in zip(v, basis[j])]
        for j, a in enumerate(v):
            if a:
                basis[j] = [x/a for x in v]
                break
    return len(basis)


def length_rows(points, bonds):
    # Gradient of half the squared length. Only used for RANK.
    for i, j in bonds:
        v = [0]*(3*len(points))
        for d in range(3):
            v[3*i+d] = points[i][d] - points[j][d]
            v[3*j+d] = -v[3*i+d]
        yield v


def residual_norm(columns, g, weights):
    """Minimum of (Ru+g)^t K (Ru+g) via exact weighted projection."""
    def dot(x, y):
        return sum(F(w)*a*b for w, a, b in zip(weights, x, y))
    def remove(v, q):
        m = dot(v, q)/dot(q, q)
        return [a-m*b for a, b in zip(v, q)]

    if any(w <= 0 for w in weights) or len(g) != len(weights):
        raise ValueError("invalid weights")
    orthogonal = []
    out = list(g)
    for column in columns:
        if len(column) != len(g):
            raise ValueError("invalid column length")
        v = list(map(F, column))
        for q in orthogonal:
            v = remove(v, q)
        if dot(v, v):
            orthogonal.append(v)
            out = remove(out, v)
    return dot(out, out)


def tuples_on_line(points, order):
    """Translation-averaged ordered displacement data of one finite cluster."""
    return Counter(tuple(v-p[0] for v in p[1:]) for p in permutations(points, order))


def anchored_shear(n):
    """SC nearest-neighbor cube, unit spacing and springs, clamp on two layers.

    The optional braces along the xy diagonals are omitted. An x-only
    displacement linear in y extends none of these axis-aligned springs.
    """
    sites = [(i,j,k) for i in range(n) for j in range(n) for k in range(n)]
    lookup = {p:i for i,p in enumerate(sites)}
    interior = {p: i for i,p in enumerate(p for p in sites if min(p)>=2 and max(p)<n-2)}
    cols = [[] for _ in range(3*len(interior))]
    g = []
    for p in sites:
        for d in range(3):
            q = tuple(v+int(d==i) for i,v in enumerate(p))
            if q not in lookup:
                continue
            g.append((q[1]-p[1]) if d==0 else 0)
            for column in cols:
                column.append(0)
            for x, sign in [(p,-1),(q,1)]:
                if x in interior:
                    cols[3*interior[x]+d][-1] = sign
    return cols, g


class Checks(unittest.TestCase):
    def test_finite_pair_matching_is_not_triple_matching(self):
        # Bloom's 1977 six-point example. This finite test has no mixing claim.
        x = (0,1,4,10,12,17)
        y = (0,1,8,11,13,17)
        self.assertEqual(tuples_on_line(x,2), tuples_on_line(y,2))
        self.assertNotEqual(tuples_on_line(x,3), tuples_on_line(y,3))

    def test_one_angle_removes_a_hinge(self):
        # Orthogonal unit arms. The last row is the actual cosine derivative.
        points = [(0,0,0),(1,0,0),(0,1,0)]
        rows = list(length_rows(points, [(0,1),(0,2)]))
        self.assertEqual(9-6-rank(rows), 1)
        rows.append([-1,-1,0, 0,1,0, 1,0,0])
        self.assertEqual(9-6-rank(rows), 0)
        rows.extend(length_rows(points, [(1,2)]))
        self.assertEqual(len(rows)-rank(rows), 1)
        self.assertEqual(9-6-rank(rows), 0)

    def test_rigid_tetrahedron(self):
        p = [(0,0,0),(1,0,0),(0,1,0),(0,0,1)]
        rows = list(length_rows(p, combinations(range(4),2)))
        self.assertEqual((12-6-rank(rows),len(rows)-rank(rows)),(0,0))

    def test_shear_and_internal_rank(self):
        cols, g = anchored_shear(5)
        self.assertEqual(len(g), 3*4*5*5)
        self.assertEqual(rank(cols),3)
        self.assertEqual(residual_norm(cols,g,[1]*len(g)),0)

    def test_equal_rank_different_relaxation(self):
        # One horizontal slider. Fold the 45-degree projection into the weights.
        for eta in [F(1,100),F(1,10),F(1,2),F(1)]:
            w = [1,1,eta]
            column = [-1,-1,1]
            g1, g2 = [1,1,0], [1,-1,0]
            self.assertEqual(residual_norm([],g1,w),2)
            self.assertEqual(residual_norm([],g2,w),2)
            d1 = residual_norm([column],g1,w)
            d2 = residual_norm([column],g2,w)
            self.assertEqual(d1, 2*eta/(2+eta))
            self.assertEqual(d2, 2)
            self.assertEqual(d2/d1, (2+eta)/eta)
            self.assertEqual(residual_norm([column,column],g1,w), d1)
            self.assertEqual(residual_norm([column],column,w),0)


if __name__ == '__main__':
    unittest.main(verbosity=2)
