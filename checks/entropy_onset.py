"""Finite algebra checks for ER4-ER6.

These tests do not simulate or approximate an infinite transition.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from math import prod
import unittest


def signed_images(points):
    for p in permutations(range(3)):
        for s in product((-1, 1), repeat=3):
            yield [tuple(sign*x[i] for sign, i in zip(s, p)) for x in points]


def images(last, n):
    # Unordered edges. Normalize translations without losing the edge labels.
    xs = [2*i for i in range(n-1)]+[2*(n-2)+last]
    for pts in signed_images([(j, x, 0) for x in xs for j in (0, 1)]):
        origin = min(pts)
        norm = [tuple(a-b for a, b in zip(v, origin)) for v in pts]
        edges = [frozenset(e) for e in zip(norm[::2], norm[1::2])]
        yield frozenset(edges), tuple(edges)


def triangle(t, center):
    left = center-F(1, 4)
    right = center+F(1, 4)
    return max(0, min((t-left)/(center-left), (right-t)/(right-center)))


def partitions(xs):
    """All set partitions with a unique ordered encoding."""
    if not xs:
        yield ()
        return
    for p in partitions(xs[:-1]):
        yield p+((xs[-1],),)
        for i, block in enumerate(p):
            yield p[:i]+(block+(xs[-1],),)+p[i+1:]


def six_rank(vs, edges):
    best = 6*(len(vs)-1)
    for p in partitions(vs):
        group = {x: i for i, block in enumerate(p) for x in block}
        cross = sum(k for a, b, k in edges if group[a] != group[b])
        best = min(best, 6*(len(vs)-len(p))+cross)
    return best


class Onset(unittest.TestCase):
    def test_equal_gap_dominance(self):
        a, b, eta = F(1, 10), F(999, 1000), F(1, 3000)
        self.assertLessEqual(eta, min(a/(2-a), (1-b)/(1+b)))
        self.assertEqual((F(121, 256)-a)/(1-a), F(53, 128))
        for u in [F(i, 512) for i in range(513)]:
            lo = u*(1-eta)/(u*(1-eta)+(1-u)*(1+eta))
            hi = u*(1+eta)/(u*(1+eta)+(1-u)*(1-eta))
            self.assertGreaterEqual(lo, (u-a)/(1-a))
            self.assertLessEqual(hi, u/b)

    def test_forest_orbits_keep_labels(self):
        lookup = {}
        for n in (3, 4, 7):
            for last in range(3, 3+35):
                rotated = list(images(last, n))
                self.assertEqual(len(rotated), 48)
                for shape, ordered in rotated:
                    entry = (n, last, ordered)
                    self.assertEqual(lookup.setdefault(shape, entry), entry)

    def test_ring_snapshot_identity(self):
        # Two overlapping triangular amplitudes. Their derivatives define the
        # first edge of the signed density. Integrate for each binary word.
        width = F(1, 32)
        terms = ((F(3, 8), F(2, 17)), (F(5, 8), F(-3, 13)))
        for u in [F(i, 32) for i in range(33)]:
            total = defaultdict(F)
            g = sum(a*triangle(u, z) for z, a in terms)
            for z, a in terms:
                lo, hi = z-F(1, 4), z+F(1, 4)
                # Integrals over U<=u of A, B and the normalized guard.
                first = a*(max(0, min(u, z)-lo)/(z-lo)
                           -max(0, min(u, hi)-z)/(hi-z))
                next_ = (max(0, min(u, lo)-(lo-width))
                         -max(0, min(u, hi+width)-hi))/width
                guard = max(0, u-hi-width)/(1-hi-width)
                for w in product((0, 1), repeat=6):
                    vals = [first, next_, next_, next_]
                    val = prod((2*x-1)*v for x, v in zip(w, vals))
                    total[w] += val*prod(guard if y else 1-guard for y in w[4:])
            for w, v in total.items():
                self.assertEqual(v, g*prod(2*x-1 for x in w[:4])*(not any(w[4:])))

    def test_nonlocal_maximality(self):
        for n in (5, 6, 7, 8):
            far = n//2
            vs = tuple(range(n))
            for m in (5, 6):
                edges = [(i, (i+1) % n, (1 if i == 0 else 5 if i == n-1
                                         else m if i == far else 6)) for i in vs]
                base = six_rank(vs, edges)
                self.assertEqual(base, 6*(n-1)-(m == 5))
                for j in vs[1:]:
                    self.assertEqual(six_rank(vs, edges+[(0, j, 1)])-base, int(m == 5))


if __name__ == '__main__':
    unittest.main()
