"""Finite regression for CHEMICAL_DIAMETER.md. Standard library only.

We enumerate the 6-forest partition minimum. These tests check deterministic
rank identities and discrete counting steps, not infinite-volume assertions.
"""
from functools import lru_cache
from itertools import combinations, product
from fractions import Fraction
from math import ceil
import unittest

V = 15
ROOT = 16
EDGES = tuple(combinations((1, 2, 4, 8), 2))
END = (1, 2, 4, 8)


def bits(m):
    return bin(m).count('1')


def submasks(m):
    n = m
    while n:
        yield n
        n = (n-1) & m
    yield 0


@lru_cache(maxsize=None)
def partitions(m):
    if not m:
        return ((),)
    v = m & -m
    out = []
    for p in partitions(m ^ v):
        out.append((v,) + p)
        for i in range(len(p)):
            out.append(p[:i] + (p[i] | v,) + p[i+1:])
    return tuple(out)


def cut_rows(m, pin):
    """Rank = min(constant + dot(coeff, w)) over partitions.

    For pin=True external endpoints are merged before taking the partition.
    """
    for p in partitions(m | (ROOT if pin else 0)):
        label = {v: i for i, block in enumerate(p)
                 for v in END + (ROOT,) if v & block}
        crossing = []
        for i, (u, v) in enumerate(EDGES + tuple((u, ROOT) for u in END)):
            a, b = (w if w & m else ROOT for w in (u, v))
            if (pin or ROOT not in (a, b)) and label[a] != label[b]:
                crossing.append(i)
        yield 6 * (bits(m | (ROOT if pin else 0)) - len(p)), tuple(crossing)


FORMS = {(m, pin): tuple(cut_rows(m, pin))
         for m in range(16) for pin in (False, True)}


class Sample:
    def __init__(self, w):
        self.w = w
        self.rf, self.rw, self.T, self.D = [], [], [], []
        self.P, self.Phi = [], []
        self.internal, self.k = [], []
        for m in range(16):
            rf, rw = (min(a + sum(w[j] for j in c) for a, c in FORMS[m, pin])
                      for pin in (False, True))
            k = self.between(m, (V ^ m) | ROOT)
            internal = sum(w[i] for i, (u, v) in enumerate(EDGES)
                           if u & m and v & m)
            self.internal.append(internal)
            self.k.append(k)
            self.rf.append(rf)
            self.rw.append(rw)
            self.P.append(internal-rf)
            self.Phi.append(6*bits(m)-rw)
            self.T.append(k-rw+rf)
            self.D.append(rw-rf)

    def between(self, a, b):
        return sum(self.w[i] for i, (u, v) in enumerate(EDGES + tuple((u, ROOT) for u in END))
                   if (u & a and v & b) or (u & b and v & a))

    def saturated(self, m):
        return self.rf[m] == 6 * (bits(m)-1)

    def rooted(self, m):
        # Saturation of m with the original root. Do not wire V \ m.
        if not m:
            return True
        w = tuple(x if (u & m and v & m) else 0
                  for x, (u, v) in zip(self.w, EDGES)) + self.w[6:]
        return min(a + sum(w[j] for j in c) for a, c in FORMS[m, True]) == 6*bits(m)


class DiameterTests(unittest.TestCase):
    def test_free_root_motion_and_holes(self):
        counts = [0, 0, 0, 0]
        for weights in product((0, 3, 4), repeat=6):
            for exterior in ((0, 0, 0, 0), (3, 2, 1, 4), (4, 4, 4, 4)):
                g = Sample(weights + exterior)
                for b in range(1, 16):
                    self.assertGreaterEqual(g.D[b], 0)
                    self.assertGreaterEqual(g.T[b], 0)
                    self.assertEqual(g.T[b], g.internal[b] + g.k[b] -
                                     6*bits(b) - g.P[b] + g.Phi[b])
                    free, wired = g.saturated(b), g.rooted(b)
                    for s in submasks(b):
                        if not s:
                            continue
                        c = g.between(s, b ^ s)
                        if g.T[b] == 0:
                            self.assertLessEqual(g.T[s], c)
                            counts[0] += 1
                        if not free and not wired:
                            continue
                        for hole in submasks(V ^ b):
                            if g.between(hole, (V ^ (s | hole)) | ROOT):
                                continue
                            if hole:
                                counts[1] += 1
                            y = s | hole
                            if free:
                                self.assertLessEqual(g.D[y], c if s != b else 6)
                                counts[2] += 1
                            if wired:
                                self.assertLessEqual(g.D[y], c + g.between(s, ROOT))
                                counts[3] += 1
        self.assertTrue(min(counts) > 100)

    def test_capacity_changes_and_small_support_envelopes(self):
        def envelope(vals):
            return [max(sum(vals[b] for b in p) for p in partitions(m)
                        if all(bits(b) <= 2 for b in p))
                    for m in range(16)]
        for w in product((2, 4), repeat=6):
            base = w + (1, 2, 3, 4)
            g = Sample(base)
            p1, f1 = map(envelope, (g.P, g.Phi))
            for i, (u, v) in enumerate(EDGES + tuple((a, ROOT) for a in END)):
                altered = list(base)
                altered[i] += 1
                h = Sample(tuple(altered))
                p2, f2 = map(envelope, (h.P, h.Phi))
                for m in range(16):
                    self.assertIn(h.T[m]-g.T[m], (0, 1))
                    self.assertIn(h.D[m]-g.D[m],
                                  (-1, 0) if u & m and v & m else (0, 1))
                    self.assertIn(p2[m]-p1[m], (0, 1))
                    self.assertIn(f2[m]-f1[m], (0, -1, -2))
                    self.assertLessEqual(p1[m], g.P[m])
                    self.assertLessEqual(f1[m], g.Phi[m])

    def test_center_shell_covers_diagonals(self):
        for h in (1, 3, 9, 12, 37):
            for other in product((-1, 0, 1), repeat=3):
                if not any(other):
                    continue
                center = (0, 0, 0)
                for j in range(3):
                    if not other[j]:
                        continue
                    center = center[:j] + (other[j],) + center[j+1:]
                    for endpoint in ((0, 0, 0), other):
                        d = h*max(abs(a-b) for a, b in zip(endpoint, center))
                        self.assertLessEqual(d + ceil(h/2), 2*h)

    def test_second_moment_of_bias_change(self):
        for epsilon in (Fraction(1, 10), Fraction(1, 100)):
            t = epsilon/6
            for mu in (-epsilon/2, 0, epsilon/2):
                p = ((epsilon+mu)/2, 1-epsilon, (epsilon-mu)/2)
                q = (p[0]+t/2, p[1], p[2]-t/2)
                for r, s in ((p, q), (q, p)):
                    second = sum(y*y/x for x, y in zip(r, s))
                    self.assertLessEqual(second, 1 + 4*t*t/epsilon)
                    self.assertEqual(second, 1 + sum((x-y)**2/x for x, y in zip(r, s)))


if __name__ == "__main__":
    unittest.main()
