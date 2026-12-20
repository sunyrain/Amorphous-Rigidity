"""Finite algebra for P1–P6. No extrapolation to infinite clusters.

The six-vertex example is the one in checks/chemical_pinned.py. Ranks here
are computed independently by splitting off the block of the first vertex.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import product
import unittest


N = 6
V = (1 << N) - 1
H = (1 << 4) | (1 << 5)
VARIABLE = ((0, 1), (1, 2), (2, 3), (3, 0), (0, 2))
FIXED = {(1, 3): 4, (0, 4): 4, (1, 4): 3, (2, 5): 4, (3, 5): 3}
CONFIGS = list(product((-1, 0, 1), repeat=len(VARIABLE)))


def submasks(a):
    s = a
    while True:
        yield s
        if not s:
            return
        s = (s - 1) & a


def points(a):
    while a:
        b = a & -a
        yield b
        a ^= b


CARD = [bin(a).count('1') for a in range(V + 1)]


class Geometry:
    def __init__(self, y):
        edges = FIXED.copy()
        edges.update((pair, 3 + mark) for pair, mark in zip(VARIABLE, y))
        # Omit induced loops. Duplicate edge types would be separate terms.
        self.w = [sum(c for (u, v), c in edges.items()
                      if a & (1 << u) and a & (1 << v))
                  for a in range(V + 1)]
        self.r = [0] * (V + 1)
        for a in range(1, V + 1):
            first = a & -a
            self.r[a] = min(self.block_value(a, first | t)
                            for t in submasks(a ^ first))
        self.b = [6 * (CARD[a] - 1) - self.r[a] for a in range(V + 1)]
        # An added tree carrying six copies per edge forces the test set
        # into one part of an optimal partition on the original vertex set.
        self.h = [self.forced_rank(a) - self.r[V]
                  for a in range(V + 1)]

    def block_value(self, a, s):
        t = a ^ s
        return 6 * (CARD[s] - 1) + self.cross(s, t) + self.r[t]

    def cross(self, a, b):
        assert not a & b
        return self.w[a | b] - self.w[a] - self.w[b]

    def forced_rank(self, a):
        if not a:
            return self.r[V]
        return min(self.block_value(V, a | t) for t in submasks(V ^ a))

    def root(self):
        return sum(b for b in points(V) if self.h[H | b] == self.h[H])

    def blocks(self):
        unseen = V
        while unseen:
            v = unseen & -unseen
            block = sum(b for b in points(V) if not self.h[v | b])
            assert (block & unseen) == block
            unseen ^= block
            yield block


@lru_cache(None)
def graph(y):
    return Geometry(y)


def change(y, i):
    return y[:i] + (y[i] + 1,) + y[i + 1:]


def decode(a):
    # High bit D overrides low bit B in §9.2.
    return tuple(1 if a & (2 << (2*i)) else ((a >> (2*i)) & 1) - 1
                 for i in range(len(VARIABLE)))


class PinnedReview(unittest.TestCase):
    def test_locking_cost_and_strict_descent(self):
        reduced = 0
        for y in CONFIGS:
            g = graph(y)
            for a in range(1, V + 1):
                self.assertEqual(g.h[a], min(g.b[a | t] for t in submasks(V ^ a)))
            for i, val in enumerate(y):
                if val == 1:
                    continue
                g2 = graph(change(y, i))
                for a in range(1, V + 1):
                    self.assertLessEqual(g2.h[a], g.h[a])
                    self.assertGreaterEqual(g2.h[a], g.h[a] - 1)
                    if CARD[a] == 2 and g.h[a] and not g2.h[a]:
                        for t in submasks(V ^ a):
                            self.assertEqual(g2.h[a | t], g.h[a | t] - 1)
                            reduced += 1
        self.assertGreater(reduced, 0)

    def test_remaining_blocks_and_collar(self):
        selected = 0
        detected = 0
        for y in CONFIGS:
            g = graph(y)
            root = g.root()
            blocks = list(g.blocks())
            self.assertEqual(sum(blocks), V)
            self.assertEqual(sum(g.r[b] for b in blocks)
                             + g.w[V] - sum(g.w[b] for b in blocks), g.r[V])
            anchor = next(b for b in blocks if b & (1 << 4))
            others = [b for b in blocks if b & root and not b & H]
            for take in product((False, True), repeat=len(others)):
                batch = [b for b, t in zip(others, take) if t]
                if not batch:
                    continue
                a = sum(batch)
                m = g.w[a] - sum(g.w[b] for b in batch) + g.cross(a, anchor)
                q = g.cross(a, root ^ (a | anchor))
                self.assertLess(m, 6 * len(batch))
                self.assertLessEqual(6 * len(batch), m + q)
                selected += 1
            for i, val in enumerate(y):
                if val == 1:
                    continue
                g2 = graph(change(y, i))
                for x in points(root & ~H):
                    for z in points(H):
                        if g.h[x | z] and not g2.h[x | z]:
                            self.assertEqual(g2.h[H], g.h[H] - 1)
                            detected += 1
        self.assertGreater(selected, 0)
        self.assertGreater(detected, 0)

    def test_two_probability_representations(self):
        for eps in (Fraction(1, 10), Fraction(2, 3), Fraction(7, 8)):
            for t in (-eps, -eps / 3, 0, eps / 2, eps):
                plus = (eps + t) / 2
                minus = (eps - t) / 2
                p = 1 - minus
                q = plus / p
                self.assertEqual((1 - p, p*(1 - q), p*q),
                                 (minus, 1 - eps, plus))
                b = (1 - eps) / (1 - plus)
                self.assertEqual(((1 - b)*(1 - plus), b*(1 - plus), plus),
                                 (minus, 1 - eps, plus))

    def test_two_parameter_monotone_price(self):
        universe = (1 << (2*len(VARIABLE))) - 1
        free = []
        wired = []
        for a in range(universe + 1):
            g = graph(decode(a))
            free.append(g.r[V])
            wired.append(g.r[V] + g.h[H] - 6 * (CARD[H] - 1))
        compared = 0
        for high in range(universe + 1):
            for low in submasks(high):
                # For bit i already one in high, the new high is unchanged.
                for i in points(universe ^ low):
                    delta = free[low | i] - free[low]
                    delta -= wired[high | i] - wired[high]
                    self.assertTrue(0 <= delta <= 2)
                    compared += 1
        self.assertEqual(compared, 2 * 10 * 3**9)


if __name__ == '__main__':
    unittest.main()
