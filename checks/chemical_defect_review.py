"""Exact, finite checks for CHEMICAL_DEFECT_REVIEW.md.

A pinned two-triangle graph is tested with six forests and ten slots.
A second example with three forests permits all signed variations on
seven slots. These check rank identities, not the geometry or statistics
of the 653-line model.
"""
from functools import lru_cache
from itertools import product
from math import factorial
from fractions import Fraction
import unittest


COUNT = tuple(bin(i).count("1") for i in range(128))
K = 3
G = 6
BASE = {(0, 1): 2, (0, 2): 2, (1, 2): 1,
        (3, 4): 2, (3, 5): 2, (4, 5): 1, (2, 5): 1,
        **{(i, G): r for i, r in enumerate((2, 3, 2, 2, 3, 2))}}
MARK = ((0, 1), (0, 2), (3, 4), (3, 5), (3, G), (4, G), (5, G))
ALL = tuple(product((-1, 0, 1), repeat=len(MARK)))
VAR = tuple(range(len(MARK)))
NORM = (0,) * len(MARK)


def subsets(mask):
    s = mask
    while s:
        yield s
        s = (s - 1) & mask
    yield 0


def support(u, v):
    return (1 << u) | (1 << v)


def reduce_input(y, i, t=0):
    return y[:i] + (t,) + y[i + 1:]


class Graph:
    """Partition-rank dynamic program on an induced-vertex bit mask."""

    def __init__(self, n, weights, k=K):
        self.k = k
        self.n = n
        self.root = 1 << n
        self.body = self.root - 1
        self.full = self.root | self.body
        self.weights = weights
        self.inside = inside = [0] * (self.full+1)
        self.rank = rank = [0] * (self.full+1)
        for (u, v), w in weights.items():
            inside[support(u, v)] += w
        # Boolean zeta transform of edge weights.
        for i in range(n+1):
            z = 1 << i
            for a in range(z, self.full+1):
                if a & z:
                    inside[a] += inside[a ^ z]
        for a in range(1, self.full+1):
            r = self.k * (COUNT[a]-1)
            # Any nontrivial partition can be split by joining its parts
            # into two groups, with the least vertex in the other group.
            for b in subsets(a ^ (a & -a)):
                if b:
                    c = a ^ b
                    r = min(r, rank[b]+rank[c]+inside[a]-inside[b]-inside[c])
            rank[a] = r
        self.pinned = self.k*n - rank[self.full]
        self.free = inside[self.body] - rank[self.body]

    def induced_total(self, s):
        return self.inside[self.full] - self.inside[self.full ^ s]

    def lam(self, s):
        return self.k*COUNT[s] - self.induced_total(s)

    def extremal(self):
        opt = max(self.lam(s) for s in subsets(self.body))
        h = 0
        for s in subsets(self.body):
            if self.lam(s) == opt:
                h |= s
        return h

    def saturated(self, s):
        return bool(s) and self.rank[s] == self.k * (COUNT[s]-1)

    def classes(self):
        uncovered = self.body
        blocks = []
        while uncovered:
            v = uncovered & -uncovered
            b = 0
            for s in subsets(uncovered):
                if s & v and self.saturated(s):
                    b |= s
            blocks.append(b)
            uncovered ^= b
        return blocks

    def quotient(self, blocks):
        w = {}
        images = {self.n: len(blocks)}
        for j, b in enumerate(blocks):
            for i in range(self.n):
                if (1 << i) & b:
                    images[i] = j
        for (u, v), cap in self.weights.items():
            if u not in images or v not in images or images[u] == images[v]:
                continue
            p = tuple(sorted((images[u], images[v])))
            w[p] = w.get(p, 0)+cap
        return Graph(len(blocks), w, self.k)


def original(y):
    weights = dict(BASE)
    for e, x in zip(MARK, y):
        weights[e] += x
    return Graph(G, weights)


@lru_cache(None)
def numbers(y):
    g = original(y)
    return g.free, g.pinned


@lru_cache(None)
def attribution(y):
    pairs = []
    for i, x in enumerate(y):
        if x == 0:
            pairs.append((0, 0))
            continue
        v = tuple(a if (j <= i or a != x) else 0 for j, a in enumerate(y))
        d = int(x < 0)
        loss = numbers(v)[d] - numbers(reduce_input(v, i))[d]
        pairs.append((0, loss) if d else (loss, 0))
    return tuple(pairs)


def signed_subsets(y):
    options = [(0, z) if z else (0,) for z in y]
    return product(*options)


def difference(y):
    r = l = 0
    for z in signed_subsets(y):
        sign = (-1)**(z.count(0) - y.count(0))
        a, b = numbers(z)
        r += sign*a
        l += sign*b
    return r, l


class FiniteDefect(unittest.TestCase):

    def test_example_nonvacuous(self):
        self.assertEqual(numbers(NORM), (0, 0))
        g = original(NORM)
        self.assertEqual(g.classes(), [1 << i for i in range(G)])
        self.assertEqual(g.extremal(), 0)
        self.assertTrue(all(g.induced_total(1 << i) == 2*K for i in range(G)))
        self.assertEqual(numbers((1, 1, -1, -1, -1, -1, -1)), (1, 1))
        self.assertGreater(original((0, 0, -1, -1, -1, -1, 0)).extremal(), 0)

    def test_full_elimination_and_partial_restriction(self):
        for y in ALL:
            self.check_quotient(original(y))

    def check_quotient(self, g):
        blocks = g.classes()
        q = g.quotient(blocks)
        h = q.extremal()
        self.assertTrue(all(g.saturated(b) for b in blocks))
        self.assertEqual(g.free, sum(g.inside[b]-g.rank[b] for b in blocks))
        self.assertEqual(g.pinned, q.lam(h))
        self.assertEqual(g.pinned, q.pinned)
        self.assertEqual(q.free, 0)
        for s in subsets(q.body):
            if COUNT[s] >= 2:
                self.assertLess(q.inside[s], g.k*(COUNT[s]-1))
            if not (s & ~h):
                # Pinned independence on every subset, (V3.7).
                self.assertLessEqual(q.induced_total(h) - q.induced_total(h ^ s),
                                     g.k*COUNT[s])
            elif not (s & h):
                # Strict slack in every surviving pinned column set.
                self.assertLess(q.lam(s | h)-q.lam(h), 0)
        for t in subsets(g.body):
            # Stronger than the near-saturation hypothesis in (V3.21).
            retained = sum(1 << i for i, b in enumerate(blocks)
                           if (t & b) and not ((1 << i) & h))
            self.assertLessEqual(g.k*COUNT[retained]-q.rank[retained],
                                 g.k*COUNT[t]-g.rank[t])

            self.assertLessEqual(g.k*COUNT[retained]-q.rank[retained | q.root],
                                 g.k*COUNT[t]-g.rank[t | g.root])

    def test_six_forests(self):
        base = {(0, 1): 4, (0, 2): 4, (1, 2): 3,
                (3, 4): 4, (3, 5): 4, (4, 5): 3, (2, 5): 1,
                **{(i, G): r for i, r in enumerate((4, 5, 4, 4, 5, 4))}}
        # Each pair to the ground represents two edges to distinct pins.
        edges = ((0, 1), (0, 2), (3, 4), (3, 5),
                 (3, G), (3, G), (4, G), (4, G), (5, G), (5, G))
        for mask in range(1 << len(edges)):
            w = base.copy()
            for i, e in enumerate(edges):
                if mask & (1 << i):
                    w[e] += 1 if i < 2 else -1
            g = Graph(G, w, k=6)
            self.assertEqual(g.free, int(mask & 3 == 3))
            self.assertEqual(g.pinned, int(mask >> 2 == 255))
            self.check_quotient(g)

    def test_local_monotone_marginals(self):
        for y in ALL:
            a = attribution(y)
            self.assertEqual(tuple(map(sum, zip(*a))), numbers(y))
            self.assertTrue(all((r == 0 or (r == 1 and t == 1)) and
                                (l == 0 or (l == 1 and t == -1))
                                for (r, l), t in zip(a, y)))
            for i in VAR:
                if y[i] == 1:
                    continue
                b = attribution(reduce_input(y, i, y[i]+1))
                dr = [d[0]-c[0] for c, d in zip(a, b)]
                dl = [c[1]-d[1] for c, d in zip(a, b)]
                for seq in (dr, dl):
                    self.assertGreaterEqual(min(seq), 0)
                    self.assertLessEqual(sum(seq), 1)

    def test_mobius_support_and_exact_mean(self):
        p = {-1: Fraction(1, 7), 0: Fraction(23, 35), 1: Fraction(1, 5)}
        raw = [Fraction(), Fraction()]
        series = [Fraction(), Fraction()]
        diffs = {}
        for y in ALL:
            d = diffs[y] = difference(y)
            prob = mon = Fraction(1)
            for s in y:
                prob *= p[s]
                if s != 0:
                    mon *= p[s]
            for i in range(2):
                raw[i] += prob*numbers(y)[i]
                series[i] += mon*d[i]
            marks = [support(*e) for e, s in zip(MARK, y) if s]
            if d[0]:
                largest = original(tuple(abs(z) for z in y))
                self.assertTrue(any(all(not (m & ~b) for m in marks)
                                    for b in largest.classes()))
            if d[1]:
                smallest = original(tuple(-abs(z) for z in y))
                h = smallest.extremal()
                components = []
                while h:
                    s = h & -h
                    while True:
                        t = s
                        for e in smallest.weights:
                            m = support(*e)
                            if s & m:
                                t |= h & m
                        if t == s:
                            break
                        s = t
                    components.append(s)
                    h ^= s
                self.assertTrue(any(all(m & b for m in marks) for b in components))
        self.assertEqual(raw, series)
        for y in ALL:
            r, l = map(sum, zip(*(diffs[v] for v in signed_subsets(y))))
            self.assertEqual((r, l), numbers(y))

    def test_tree_weight_inequality(self):
        # Product d! at internal vertices on j leaves.  One step of the
        # induction in §7.1, over every ordered composition through 16.
        def divisions(j):
            if j == 0:
                yield ()
            for r in range(1, j+1):
                for tail in divisions(j-r):
                    yield (r,)+tail
        for j in range(2, 17):
            for sizes in divisions(j):
                count = factorial(len(sizes))
                for r in sizes:
                    count *= factorial(r)
                self.assertLessEqual(count, factorial(j))


if __name__ == "__main__":
    unittest.main()
