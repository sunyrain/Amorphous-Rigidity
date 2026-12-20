"""Theorem 79. Exact pair equality, nullity bookkeeping, geometric readout."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from random import Random
import sys
import unittest
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import pair_selection as p


class CompactExample(unittest.TestCase):
    def test_subsets(self):
        for q in (F(1, 6), F(1, 4), F(3, 8)):
            law = p.parity(q)
            self.assertEqual(sum(law.values()), 1)
            self.assertGreaterEqual(min(law.values()), 0)
            self.assertEqual(law[1, 1, 1], q)
            for k in (1, 2):
                for I in combinations(range(3), k):
                    self.assertEqual(sum(t for x, t in law.items() if all(x[i] for i in I)),
                                     F(7, 12) if k == 1 else F(3, 8))
        for a in (F(0), F(2, 7), F(1)):
            law = p.loop(a)
            self.assertEqual(sum(law.values()), 1)
            self.assertEqual(law[1, 1, 1, 1], a/8)
            for k in (1, 2, 3):
                for I in combinations(range(4), k):
                    self.assertEqual(sum(t for x, t in law.items() if all(x[i] for i in I)),
                                     F(1, 2**k))

    def test_blocks_and_motion(self):
        p.verify_blocks()
        d = p.data()
        self.assertEqual(F(76+3, p.N), F(1, 5))
        self.assertEqual(sum([126, 9, 9, 2, 8, 1, 3]), 2*79)
        self.assertEqual(126+9*2+9*3+2*9+8*10+11+3*12, 395-79)
        # N=395 uses the first three length +2 chains and fourth length +1.
        self.assertEqual(len(d["R"]), 852)
        a, b = p.balls(d)
        self.assertGreater(a, 24092000**2)
        self.assertGreater(b, 14936000**2)

    def test_cycle_rank(self):
        # Explicit tori. Count cycles in the expanded four-core graph and
        # compare to coarse cycles plus isolated full squares on each layer.
        rng = Random(912)
        k = 3
        cells = list(product(range(k), repeat=3))
        def cyclomatic(edges):
            parent = {}
            def root(v):
                while v != parent.setdefault(v, v):
                    v = parent[v]
                return v
            rank = 0
            for u, v in edges:
                a, b = root(u), root(v)
                if a != b:
                    parent[b] = a
                    rank += 1
            return len(edges)-rank
        def step(u, i, side):
            return tuple(v % side for v in p.add(u, p.AXES[i]))
        for j in range(12):
            open_edges = set()
            coarse = []
            rings = 0
            for cell in cells:
                for i in range(3):
                    b = rng.choices([0, 1], weights=(j, 11-j), k=3)
                    for z, (pos, axis) in zip(b, p.line(i)):
                        if z:
                            open_edges.add((p.add(p.mul(3, cell), pos), axis))
                    if all(b):
                        coarse.append((cell, step(cell, i, k)))
                    b = rng.choices([0, 1], weights=(j, 11-j), k=4)
                    for z, (pos, axis) in zip(b, p.square(i)):
                        if z:
                            open_edges.add((p.add(p.mul(3, cell), pos), axis))
                    rings += int(all(b))
            expanded = []
            for u in product(range(3*k), repeat=3):
                for i in range(3):
                    v = step(u, i, 3*k)
                    if (u, i) in open_edges:
                        edge = ((u, -1), (v, -1))
                    else:
                        edge = ((rng.choice([u, v]), -1), (u, i))
                    expanded.append(edge)
            self.assertEqual(cyclomatic(expanded), rings+cyclomatic(coarse))

    def test_beta_and_nullity(self):
        q = F(3, 8)
        self.assertEqual(3*q*q-q**3, F(189, 512))
        self.assertEqual(1-F(8, 3)*(3*q*q-q**3), F(1, 64))
        for q in (F(1, 6), F(3, 8)):
            lo, hi = p.betabounds(q, 2)
            self.assertTrue(0 < lo <= hi < F(3, 8))
            for b in (lo, hi):
                a = 1-8*b/3
                self.assertEqual(75+6*(27+b+3*a/8)/27, F(973, 12))

    def test_absolute_triangle(self):
        d = p.data()
        i, j, k, left, right, r2 = p.triangle(d)
        self.assertEqual((i, j, k), (245, 230, 235))
        self.assertEqual(r2, (496005912227160, 529244713204997, 1602809190958573))
        self.assertEqual((left, right), ((0, 0, -1), (0, 0, 1)))
        for q in (F(1, 6), F(1, 5), F(7, 30), F(3, 8)):
            self.assertEqual(27*p.triangular_count(q), F(3, 8)-q)
        self.assertLess(F(19, 24)**20, F(1, 100))
        self.assertGreater(F(19, 24)**19, F(1, 100))

    def test_connected_triples(self):
        d = p.data()
        self.assertEqual([p.wedge(i, d) for i in range(3)], [1, 1, 0])
        def exact(q):
            a = p.parity(q)
            ans = 0
            for i in range(3):
                for b in product(range(2), repeat=3):
                    x = [p.add(d["R"][190+5*(4*j+t)], p.mul(d["L"], n))
                         for (n, j), t in zip(p.line(i), p.line_slots(i, b))]
                    if sum(p.d2(u, v) < 26000000**2 for u, v in combinations(x, 2)) >= 2:
                        ans += a[b]
            return ans
        self.assertEqual(exact(F(3, 8))-exact(F(1, 6)), F(5, 12))

    def test_threshold(self):
        self.assertEqual(p.gamma(F(1, 6)), 0)
        self.assertEqual(p.gamma(F(3, 8)), 1)
        self.assertEqual(p.gamma(F("0.216")), F("0.2368"))
        self.assertEqual(p.gamma(F("0.3473")), F("0.86704"))
        self.assertLess(F(36, 395*27), F("0.00338"))


if __name__ == "__main__":
    unittest.main()
