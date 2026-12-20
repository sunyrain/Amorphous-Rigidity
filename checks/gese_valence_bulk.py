"""The RMC certificate, its reverse bound, and a small independent path search."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from research import gese_partition as gp
from research import gese_valence_bulk as v


class Tests(unittest.TestCase):
    def test_exhaustive(self):
        raw = [(0, 2, 1), (0, 3, 1), (0, 4, 1), (0, 2, 5, 6), (0, 7, 6),
               (0, 7, 8, 9, 1), (1, 5, 6)]
        rt = sorted((p, gp.ZERO) for p in raw)
        for cap in (0, 2, 4):
            got = {(i, tuple(sorted(j for _, _, ids, _ in legs for j in ids)))
                   for i, legs in v.options(rt, cap)}
            want = set()
            for i in (0, 1, 6):
                options = [k for k, (p, _) in enumerate(rt) if i in (p[0], p[-1])]
                for size in range((cap or len(options))+1):
                    for ids in combinations(options, size):
                        se = [a for k in ids for a in rt[k][0][1:-1]]
                        if len(se) != len(set(se)):
                            continue
                        seen = {}
                        for k in ids:
                            p = rt[k][0]
                            key = (p[0], p[-1])
                            if seen.get(key, 0) >= 6:
                                break
                            seen[key] = seen.get(key, 0)+7-len(p)
                        else:
                            want.add((i, ids))
            self.assertEqual(got, want)

    def test_split_and_corruption(self):
        rows, weights = v.assemble([((0, 2, 1), gp.ZERO)], 0)
        self.assertEqual(v.verify(rows, weights, [[1, 2], [[1, 1], [3, 1]]]), 2)
        for proof in ([[1, 1], [[1, 1], [3, 1]]],
                      [[1, 2], [[1, 1]]], [[1, 7], [[1, 1], [3, 1]]]):
            with self.assertRaises(AssertionError):
                v.verify(rows, weights, proof)

    def test_rmc_charges(self):
        positions = gp.antipas()
        stored = json.loads((gp.DATA/'split_rmc.json').read_text())
        for cutoff, goal, size in [(2883475, Fraction(11, 2), 45116),
                                   (2893350, Fraction(61, 11), 58495),
                                   (3100000, Fraction(343, 58), 152618),
                                   (3150000, Fraction(2141, 350), 213861)]:
            _, routes = v.inventory(positions, cutoff)
            digest, proof = stored[f'header-1-{cutoff}-0']
            self.assertEqual(sha256(repr(routes).encode()).hexdigest(), digest)
            rows, weights = v.assemble(routes, 0)
            self.assertEqual(len(rows), size)
            self.assertEqual(v.verify(rows, weights, proof), goal)
            if cutoff == 3100000:
                self.assertEqual(6//(6-goal), 69)
                self.assertEqual(5/(6-goal), 58)

    def test_valence_assumptions(self):
        for is_image in (False, True):
            cell = gp.antipas(is_image)
            q = gp.contacts(cell, 3100000)
            self.assertEqual(len(q), 3954)
            self.assertFalse(any(cell.ge[i] and cell.ge[j] for _, i, j, _ in q))
            deg = Counter(k for _, i, j, _ in q for k in (i, j))
            self.assertEqual(max(deg[i] for i in range(600)), 8)
            self.assertEqual(max(deg[i] for i in range(600, 3000)), 7)
            z = Counter(k for _, i, j, _ in q[:3509] for k in (i, j))
            self.assertEqual(sum(z[i] > 2 for i in range(600, 3000)), 811)
            self.assertEqual(sum(max(0, z[i]-2) for i in range(600, 3000)), 1112)

    def test_repeated_endpoint(self):
        # Two different one-Se paths give capacity min(4+4, 6)=6.
        rt = [((0, 1, 3), gp.ZERO), ((0, 2, 3), gp.ZERO)]
        _, weights = v.assemble(rt, 0)
        self.assertEqual(sorted(weights), [4, 4, 6])
        depth, states, info = v.backup(rt)
        # A locked pair with no other contacts cannot be clamped from infinity.
        self.assertEqual(len(states), 0)
        self.assertEqual(info['h'], 0)
        self.assertGreaterEqual(depth, 1)
        ring = [((i, 3+2*k+j, z), gp.ZERO)
                for k, (i, z) in enumerate(((0, 1), (1, 2), (0, 2))) for j in (0, 1)]
        _, larger, _ = v.backup(ring)
        self.assertEqual({v[0] for v in larger}, {0, 1, 2})


if __name__ == '__main__':
    unittest.main()
