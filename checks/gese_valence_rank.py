"""Check the lifted-cluster certificates, including an independent small case."""
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from research import gese_valence_rank as r
from research import gese_valence_exact as ex


class LocalRank(unittest.TestCase):
    def test_archived_integer_inequalities(self):
        cases = json.loads((r.DATA/'rank_certificate.json').read_text())
        expected = {
            (2883475, 0): (45116, 6354, 515164, 7),
            (2893350, 0): (58495, 7302, 529815, 8),
            (3100000, 0): (152618, 16020, 558677, 14),
            (3150000, 0): (213861, 21449, 573869, 22),
            (3200000, 4): (461518, 52524, 583792, 37),
            (3230000, 4): (772754, 79251, 596185, 157),
            (3250000, 4): (1113323, 106573, 597563, 246),
            (3260000, 4): (1290739, 117125, 598672, 451),
            (3275000, 4): (1699398, 191559, 599057, 636),
        }
        self.assertEqual(len(cases), len(expected))
        for proof in cases:
            out = r.check_case(proof)
            key = (out['cutoff'], out['ge_cap'])
            self.assertEqual(out['denominator'], 100000)
            self.assertEqual(tuple(out[i] for i in ('stars', 'checks', 'max_integer', 'free_cap')),
                             expected.pop(key))
        self.assertFalse(expected)

    def test_separate_witness_and_branch_replay(self):
        witness, (a, b) = ex.run()
        self.assertEqual(witness, (155, 167, 273, 359, 387, 400))
        self.assertEqual((a['stars'], a['visited']), (1442, 15851))
        self.assertEqual(a['closed'], {7: 85, 8: 159})
        self.assertEqual(a['count_ok'], {7: 5, 8: 4})
        self.assertEqual(a['deficits'], {-2: 9})
        self.assertEqual((b['stars'], b['visited'], b['closed']), (164, 1347, {}))

    def test_witness_by_grouping_edge_disjoint_trees(self):
        # Construct six spanning trees from the actual bridge capacities.
        edges = Counter()
        for p in ex.PATHS:
            edges[p[0], p[-1]] += 7-len(p)
        for k in edges:
            edges[k] = min(6, edges[k])
        self.assertEqual(sum(edges.values()), 30)
        vertices = set(i for e in edges for i in e)
        trees = []
        for tree in combinations(edges, 5):
            comp = {next(iter(vertices))}
            for _ in range(5):
                for i, j in tree:
                    if i in comp or j in comp:
                        comp.update((i, j))
            if comp == vertices:
                trees.append(Counter(tree))

        def visit(d, remaining, start):
            if d == 0:
                return not remaining
            for n in range(start, len(trees)):
                if trees[n] <= remaining:
                    rest = remaining-trees[n]
                    if max(rest.values(), default=0) < d and visit(d-1, rest, n):
                        return True
            return False
        self.assertTrue(visit(6, edges, 0))

    def test_lift_and_mask(self):
        # An incorrect image must not reduce the pair requirement.
        q = (1, 0, 0)
        adj = {0: {1: q}, 1: {0: (-1, 0, 0)}}
        vertex, pair = r.corrections([(7, 0, [(0, 0, 0, 0), (1, 0, 0, 0)]),
                                      (3, 1, [(0, -2, 0, 1), (1, -1, 0, 1)])], adj)
        self.assertEqual(dict(vertex), {0: 18, 1: 42})
        self.assertEqual(dict(pair), {(0, 1): 3})
        left, right = [1, 2, 4, 11, 17, 25], [1, 4, 16, 40]
        a = b = 0
        for x in left:
            a |= x
        for y in right:
            b |= y
        for x, y in product(left, right):
            self.assertEqual(x & y, (x & b) & (y & a))

    def test_a_missing_constraint_is_detected(self):
        # One chain with a single internal Se, capacity four.
        p = [((0, 2, 1), (0, 0, 0))]
        adj = r.vb.paths.graph(p)
        gen = r.entries(p, 0)
        proof = dict(den=2, blocks=[], price=[5, 3])
        self.assertEqual(r.verify(gen, p, adj, proof)['charge'], '5/2')
        proof['price'][0] -= 1
        with self.assertRaises(AssertionError):
            r.verify(gen, p, adj, proof)


if __name__ == '__main__':
    unittest.main()
