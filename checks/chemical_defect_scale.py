"""Small exhaustive checks of the V5 combinatorial arguments.

Runs without nonstandard packages.  This checks square-cycle components
on a multigraph torus and local linear-algebra identities on finite pinned
networks.  No modulus or asymptotic probability is estimated here.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import chemical_defect_review as rev


def bits(mask):
    while mask:
        k = mask & -mask
        yield k.bit_length()-1
        mask ^= k


def components(mask, neighbours):
    while mask:
        cloud = mask & -mask
        while True:
            grown = cloud
            for i in bits(cloud):
                grown |= neighbours[i] & mask
            if grown == cloud:
                break
            cloud = grown
        yield cloud
        mask ^= cloud


def graph_neighbours(g):
    adj = [0]*(g.n+1)
    for (u, v), w in g.weights.items():
        if w:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
    return adj


def cubic_torus(shape=(2, 2, 3)):
    sites = tuple(product(*(range(n) for n in shape)))
    idx = {v: i for i, v in enumerate(sites)}
    edges = {}
    adj = [0]*len(sites)

    def step(i, d):
        v = list(sites[i])
        v[d] = (v[d]+1) % shape[d]
        return idx[tuple(v)]

    for i in range(len(sites)):
        for d in range(3):
            j = step(i, d)
            adj[i] |= 1 << j
            adj[j] |= 1 << i
            # For a two-cell period these include both parallel edges.
            edges[i, d] = (1 << i) | (1 << j)
    cuts = tuple(edges.values())

    def edge(i, d):
        return 1 << (3*i+d)

    squares = []
    joins = [0]*len(cuts)
    for i in range(len(sites)):
        for d, e in combinations(range(3), 2):
            ring = (edge(i, d) | edge(i, e) |
                    edge(step(i, d), e) | edge(step(i, e), d))
            squares.append(ring)
            for q in bits(ring):
                joins[q] |= ring
    winds = []
    for d in range(3):
        ring = 0
        i = 0
        for _ in range(shape[d]):
            ring |= edge(i, d)
            i = step(i, d)
        assert i == 0
        winds.append(ring)
    return adj, cuts, joins, squares, winds


def crosses(ends, mask):
    return bool(ends & mask) and bool(ends & ~mask)


def edge_number(g, mask):
    return sum(crosses(rev.support(a, b), mask) for a, b in g.weights)


def crossing(g, a, b):
    assert not a & b
    return g.inside[a | b] - g.inside[a] - g.inside[b]


def degree_sum(g, a):
    return 2*g.inside[a]+crossing(g, a, g.full ^ a) - 2*g.k*rev.COUNT[a]


def expand(mask, blocks):
    return sum(blocks[i] for i in bits(mask))


def extremal_sets(values):
    best = max(values.values())
    major = 0
    for a, v in values.items():
        if v == best:
            major |= a
    assert values[major] == best
    return major


@lru_cache(None)
def envelopes(support):
    plus = rev.original(support)
    minus = rev.original(tuple(-z for z in support))
    return plus.classes(), tuple(components(minus.extremal(), graph_neighbours(minus)))


class DefectScale(unittest.TestCase):
    def test_connected_cut_sheets(self):
        adj, edges, joins, squares, winds = cubic_torus()
        full = (1 << len(adj))-1
        stats = Counter()
        for a in range(1, full, 2):
            if len(tuple(components(a, adj))) != 1:
                continue
            if len(tuple(components(a ^ full, adj))) != 1:
                continue
            cut = sum(1 << i for i, e in enumerate(edges) if crosses(e, a))
            parts = tuple(components(cut, joins))
            self.assertLessEqual(len(parts), 4)
            stats[len(parts)] += 1
            for block in parts:
                self.assertTrue(all(bin(block & q).count("1") % 2 == 0
                                    for q in squares))
            # Every proper nonempty union must meet some wrap cycle oddly.
            for l in range(1, len(parts)):
                for subset in combinations(parts, l):
                    union = sum(subset)
                    self.assertTrue(any(bin(union & q).count("1") % 2
                                        for q in winds))
        self.assertGreater(stats[1], 0)
        self.assertGreater(stats[2], 0)

    def test_extreme_envelope_identity(self):
        both = 0
        for y in rev.ALL:
            g = rev.original(y)
            cplus, hminus = envelopes(tuple(abs(t) for t in y))
            free = sum(g.inside[c] - g.rank[c] for c in cplus)
            # Rank of a pinned subwindow by partitioning the nonroot sets.
            pin = sum(max(g.lam(s) + g.inside[s] - g.rank[s]
                          for s in rev.subsets(t)) for t in hminus)
            self.assertEqual((free, pin), (g.free, g.pinned))
            both += int(bool(free and pin))
        self.assertGreater(both, 0)

    def test_projection_cuts(self):
        nontrivial = 0
        for y in rev.ALL:
            g = rev.original(y)
            blocks = g.classes()
            q = g.quotient(blocks)
            h = q.extremal()
            if not h:
                continue
            adj = graph_neighbours(q)
            deleted = tuple(components(h, adj))
            kept = q.full ^ h
            choices = []
            for t in deleted:
                neighbours = 0
                for j in bits(t):
                    neighbours |= adj[j] & kept
                choices.append(tuple(bits(neighbours)))
            attr = rev.attribution(y)
            for images in product(*choices):
                for a in rev.subsets(kept ^ q.root):
                    if not a:
                        continue
                    d = sum(t for t, i in zip(deleted, images) if (1 << i) & a)
                    b = expand(a | d, blocks)
                    gone = expand(h, blocks)
                    p = edge_number(g, b)
                    touched = sum(crosses(rev.support(i, j), b) and
                                  bool(rev.support(i, j) & gone)
                                  for i, j in g.weights)
                    wcut = crossing(q, a, kept ^ a)
                    residual = sum(crosses(rev.support(i, j), a) and
                                   not (rev.support(i, j) & h)
                                   for i, j in q.weights)
                    lhs = degree_sum(q, a) - crossing(q, a, h)
                    rhs = (degree_sum(q, a | d) + 2*q.lam(d) +
                           crossing(q, d, kept ^ a) - crossing(q, a, h ^ d))
                    self.assertEqual(lhs, rhs)
                    self.assertGreaterEqual(wcut, p-touched)
                    self.assertLessEqual(p, 5*residual+touched)
                    at_b = sum(2*(x-r+l) for x, (r, l), (u, _) in
                               zip(y, attr, rev.MARK) if (1 << u) & b)
                    cut_marks = sum(bool(x) and crosses(rev.support(*e), b)
                                    for x, e in zip(y, rev.MARK))
                    self.assertLessEqual(abs(lhs-at_b), 3*cut_marks+4*touched)
                    nontrivial += int(bool(d and touched and lhs != at_b))
        self.assertGreater(nontrivial, 0)

    def test_tilted_maximizers(self):
        mixed = 0
        # A fixed induced set is enough for testing the supermodular
        # inequality, so eliminate and work on all retained vertices.
        for y in rev.ALL:
            g = rev.original(y)
            blocks = g.classes()
            q = g.quotient(blocks)
            h = q.extremal()
            kept = q.body ^ h
            minus = {}
            plus = {}
            for a in rev.subsets(kept):
                w = q.inside[a]
                out = crossing(q, a, q.root | (kept ^ a))
                plus[a] = w - q.k*rev.COUNT[a]
                minus[a] = -plus[a]-out
                self.assertLessEqual(max(plus[a], minus[a]), -int(a != 0))
            for num, den in ((1, 2), (2, 3), (3, 2)):
                blocked = 0
                for f in (plus, minus):
                    tilt = {a: den*v + num*rev.COUNT[a] for a, v in f.items()}
                    bad = extremal_sets(tilt)
                    blocked |= bad
                    for a in rev.subsets(kept):
                        self.assertLessEqual(den*f[a], -num*rev.COUNT[a & ~bad])
                for a in rev.subsets(kept):
                    if a:
                        self.assertLessEqual(2*den*max(plus[a], minus[a]),
                                             -den-num*rev.COUNT[a & ~blocked])
                mixed += int(bool(blocked and blocked != kept))
        self.assertGreater(mixed, 0)


if __name__ == "__main__":
    unittest.main()
