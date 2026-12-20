"""Finite checks for the deterministic steps of CHEMICAL_RESIDUAL.md.

Six bodies. Ports 4 and 5 are identified only in the wired test.
Use all partitions, not numerical rigidity, for these small instances.
"""
from functools import lru_cache
from itertools import combinations, product
from math import comb
import unittest


V = frozenset(range(6))
PORTS = {4, 5}
VARIABLE = ((0, 1), (0, 2), (1, 2), (0, 3), (1, 3))
FIXED = {(0, 4): 4, (0, 5): 4, (2, 4): 3, (2, 5): 4}
E = VARIABLE + tuple(FIXED)
DEG = max(sum(i in edge for edge in E) for i in V)
STATES = tuple(product((-1, 0, 1), repeat=5))
PAIRS = tuple((x, y) for x in (-1, 0, 1) for y in (-1, 0, 1) if x <= y)


def partitions(n):
    if n == 0:
        yield ()
        return
    for p in partitions(n - 1):
        for x in range(max(p, default=-1) + 2):
            yield p + (x,)


PARTS = tuple(partitions(6))


@lru_cache(None)
def rank(state, wired):
    """A test unit fails to raise rank iff a minimizing partition joins the pair."""
    w = FIXED | {e: 3 + value for e, value in zip(VARIABLE, state)}
    values = []
    for p in PARTS:
        if wired and p[4] != p[5]:
            continue
        val = 6 * (5 - max(p) - int(wired))
        val += sum(k for (i, j), k in w.items() if p[i] != p[j])
        values.append((val, p))
    r = min(values)[0]
    minimizing = [p for val, p in values if val == r]
    classes = tuple(frozenset(j for j in V if any(p[i] == p[j] for p in minimizing))
                    for i in range(6))
    return r, classes


def components(vertices):
    remaining = set(vertices)
    while remaining:
        part = {min(remaining)}
        while True:
            new = {y for x, y in E if x in part and y in remaining}
            new |= {x for x, y in E if y in part and x in remaining}
            if new <= part:
                break
            part |= new
        remaining -= part
        yield frozenset(part)


def encode(f, root, chosen):
    """Queries range over previously unseen classes, never raw atom subsets."""
    seen = set(f[root])
    included = set(f[root])
    bits = []
    while True:
        queries = {j for i, j in E if i in included and j not in seen}
        queries |= {i for i, j in E if j in included and i not in seen}
        if not queries:
            break
        candidate = f[min(queries)]
        seen |= candidate
        bit = int(candidate <= chosen)
        bits.append(bit)
        if bit:
            included |= candidate
    assert included == chosen
    return tuple(bits + [0] * (DEG * len(chosen) - len(bits)))


class Residual(unittest.TestCase):
    def test_interior_component_needs_changed_input(self):
        counts = {1: 0, 2: 0}
        at_root = 0
        for pairs in product(PAIRS, repeat=5):
            a, b = map(tuple, zip(*pairs))
            f = rank(a, False)[1]
            core, gamma = f[0], rank(b, True)[1][4]
            if not core <= gamma:
                continue
            at_root += 1
            for group in components(gamma - core):
                self.assertEqual(group, frozenset.union(*(f[i] for i in group)))
                if group & PORTS:
                    continue
                k = len({f[i] for i in group})
                count = 0
                for h, e in enumerate(E):
                    i, j = e
                    if i in gamma and j in gamma and f[i] != f[j] and group.intersection(e):
                        count += 1
                self.assertGreaterEqual(count, max(1, k - 1))
                self.assertTrue(any(a[h] < b[h] and group.intersection(e)
                                    for h, e in enumerate(VARIABLE)))
                counts[len(group)] += 1
        self.assertGreater(at_root, 0)
        self.assertEqual(counts, {1: 1200, 2: 1560})

    def test_candidate_triangles_never_change_an_avoiding_class(self):
        # Simultaneously setting all three weights to four saturates a triangle.
        choices = ({0, 1, 2}, {0, 3, 4})
        trials = 0
        for a in STATES:
            f = rank(a, False)[1]
            for l, r in product((0, 1), repeat=2):
                forced = set().union(*(s for flag, s in zip((l, r), choices) if flag))
                b = tuple(1 if h in forced else y for h, y in enumerate(a))
                high = rank(b, False)[1]
                self.assertTrue(all(set(VARIABLE[h]) <= high[0] for h in forced))
                for i in V - high[0]:
                    self.assertEqual(f[i], high[i])
                    trials += 1
        self.assertGreater(trials, 0)

    def test_connected_family_encoding_is_injective(self):
        seen_partitions = {rank(a, False)[1] for a in STATES}
        self.assertGreater(len(seen_partitions), 1)
        for f in seen_partitions:
            labels = tuple(set(f))
            for root in V:
                table = {}
                for k in range(1, len(labels) + 1):
                    for parts in combinations(labels, k):
                        group = frozenset.union(*parts)
                        if root not in group or len(tuple(components(group))) != 1:
                            continue
                        bits = encode(f, root, group)
                        self.assertEqual(sum(bits), k - 1)
                        self.assertEqual(len(bits), DEG * len(group))
                        row = table.setdefault((len(group), k), set())
                        self.assertNotIn(bits, row)
                        row.add(bits)
                        self.assertLessEqual(len(row), comb(len(bits), k - 1))

    def test_witness_increment_of_rank_gap(self):
        peak = (1,) * 5
        self.assertEqual(rank(peak, False)[1][0], V)
        trials = 0
        for a in STATES:
            rf, f = rank(a, False)
            rw, w = rank(a, True)
            disagreements = [(i, j) for i, j in E if j in w[i] - f[i]]
            if not disagreements:
                continue
            old = rf - rw
            y = list(a)
            d = 0
            for h, (i, j) in enumerate(VARIABLE):
                while y[h] < 1:
                    z = tuple(y)
                    d += int(j in rank(z, True)[1][i] - rank(z, False)[1][i])
                    y[h] += 1
                    new = rank(tuple(y), False)[0] - rank(tuple(y), True)[0]
                    self.assertEqual(new - old, d)
            self.assertGreater(d, 0)
            trials += 1
        self.assertGreater(trials, 0)


if __name__ == "__main__":
    unittest.main()
