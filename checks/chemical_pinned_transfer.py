"""Finite arithmetic for CHEMICAL_PINNED_TRANSFER.md.

Use two copies of the graphic matroid so that tiny instances exhibit
both early and delayed coalescence. No continuum bounds are simulated.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
import math
import unittest


def partitions(n):
    """Partitions as canonical integer labels, one label per vertex."""
    if n == 1:
        yield (0,)
        return
    for prefix in partitions(n-1):
        for k in range(max(prefix)+2):
            yield prefix+(k,)


K = 2
EDGES = ((0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 2))
PARTS = tuple(partitions(5))


@lru_cache(None)
def state(code):
    """Free rank, wired rank and maximal same-velocity classes."""
    def calc(wired):
        choices = []
        for q in PARTS:
            if wired and q[0] != q[4]:
                continue
            value = K*((4 if wired else 5)-len(set(q)))
            value += sum(w for (x, y), w in zip(EDGES, code) if q[x] != q[y])
            choices.append((value, len(set(q)), q))
        v, _, p = min(choices)
        return v, p
    f, fp = calc(False)
    w, wp = calc(True)
    return f-w, fp, wp


def update(code, indices):
    return tuple(2 if i in indices else k for i, k in enumerate(code))


def cuts(n, edges, left, right):
    """Minimum edge cut between two prescribed terminal sets."""
    return min(sum(x[i] != x[j] for i, j in edges)
               for x in product((0, 1), repeat=n)
               if all(x[i] == 0 for i in left) and all(x[i] == 1 for i in right))


def path_packing(n, edges, left, right):
    """Independent enumeration of maximal cardinality edge-disjoint paths."""
    routes = set()

    def extend(v, seen, mask):
        if v in right:
            routes.add(mask)
            return
        for e, (a, b) in enumerate(edges):
            if v not in (a, b):
                continue
            y = b if v == a else a
            if y not in seen and y not in left:
                extend(y, seen | {y}, mask | (1 << e))
    for v in left:
        extend(v, {v}, 0)

    pack = {0: ()}
    for r in sorted(routes):
        for used, seq in list(pack.items()):
            if used & r:
                continue
            new = used | r
            if len(seq)+1 > len(pack.get(new, ())):
                pack[new] = seq+(r,)
    return max(pack.values(), key=len)


class Transfer(unittest.TestCase):

    def test_rooted_rank_steps(self):
        examples = moves = 0
        for code in product(range(3), repeat=len(EDGES)):
            d, f, w = state(code)
            self.assertLessEqual(0, d)
            self.assertLessEqual(d, K)
            for i, c in enumerate(code):
                if c < 2:
                    new = code[:i]+(c+1,)+code[i+1:]
                    self.assertLessEqual(state(new)[0]-d, 1)
                    self.assertGreaterEqual(state(new)[0], d)
            for x, y in combinations(range(5), 2):
                if w[x] != w[y] or f[x] == f[y]:
                    continue
                examples += 1
                for mask in range(1 << len(code)):
                    new = update(code, {j for j in range(len(code)) if mask >> j & 1})
                    d1, p1, _ = state(new)
                    if p1[x] == p1[y]:
                        moves += 1
                        self.assertGreaterEqual(d1, d+1)
        self.assertGreater(examples, 500)
        self.assertGreater(moves, 10000)

    def test_sequential_charge(self):
        # Each free path edge with two copies welds endpoints. The
        # outside vertices 0,4 have already been identified in the wired graph.
        trials = ((0,), (1,), (2,), (3,), (4,), (5,))
        p = F(2, 5)
        initial = (1, 1, 1, 1, 0, 0)
        d0, _, wp = state(initial)
        initial_pairs = [j for j, (x, y) in enumerate(EDGES) if wp[x] == wp[y]]
        self.assertTrue(initial_pairs)
        b = earn = attempts = F(0)
        for bits in product((0, 1), repeat=len(trials)):
            prob = p**sum(bits)*(1-p)**(len(bits)-sum(bits))
            code = initial
            for j, target in enumerate(trials):
                x, y = EDGES[j]
                if j in initial_pairs and state(code)[1][x] != state(code)[1][y]:
                    attempts += prob
                if bits[j]:
                    code = update(code, target)
            d, f, _ = state(code)
            b += prob*sum(f[EDGES[j][0]] != f[EDGES[j][1]] for j in initial_pairs)
            earn += prob*(d-d0)
        self.assertLessEqual(p*b, p*attempts)
        self.assertLessEqual(p*attempts, earn)
        self.assertLessEqual(earn, K)

    def test_sparse_terminals_quotient(self):
        # Include repeated auxiliary edges and labels with no terminal.
        Q = ((0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (0, 4),
             (1, 2), (1, 4), (1, 5), (3, 0), (3, 4))
        count = 0
        for groups in product(range(3), repeat=6):
            A = {i for i, g in enumerate(groups) if g == 1}
            B = {i for i, g in enumerate(groups) if g == 2}
            if not A or not B:
                continue
            count += 1
            value = cuts(6, Q, A, B)
            packed = path_packing(6, Q, A, B)
            self.assertEqual(value, len(packed))
            short = [r for r in packed if bin(r).count("1")*value <= 2*len(Q)]
            self.assertGreaterEqual(2*len(short), value)
        self.assertEqual(count, 3**6-2*2**6+1)

    def test_two_independent_bits(self):
        eps = F(1, 5)
        last = (F(0), F(0))
        for j in range(-19, 21):
            t = F(j, 100)
            p, q = 1-(eps-t)/2, (eps+t)/(2-eps+t)
            self.assertGreater(p, last[0])
            self.assertGreater(q, last[1])
            self.assertEqual((1-p, p*(1-q), p*q),
                             ((eps-t)/2, 1-eps, (eps+t)/2))
            last = p, q

    def test_geometric_increments(self):
        # Basic geometric budget, independent of any unknown constants.
        for k in (F(1, 8), F(1, 64), F(1, 128)):
            r = math.sqrt(float(1+k/2))
            for j in (1, 20, 100):
                self.assertLess(sum(r**i for i in range(j)), r**j/(r-1))


if __name__ == "__main__":
    unittest.main()
