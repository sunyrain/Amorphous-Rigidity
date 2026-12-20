"""Exhaustive projection checks on small rooted six-forest graphs for DC1.

The A cells outside their established core are retained as ordinary bodies.
The root is vertex 0. B occupies vertices 1,...,4; A holes occupy 5,6,7.
All ranks are integers from a maximization over set partitions.
"""
from functools import lru_cache
from itertools import combinations, product
from random import Random
import unittest


B = frozenset(range(1, 5))
A = frozenset(range(5, 8))
YSETS = tuple(frozenset(i for i in B if bits >> (i - 1) & 1) for bits in range(16))


@lru_cache(None)
def partition_rank(rows):
    """Compute rank and all maximal span labels from the same table."""
    nodes = sorted({0} | {x for u, v, c in rows for x in (u, v)})
    pos = {x: i for i, x in enumerate(nodes)}
    n = len(nodes)
    full = (1 << n) - 1
    edges = [((1 << pos[u]) | (1 << pos[v]), w) for u, v, w in rows]
    inside = [0] * (full + 1)
    value = [0] * (full + 1)
    for mask in range(1, full + 1):
        inside[mask] = sum(w for e, w in edges if mask & e == e)
        inside[mask] -= 6 * (bin(mask).count('1') - 1)
        first = mask & -mask
        rest = mask ^ first
        sub = rest
        while True:
            value[mask] = max(value[mask], inside[sub | first] + value[rest ^ sub])
            if not sub:
                break
            sub = (sub - 1) & rest

    labels = [{i} for i in range(8)]
    for mask in range(1, full + 1):
        if inside[mask] + value[full ^ mask] == value[full]:
            group = {x for x in nodes if mask >> pos[x] & 1}
            for i in group:
                labels[i] |= group
    return sum(w for e, w in edges) - value[full], tuple(map(frozenset, labels))


def rank(rows):
    return partition_rank(tuple(sorted(rows)))


def pieces(vertices, edges):
    todo = set(vertices)
    while todo:
        part = {min(todo)}
        while True:
            new = {j for i, j in edges if i in part and j in todo}
            new |= {i for i, j in edges if j in part and i in todo}
            if new <= part:
                break
            part |= new
        todo -= part
        yield frozenset(part)


class Projection:
    def __init__(self, background, area, contacts):
        self.bg = background
        self.area = area
        self.contact = contacts
        self.r0 = rank(self.bg)[0]
        self.eta = {y: rank(self.bg + self.pins(y))[0] - self.r0 for y in YSETS}
        self.h = {x: self.eta[frozenset(i for i in B if i <= x)]
                  - self.eta[frozenset(i for i in B if i < x)] for x in B}
        self.G = {(i, j) for i, j, k in area} | {(1, 4)}
        unrooted = {(i, j) for i, j, k in background if i and j}
        for cluster in pieces(A, unrooted):
            attached = {x for x, i, c in contacts if i in cluster}
            self.G.update(combinations(sorted(attached), 2))
        self.data = {y: self.compute(y) for y in YSETS}

    def pins(self, y):
        return [(0, i, c) for x, i, c in self.contact if x in y]

    def compute(self, y):
        internal = [r for r in self.area if {r[0], r[1]} <= y]
        con = [r for r in self.contact if r[0] in y]
        outer = [(i if i in y else j, 0, k) for i, j, k in self.area
                 if (i in y) ^ (j in y)]
        ext = self.bg + self.pins(B - y)
        f, free = rank(self.bg + internal + con)
        r_after, _ = rank(ext + internal + con)
        w, wired = rank(ext + internal + con + outer)
        k = sum(c for i, j, c in outer)
        field = sum(2 * (sum(c for v, i, c in con if v == x) - self.h[x])
                    + sum(c for i, j, c in self.area if x in (i, j)) - 12 for x in y)
        p = sum(c for i, j, c in internal + con) - (f - self.r0)
        phi = 6 * len(y) - (w - self.r0 - self.eta[B])
        fdim = 6 * len(y) - (f - self.r0 - self.eta[y])
        boundary = {x for x in y if any((x, z) in self.G or (z, x) in self.G
                                         for z in B - y)}
        return dict(k=k, P=p, phi=phi, F2=field - 2 * p + 2 * phi, fdim=fdim,
                    border=boundary, free=free, wired=wired, loss=f-r_after+self.eta[B-y],
                    h=sum(self.h[x] for x in y), elast=self.eta[B]-self.eta[B-y])


def models():
    # An anchored island {1,4} can be surrounded by movable boundary labels {2}.
    yield Projection([], [(1, 4, 6), (1, 2, 2), (2, 3, 2)],
                     [(1, 0, 3), (4, 0, 3)])
    rng = Random(614652)
    for n in range(55):
        bg = [(0, i, rng.randint(1, 5)) for i in A if rng.random() < 0.85]
        bg += [(i, j, rng.randint(1, 5)) for i, j in combinations(sorted(A), 2)
               if rng.random() < 0.75]
        area = [(i, j, rng.randint(2, 4)) for i, j in combinations(sorted(B), 2)
                if j == i + 1 or rng.random() < 0.5]
        con = [(x, rng.choice((0, 5, 6, 7)), rng.randint(1, 3)) for x in sorted(B)
               if rng.random() < 0.93]
        yield Projection(bg, area, con)
        partition_rank.cache_clear()


class RootProjection(unittest.TestCase):
    def test_all_projection_identities_and_marginals(self):
        tight = moved = mixed = shared = 0
        for model in models():
            for y, z in model.data.items():
                self.assertGreaterEqual(model.eta[y], z["h"])
                self.assertGreaterEqual(z["h"], z["elast"])
                shared += model.eta[y] != z["elast"]
                self.assertGreaterEqual(z["phi"], 0)
                self.assertGreaterEqual(z["fdim"], z["phi"])
                self.assertEqual(z["F2"], z["k"] + 2 * (z["phi"] - z["fdim"]
                                 + model.eta[y] - z["h"]))
                bd = z["border"]
                if bd and len({z["free"][x] for x in bd}) == 1:
                    self.assertGreaterEqual(z["F2"], z["k"] - 12)
                    if z["k"] >= 6:
                        self.assertTrue(bd <= z["wired"][0])
                    tight += 1
                if bd and not (bd & z["wired"][0]):
                    self.assertEqual(z["loss"], 0)
                    self.assertLessEqual(z["F2"], -z["k"])
                    self.assertEqual(z["F2"], -z["k"] + 2 * (z["elast"] - z["h"]))
                    moved += 1
                    mixed += bool(y & z["wired"][0])
                # P is additive over the induced connected pieces of free classes.
                p = 0
                for label in {z["free"][x] for x in y}:
                    for part in pieces(y & label, model.G):
                        small = model.data[part]
                        p += small["P"]
                        self.assertEqual(len({small["free"][x] for x in part}), 1)
                        if 0 in label:
                            self.assertTrue(part <= small["free"][0])
                self.assertEqual(p, z["P"])
                for part in pieces(y - z["wired"][0], model.G):
                    self.assertFalse(part & model.data[part]["wired"][0])

            for field in ("P", "phi"):
                for x, y in combinations(YSETS, 2):
                    self.assertLessEqual(model.data[x][field] + model.data[y][field],
                                         model.data[x | y][field] + model.data[x & y][field])
        self.assertGreater(min(tight, moved, shared, mixed), 0)

    def test_anchor_rows_are_not_independent(self):
        # A single body in a hole has one degree of freedom after five root rows.
        # Two incident contacts pay for that degree only once.
        m = Projection([(0, 5, 5)], [(1, 3, 3), (2, 3, 3), (3, 4, 3)],
                       [(1, 5, 3), (2, 5, 3)])
        self.assertEqual(m.eta[frozenset({1})], 1)
        self.assertEqual(m.eta[frozenset({2})], 1)
        self.assertEqual(m.eta[frozenset({1, 2})], 1)
        self.assertIn((1, 2), m.G)
        self.assertEqual(m.h[1], 1)
        self.assertEqual(m.h[2], 0)

    def test_detour_of_swapped_zero_edge(self):
        z, e1, e2 = (0, 0, 0), (1, 0, 0), (0, 1, 0)
        def sub(v, w):
            return tuple(x-y for x, y in zip(v, w))
        # a_z -> b_{z-e1} -> a_{z-e1+e2} -> b_{z-e1+e2}
        #     -> a_{z+e2} -> b_z
        path = [z, sub(z, e1), sub(e2, e1), sub(e2, e1), e2, z]
        steps = [sub(x, y) if k % 2 == 0 else sub(y, x)
                 for k, (x, y) in enumerate(zip(path, path[1:]))]
        self.assertEqual(steps, [e1, e2, z, e1, e2])
        self.assertEqual(len({(k % 2, p) for k, p in enumerate(path)}), 6)


    def test_double_cover_has_no_short_cycles_and_the_cell_is_connected(self):
        shifts = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
        def step(p, i):
            a, z, s = p
            b = (tuple(x + y for x, y in zip(z, shifts[i])) if a else z)
            zz = b if a else tuple(x - y for x, y in zip(z, shifts[i]))
            voltage = (0, 0, b[0], b[0]+b[1])[i]
            return (1-a, zz, (s+voltage) % 2)
        count = 0
        for z in product(range(2), repeat=3):
            for seq in product(range(4), repeat=6):
                if any(i==j for i,j in zip(seq, seq[1:]+seq[:1])):
                    continue
                state = (0, z, 0)
                for i in seq:
                    state = step(state, i)
                if state[1] == z:
                    count += 1
                    self.assertEqual(state[2], 1)
        self.assertEqual(count, 8*24)
        p = (0, (1, 0, 0), 0)
        todo = [p]
        visited = {p}
        for t in todo:
            for i in range(4):
                s = step(t, i)
                if all(x in (0, 1) for x in s[1]) and s not in visited:
                    todo.append(s)
                    visited.add(s)
        self.assertEqual(len(visited), 32)
        s = p
        ring = [s]
        for i in [1, 2, 0, 1, 2, 0]*2:
            s = step(s, i)
            ring.append(s)
        self.assertEqual(s, p)
        self.assertEqual(len(set(ring[:-1])), 12)

    def test_two_sheet_capacity_cut_accounting(self):
        # Projected ordinary bounds V(2d,0) from DIAMOND_DEFECTS.md (D5).
        V0 = {0:0, 2:1, 3:2, 4:3, 5:4, 6:6, 7:8, 8:10, 9:12, 10:14}
        for d in range(2,11):
            for a, b in product(V0, repeat=2):
                if not a or a+b>d:
                    continue
                n=V0[a]+V0[b]
                self.assertTrue(n<2 or n<2*d-3)
                if d<=8 and b:
                    self.assertLessEqual(n,d)
        for a,b in product(range(4),repeat=2):
            for swapped in (False,True):
                right = (b>>1)+(b%2)*2 if swapped else b
                crossing=bin(a^right).count('1')
                lower=abs(bin(a).count('1')-bin(b).count('1'))
                self.assertGreaterEqual(crossing,lower)


if __name__ == "__main__":
    unittest.main()
