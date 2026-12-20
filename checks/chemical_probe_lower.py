"""Finite checks for research/CHEMICAL_PROBE_LOWER.md (standard library only).

The volume, probability and coercivity bounds are analytic. No finite check in
this file is a substitute for the limiting arguments.
"""
from collections import deque
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
import unittest


def exterior(x, y):
    return tuple(x[i]*y[j]-x[j]*y[i] for i, j in combinations(range(4), 2))


def reduce_rows(rows, n=6):
    """Fraction-free-sized RREF over Q."""
    a = [list(map(F, row)) for row in rows]
    pivots = []
    for j in range(n):
        pivot = next((i for i in range(len(pivots), len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        k = len(pivots)
        a[k], a[pivot] = a[pivot], a[k]
        lead = a[k][j]
        a[k] = [v/lead for v in a[k]]
        for i, row in enumerate(a):
            if i != k and row[j]:
                a[i] = [v-row[j]*w for v, w in zip(row, a[k])]
        pivots.append(j)
    return a[:len(pivots)], pivots


def rank(rows):
    return len(reduce_rows(rows)[1])


def annihilator(rows):
    a, pivots = reduce_rows(rows)
    for j in sorted(set(range(6))-set(pivots)):
        x = [F(0)]*6
        x[j] = F(1)
        for i, p in enumerate(pivots):
            x[p] = -a[i][j]
        yield tuple(x)


def local_axes(points):
    return [exterior(x, y) for x, y in zip(points, points[1:])]


def partitions(n):
    """All partitions as restricted-growth strings."""
    def step(labels):
        if len(labels) == n:
            yield labels
        else:
            for x in range(2+max(labels)):
                yield from step(labels+(x,))
    yield from step((0,))


def rank_table(n):
    named_edges = list(combinations(range(n), 2))
    terms = [(6*(n-max(p)-1), [i for i, (u, v) in enumerate(named_edges)
                                  if p[u] != p[v]]) for p in partitions(n)]
    def table(weights):
        return min(fixed+sum(weights[i] for i in crossing) for fixed, crossing in terms)
    return named_edges, table


def crossing_number(side, occupied):
    """Max number of disjoint occupied 4-neighbour left-right crossings."""
    g = {}
    def edge(x, y, cap):
        g.setdefault(x, {})[y] = cap
        g.setdefault(y, {}).setdefault(x, 0)
    src, dst = "s", "t"
    g[src] = {}
    g[dst] = {}
    for x, y in occupied:
        v = (x, y)
        edge((v, 0), (v, 1), 1)
        if x == 0:
            edge(src, (v, 0), 1)
        if x == side-1:
            edge((v, 1), dst, 1)
        for u in ((x-1, y), (x+1, y), (x, y-1), (x, y+1)):
            if u in occupied:
                edge((v, 1), (u, 0), side+1)
    flow = 0
    while True:
        prev = {src: None}
        todo = deque([src])
        while todo and dst not in prev:
            u = todo.popleft()
            for v, cap in g[u].items():
                if cap and v not in prev:
                    prev[v] = u
                    todo.append(v)
        if dst not in prev:
            return flow
        y = dst
        while y != src:
            x = prev[y]
            g[x][y] -= 1
            g[y][x] += 1
            y = x
        flow += 1


def dual_cost(side, occupied):
    """Minimum number of occupied vertices on a *-connected vertical crossing."""
    vertices = set(product(range(side), repeat=2))
    depth = {v: int(v in occupied) for v in vertices if v[1] == 0}
    todo = deque(depth)
    while todo:
        x, y = todo.popleft()
        for i, j in product(range(-1, 2), repeat=2):
            v = (x+i, y+j)
            if v not in vertices:
                continue
            loss = int(v in occupied)
            trial = depth[(x, y)]+loss
            if trial < depth.get(v, side*side+1):
                depth[v] = trial
                if loss:
                    todo.append(v)
                else:
                    todo.appendleft(v)
    return min(depth[(x, side-1)] for x in range(side))


class ProbeLower(unittest.TestCase):
    def test_homogeneous_witnesses(self):
        a, b, c, d = [tuple(int(i == j) for i in range(4)) for j in range(4)]
        def add(*vectors):
            return tuple(map(sum, zip(*vectors)))
        for length, points in enumerate(((a, c, b), (a, c, d, b),
                                          (a, c, d, add(a, c, d), b),
                                          (a, c, d, add(a, c), add(b, d), b)), 1):
            axes = local_axes(points)
            self.assertEqual(rank(axes+[exterior(a, b)]), length+2)
            self.assertEqual(len(list(annihilator(axes))), 5-length)

    def test_affine_axis_intersection(self):
        # An independent test without points at infinity. A spanning family of
        # annihilators certifies that no nonzero motion lies in every chain.
        a, b = (0, 0, 0, 1), (1, 0, 0, 1)
        sites = [(x, y, z, 1) for x, y, z in product(range(-1, 2), repeat=3)
                 if (x, y, z, 1) not in (a, b)]
        for length in (1, 2, 3, 4):
            normals = []
            reads = 0
            # Sample deterministic affine chains with mutually distinct sites.
            from random import Random
            rng = Random(7789+length)
            for _ in range(100):
                axes = local_axes([a]+rng.sample(sites, length)+[b])
                if rank(axes) != length+1:
                    continue
                reads += 1
                normals += list(annihilator(axes))
                if rank(normals) == 6:
                    break
            self.assertGreater(reads, 0)
            self.assertEqual(rank(normals), 6)

    def test_wired_surplus_under_deletions(self):
        # A has three vertices. The fourth vertex is the exterior root.
        edges, wired_rank = rank_table(4)
        internal, free_rank = rank_table(3)
        ii = [edges.index(e) for e in internal]
        oo = sorted(set(range(len(edges)))-set(ii))
        T = {}
        P = {}
        for w in product(range(5), repeat=6):
            rw = wired_rank(w)
            rf = free_rank([w[i] for i in ii])
            T[w] = sum(w[i] for i in oo)-rw+rf
            P[w] = sum(w[i] for i in ii)-rf
            self.assertTrue(0 <= T[w] <= sum(w[i] for i in oo))
            for i, value in enumerate(w):
                if value:
                    decreased = w[:i]+(value-1,)+w[i+1:]
                    self.assertIn(T[w]-T[decreased], (0, 1))
                    # First two vertices have at most 4 copies of one edge.
                    # Their redundancy is zero. Hence P is the last marginal.
                    self.assertGreaterEqual(P[w], P[decreased])

    def test_plane_separation(self):
        for side in (2, 3):
            sites = list(product(range(side), repeat=2))
            for mask in range(1 << len(sites)):
                occupied = {v for i, v in enumerate(sites) if (mask >> i) & 1}
                self.assertEqual(crossing_number(side, occupied),
                                 dual_cost(side, occupied))

    def test_counting_margins(self):
        zeta = F(1, 100000)
        rho = zeta*zeta
        self.assertGreater(1-zeta-rho, 4*zeta)
        self.assertLess(2*(1-(1-2*zeta)**2), F(1, 2))
        for c in range(11, 101):
            # k/2 + d^0 is integral and |d^0|<=k/8.
            self.assertGreaterEqual((3*c+7)//8, 5)
        for dimension in range(1, 9):
            for m in (dimension, 12, 100):
                self.assertLessEqual(sum(comb(m, j) for j in range(dimension+1)),
                                     (m+1)**dimension)
        self.assertGreater(F(3, 8)-F(1, 128)-F(1, 32), F(1, 4))
        self.assertGreater(F(3, 8)-F(1, 128)-F(6, 96), F(1, 5))


if __name__ == "__main__":
    unittest.main()
