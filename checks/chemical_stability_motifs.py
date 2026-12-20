"""Second enumeration by remaining-side counts, flood fill and graph joins.

The main script perturbs a sorted hexagon by area loss and fills it by
winding. Here a separate optimal-area recursion orders the sides directly.
"""
import sys
import unittest
from collections import Counter, defaultdict
from functools import lru_cache
from math import isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import chemical_stability_motifs as c


def route_counts():
    """Forward recurrence with a multiplicity, no backtracking."""
    n, limit = 127, 254
    start = [{} for _ in range(1+limit)]
    end = [{} for _ in range(1+limit)]

    def update(row, i, val, num):
        if i not in row or val > row[i][0]:
            row[i] = (val, num)
        elif val == row[i][0]:
            row[i] = (val, num+row[i][1])

    @lru_cache(None)
    def cost(m, d):
        if m == 0:
            return 0
        r = min(abs(j-d)+max(3*d, isqrt(7*(4*m+j*j-2*j)-1)+1)
                for j in range(d+3))
        return r+((r-d) & 1)

    lengths = [[cost(max(i, j), abs(i-j)) for i in range(n+1)] for j in range(n+1)]
    start[0][0] = (0, 1)
    for h in range(limit+1):
        for x, (val, num) in start[h].items():
            for y in range(n+1):
                k = h+abs(x-y)
                if k+y <= limit:
                    update(end[k], y, val+min(x, y), num)
        for x, (val, num) in end[h].items():
            for y in range(n+1):
                k = h+lengths[x][y]
                if k > h and k+y <= limit:
                    update(start[k], y, val+h-k, num)
    return {k: row[0] for k, row in enumerate(end) if 0 in row and row[0][0] > 0}


DIR = ((1, 0), (1, 1), (0, 1), (-1, 0), (-1, -1), (0, -1))


def transitions(r):
    a, b, d, e, f, g = r
    s, t = a+b-e-f, b+d-f-g
    for i, count in enumerate(r):
        if count:
            part = DIR[i][0]*t-DIR[i][1]*s
            rest = r[:i]+(count-1,)+r[i+1:]
            yield i, rest, part


@lru_cache(None)
def max_twice_area(r):
    return max((part+max_twice_area(rest) for i, rest, part in transitions(r)),
               default=0)


def words(r, target, prefix=()):
    if not any(r):
        if target == 0:
            yield prefix
        return
    for i, rest, part in transitions(r):
        if not prefix and i != 0:
            continue
        if max_twice_area(rest) >= target-part:
            yield from words(rest, target-part, prefix+(i,))


def cells(word):
    """Remove the polygon edges from the triangular lattice, flood outside."""
    x = y = 0
    xx, yy, edges = [], [], set()
    for v in word:
        dx, dy = DIR[v]
        q, r = min(x, x+dx), min(y, y+dy)
        edge = (q, r, 0 if not dy else 1 if not dx else 2)
        if edge in edges:
            return None
        edges.add(edge)
        x += dx
        y += dy
        xx.append(x)
        yy.append(y)
    assert x == y == 0
    x0, x1 = min(xx)-1, max(xx)
    y0, y1 = min(yy)-1, max(yy)
    outside, queue = set(), [(x0, y0, 0)]
    while queue:
        x, y, t = queue.pop()
        if (x, y, t) in outside or not (x0 <= x <= x1 and y0 <= y <= y1):
            continue
        outside.add((x, y, t))
        if (x, y+t, 0) not in edges:
            queue.append((x, y+2*t-1, 1-t))
        if (x+1-t, y, 1) not in edges:
            queue.append((x+1-2*t, y, 1-t))
        if (x, y, 2) not in edges:
            queue.append((x, y, 1-t))
    return tuple(frozenset((x-x0-1, y-y0-1) for x in range(x0+1, x1)
                           for y in range(y0+1, y1) if (x, y, t) not in outside)
                 for t in (0, 1))


@lru_cache(None)
def polygons(i, j, k, delta, loss):
    r = ((i+delta)//2, (k-delta)//2, (j+delta)//2,
         (i-delta)//2, (k+delta)//2, (j-delta)//2)
    assert max_twice_area(r) == (i*j+j*k+k*i-delta*delta)//2
    assert r[0] > 0
    seen, out = set(), set()
    for w in words(r, max_twice_area(r)-2*loss):
        canon = min(w[j:]+w[:j] for j in range(len(w)) if w[j] == 0)
        if canon in seen:
            continue
        seen.add(canon)
        pair = cells(w)
        if not pair:
            continue
        A, B = pair
        if len(A)+len(B) == max_twice_area(r)-2*loss and len(A)-len(B) == delta:
            out.add((A, B))
    return out


def relaxed_options(b, a, length):
    """Start with the boundary, infer permissible total populations."""
    out = set()
    for i in range(length+1):
        for j in range(i % 2, 1+(length-i)//2, 2):
            for k in range(i % 2, 1+(length-i-2*j)//2, 2):
                non = length-i-2*j-2*k
                for delta in range(-min(i, j, k), min(i, j, k)+1, 2):
                    if non < abs(delta-a+b):
                        continue
                    n_max = (i*j+j*k+k*i-delta**2)//2
                    for n in range(n_max, a+b-1, -2):
                        A = (n+delta)//2
                        B = n-A
                        if A >= a and B >= b:
                            out.add((i, j, k, delta, A-a, B-b, (n_max-n)//2))
    return out


def exact_layers(b, a, length):
    out = set()
    for i, j, k, d, da, db, h in relaxed_options(b, a, length):
        for A, B in polygons(i, j, k, d, h):
            counts = Counter(x for x, y in A)
            counts_B = Counter(x for x, y in B)
            xs = {x for x, y in A | B}
            tiny = [x for x in xs if counts[x]+counts_B[x] <= da+db]
            diff = {(x, y-1) for x, y in A} ^ B
            for mask in range(1 << len(tiny)):
                non = {x for m, x in enumerate(tiny) if (mask >> m) & 1}
                if sum(counts[x] for x in non) != da:
                    continue
                if sum(counts_B[x] for x in non) != db:
                    continue
                if sum(1 for x, y in diff if x in non) != length-i-2*j-2*k:
                    continue
                assert not non
                out.add((A, B))
    return out


def all_links(A, B):
    if len(A) < len(B):
        return {(-u, -v) for u, v in all_links(B, A)}
    x, y = min(B)
    return {(i-x, j-y) for i, j in A if all((i+r-x, j+s-y) in A for r, s in B)}


def alternatives(paths, table):
    result = defaultdict(set)
    for p in paths:
        partial = [(pair,) for pair in table[p[0]]]
        for t in p[1:]:
            partial = [pre+(tuple(frozenset((x+u, y+v) for x, y in pts)
                                  for pts in (A, B)),)
                       for pre in partial for A, B in table[t]
                       for u, v in all_links(pre[-1][0], B)]
        for pre in partial:
            cells = [(x, y, h-t, t) for h, pair in enumerate(pre)
                     for t, pts in enumerate(pair) for x, y in pts]
            x0, y0, h0, _ = map(min, zip(*cells))
            vertices = frozenset((t, y-y0, x0-x, h-h0-y+y0+x-x0)
                                 for x, y, h, t in cells)
            marks = frozenset(v[1:] for v in vertices)
            edges = set()
            for t, i, j, k in vertices:
                for idx in range(4):
                    edges.add((idx, i+t*(idx == 1), j+t*(idx == 2), k+t*(idx == 3)))
            assert 6*len(vertices)-sum((1, 2, 4, 4)[idx] for idx, *_ in edges) == 1
            result[marks].add(vertices)
    return dict(result)


class TestMotifs(unittest.TestCase):
    def test_all_paths_and_counts(self):
        counts = route_counts()
        self.assertEqual(counts, {250: (1, 1), 252: (1, 2), 254: (1, 44)})
        ps = c.positive_routes()
        self.assertEqual(len(set(ps)), len(ps))
        self.assertEqual(Counter(c.path_cost(p) for p in ps),
                         {k: count for k, (score, count) in counts.items()})
        for p in ps:
            self.assertEqual(sum(min(x[1], y[0]) for x, y in zip(p, p[1:]))
                             - sum(t[2] for t in p), 1)

    def test_all_polygons_and_graph_joins(self):
        ps = c.positive_routes()
        triples = set(t for p in ps for t in p)
        self.assertEqual(len(triples), 35)
        table = {}
        for t in triples:
            options = relaxed_options(*t)
            self.assertEqual(options, set(c.layer_options(*t)))
            for i, j, k, d, da, db, h in options:
                self.assertEqual(polygons(i, j, k, d, h), c.patches(i, j, k, d, h))
            table[t] = exact_layers(*t)
            self.assertEqual(table[t], c.layers(*t))
        self.assertEqual(sum(map(len, table.values())), 399)
        result = alternatives(ps, table)
        self.assertEqual(result, c.catalogue())
        self.assertEqual(Counter(map(len, result.values())), {1: 8, 2: 20, 4: 6})
        self.assertEqual(Counter(map(c.width, result)), {10: 10, 11: 11, 12: 12, 13: 1})
        self.assertEqual({len(m) for m in result}, {255})

    def test_period(self):
        one = "T"*265+"R"*194+"D"*194
        separate = "TR"*194+"TD"*71+"D"*123
        ten = "T"*10+"RT"*193+"DT"*62+"D"*132+"R"
        self.assertEqual(c.period_count(one), 8666)
        self.assertEqual(c.period_count(one[5:]+one[:5]), 8666)
        self.assertEqual(c.period_count(separate), 0)
        self.assertEqual(c.period_count(ten), 10)


if __name__ == "__main__":
    unittest.main()
