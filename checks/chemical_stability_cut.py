"""Alternative checks of the layer inequality, DP and sharp examples."""
from functools import lru_cache
from itertools import product
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import chemical_stability_cut as c


def reverse_scores(limit):
    # Work backwards from the requested terminal state. Limit n further
    # at each prefix by the distance already paid and the return budget.
    floor = [[c.layer_floor(max(a, b), abs(a-b))
              for b in range(limit//2+1)] for a in range(limit//2+1)]

    @lru_cache(None)
    def layer(s, a, forbidden):
        if s == 0:
            return 0 if a == 0 else None
        vals = []
        for b in range(min(s, limit-s+a, limit//2)+1):
            if forbidden and a == b == 51:
                continue
            cost = floor[a][b]
            if cost and b <= s-cost and s-cost+b <= limit:
                prev = vertical(s-cost, b, a == b == 51)
                if prev is not None:
                    vals.append(prev-cost)
        return max(vals, default=None)

    @lru_cache(None)
    def vertical(s, b, forbidden):
        vals = []
        for a in range(min(s, limit//2)+1):
            u = s-abs(a-b)
            if a <= u and u+a <= limit:
                prev = layer(u, a, forbidden)
                if prev is not None:
                    vals.append(prev+min(a, b))
        return max(vals, default=None)

    return [None]+[vertical(s, 0, False) for s in range(1, limit+1)]


def directly_count(vertices):
    # The same graph encoded by the pair (A endpoint, direction).
    edges = {}
    touched_cells = set()
    for t, i, j, k in vertices:
        touched_cells.add((i, j, k))
        for e in range(4):
            key = (i+(t and e == 1), j+(t and e == 2), k+(t and e == 3), e)
            edges[key] = edges.get(key, 0)+1
    inner = sum((1, 2, 4, 4)[e] for (*_, e), n in edges.items() if n == 2)
    cut = sum((1, 2, 4, 4)[e] for (*_, e), n in edges.items() if n == 1)
    return len(touched_cells), inner, cut, sorted({v[2] for v in vertices})


class TestStabilityCut(unittest.TestCase):
    def test_elementary(self):
        c.elementary()

    def test_triangle_formula(self):
        for i, j, k in product(range(1, 9), repeat=3):
            if i % 2 != j % 2 or i % 2 != k % 2:
                continue
            for delta in range(-min(i, j, k), min(i, j, k)+1, 2):
                cells = c.hexagon(i, j, k, delta)
                self.assertEqual(2*len(cells), i*j+j*k+k*i-delta**2)
                self.assertEqual(sum(1-2*t for _, _, t in cells), delta)

    def test_all_small_patches(self):
        # Disconnected and nonconvex sets included, T is decided by x.
        tags = list(product(range(2), repeat=3))
        for flags in product((0, 1), repeat=len(tags)):
            patch = {u for u, f in zip(tags, flags) if f}
            delta = sum(1-2*t for _, _, t in patch)
            edges = set()
            for x, y, t in patch:
                for edge in ((1, x, y+t), (2, x-t, y), (3, x, y)):
                    edges.symmetric_difference_update({edge})
            i, j, k = [sum(e[0] == d for e in edges) for d in (1, 2, 3)]
            self.assertLessEqual(2*len(patch), i*j+j*k+k*i-delta**2)
            for ts in (set(), {0}, {1}, {0, 1}):
                a, b = [sum(x in ts and t == d for x, _, t in patch) for d in (0, 1)]
                bonus = sum(e == 1 and x not in ts for e, x, y in edges)
                self.assertLessEqual(c.layer_floor(max(a, b), abs(a-b)),
                                     i+2*j+2*k+bonus)

    def test_reverse_table(self):
        scores = c.cycle_scores(254)
        filtered = reverse_scores(253)
        self.assertEqual(filtered, c.cycle_scores(253, forbid_pair=True))
        self.assertTrue(all(v < 0 for v in scores[:248] if v is not None))
        self.assertEqual(scores[248:], [0, None, 1, None, 1, None, 1])
        self.assertEqual(filtered[248:], [0, None, 0, None, 0, None])
        self.assertTrue(all(v <= 0 for v in filtered if v is not None))

    def test_special_mismatch(self):
        shapes = []
        for i, j, k in product(range(0, 39, 2), repeat=3):
            if i+2*j+2*k == 38 and i*j+j*k+k*i >= 204:
                shapes.append((i, j, k))
                cells = c.hexagon(i, j, k, 0)
                for t in (0, 1):
                    ys = [y for _, y, u in cells if t == u]
                    self.assertEqual(len(ys), 51)
                    self.assertEqual(ys.count(max(ys))-ys.count(min(ys)), 1-2*t)
        self.assertEqual(shapes, [(14, 6, 6), (18, 4, 6), (18, 6, 4)])

    def test_extremal_layers(self):
        four = ((48, 49, 37), (49, 51, 38), (51, 51, 38), (51, 49, 38))
        flip = tuple((a, b, h) for b, a, h in reversed(four))
        three = ((61, 63, 42), (63, 63, 42), (63, 61, 42))
        self.assertCountEqual(c.first_ties(), [four, flip, three])
        for b, a, h in four+three:
            delta = a-b
            candidates = []
            for i in range(abs(delta), h+1, 2):
                for j in range(abs(delta), h//2+1, 2):
                    k = (h-i)//2-j
                    if k < abs(delta) or (k-delta) % 2:
                        continue
                    if i*j+j*k+k*i < 4*max(a, b)+delta**2-2*abs(delta):
                        continue
                    candidates.append((i, j, k))
                    cells = c.hexagon(i, j, k, delta)
                    for t, target in ((0, a), (1, b)):
                        pts = {(x, y) for x, y, u in cells if u == t}
                        self.assertEqual(len(pts), target)
                        widths = len({x for x, y in pts}), len({y for x, y in pts}), len({x-y for x, y in pts})
                        self.assertEqual(widths, ((i+k)//2, (j+k)//2, (i+j)//2))
            self.assertEqual(candidates, {37: [(17, 5, 5)],
                                          38: [(14, 6, 6), (18, 4, 6), (18, 6, 4)],
                                          42: [(18, 6, 6)]}[h])

    def test_arbitrary_order_rectangle(self):
        points = {(t, y, -x, h-t+x-y)
                  for h, x, y, t in product(range(4), range(20), range(23), range(2))}
        for rows in (set(range(9)), set(range(0, 18, 2)), set(range(11, 20))):
            uses = {}
            for t, i, j, k in points:
                for e in range(4):
                    key = i+t*(e == 1), j+t*(e == 2), k+t*(e == 3), e
                    uses[key] = uses.get(key, 0)+1
            active = [key for key in uses if key[3] == 0 and -key[1] in rows]
            self.assertEqual((len(active), sum(uses[v] == 2 for v in active)), (1035, 621))
            for chosen in (set(active[:1031]), set(active[-1031:])):
                available = 0
                for key in uses:
                    i, j, k, e = key
                    w = (2, 2, 4, 4) if -j in rows else (0, 4, 4, 4)
                    available += w[e]-(key in chosen)
                self.assertEqual(6*len(points)-available, 1)

    def test_original_graph(self):
        for args, vals in [((3, 18, 6, 6), (374, 248, 1870, 374, 12, 0)),
                           ((4, 19, 7, 3), (412, 255, 2061, 410, 11, 1))]:
            vertices = c.cluster(*args)
            marks, inner, cut, rows = directly_count(vertices)
            self.assertEqual((len(vertices), marks, inner, cut, len(rows),
                              6*len(vertices)-inner-cut), vals)
            self.assertEqual(rows, list(range(1-len(rows), 1)))
            self.assertEqual(c.measure(vertices)["cut"], cut)


if __name__ == "__main__":
    unittest.main()
