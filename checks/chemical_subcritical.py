"""Finite checks for research/CHEMICAL_SUBCRITICAL.md. Standard library only."""
from collections import deque
from fractions import Fraction as Q
from itertools import combinations, product
from math import exp, sqrt
import unittest


def cut(edges, inside):
    return frozenset(i for i, (a, b) in enumerate(edges) if (a in inside) != (b in inside))


def subsets(points):
    points = tuple(points)
    for i in range(len(points) + 1):
        yield from map(frozenset, combinations(points, i))


def initial_forest(n, edges, roots):
    level = dict.fromkeys(roots, 0)
    queue = deque(roots)
    parent = {}
    while queue:
        x = queue.popleft()
        for i, (a, b) in enumerate(edges):
            if x not in (a, b):
                continue
            v = b if x == a else a
            if v not in level:
                queue.append(v)
                level[v] = level[x] + 1
                parent[v] = (i, x)
    assert len(level) == n
    return level, parent


def multiroot(n, edges, roots, opened):
    """Use the first current inter-tree edge. Every branch of every probe is tested."""
    level, parent = initial_forest(n, edges, roots)
    initial = dict(level)
    label = list(range(n))
    closed, tested = set(), set()
    births = 0

    def chain(x):
        result = []
        while x in parent:
            i, nxt = parent[x]
            assert level[nxt] < level[x] and i not in tested
            result.append((level[x], i, x))
            x = nxt
        return x, result

    def merge(u, v):
        """Move u into v, keeping v's level and parent."""
        assert level[v] <= level[u] and u != v
        parent.pop(u, None)
        del level[u]
        for x, (i, old) in list(parent.items()):
            if old == u:
                parent[x] = (i, v)
        for x in range(n):
            if label[x] == u:
                label[x] = v

    for _ in range(len(edges) + 1):
        assert all(level[label[i]] <= initial[i] for i in range(n))
        assert len(parent) + len(set(chain(x)[0] for x in level)) == len(level)
        for i, (a, b) in enumerate(edges):
            if i in tested:
                continue
            x, y = label[a], label[b]
            sx, cx = chain(x)
            sy, cy = chain(y)
            if sx != sy:
                break
        else:
            break
        if level[sx] > level[sy]:
            x, y, a, b = y, x, b, a
            sx, sy = sy, sx
        bound = level[sy]
        for d, j, child in sorted(cx + cy, reverse=True):
            if d <= bound:
                break
            assert level[child] == d and j not in tested
            tested.add(j)
            if j not in opened:
                closed.add(j)
                del parent[child]
                births += 1
                break
            merge(child, parent[child][1])
        if j_fail := any(j in closed for _, j, _ in cx + cy):
            assert j_fail and i not in tested
            continue
        tested.add(i)
        if i not in opened:
            closed.add(i)
        else:
            assert label[b] == sy
            merge(label[b], label[a])
    else:
        raise AssertionError("algorithm failed to stop")
    groups = [chain(label[i])[0] for i in range(n)]
    inter = [i for i, (a, b) in enumerate(edges) if groups[a] != groups[b]]
    assert set(inter) <= closed
    assert len(tested) <= len(edges)
    for v in roots:
        assert label[v] == groups[v] and level[groups[v]] == 0
    return groups, inter, closed, births, level


def shortest(n, edges, opened):
    d = [[0 if x == y else 2*n for y in range(n)] for x in range(n)]
    for i, (x, y) in enumerate(edges):
        d[x][y] = d[y][x] = min(d[x][y], int(i not in opened))
    for k in range(n):
        for x in range(n):
            for y in range(n):
                d[x][y] = min(d[x][y], d[x][k] + d[k][y])
    return d


class Subcritical(unittest.TestCase):
    def test_trit_coupling(self):
        for eps in [Q(1, 2), Q(89, 90), Q(1, 1000)]:
            for a, b in combinations(range(-8, 10), 2):
                x, y = eps*a/10, eps*b/10
                p = ((eps-x)/2, 1-eps, (eps+x)/2)
                s = ((eps-y)/2, 1-eps, (eps+y)/2)
                gap = (y-x)/2
                h = min(gap, 1-eps)/2
                law = [(p[0]-gap, h, gap-h), (0, p[1]-h, h), (0, 0, p[2])]
                self.assertEqual(tuple(map(sum, law)), p)
                self.assertEqual(tuple(map(sum, zip(*law))), s)
                self.assertTrue(min(law[0]) > 0 and min(row[2] for row in law) > 0)
                for j in range(9):
                    for k in range(9-j):
                        r = (Q(j, 8), Q(k, 8), 1-Q(j+k, 8))
                        if r[0] >= s[0] and r[2] <= s[2]:
                            continue
                        tv = sum(abs(z-w) for z, w in zip(p, r))/2
                        self.assertGreaterEqual(tv, gap)
                        affinity = sum(sqrt(z*w) for z, w in zip(p, r))
                        self.assertLessEqual(affinity, sqrt(1-float(gap)**2)+1e-12)

    def test_nested_cuts(self):
        # A ladder with two leaves, parallel contacts and a chord.
        edges = [(i, i+1) for i in range(6)] + [(0, 1), (2, 4), (2, 7), (5, 8)]
        all_cuts = [(s, cut(edges, s)) for u in subsets([1, 2, 3, 4, 5, 7, 8])
                    for s in [u | {0}]]
        count = nonnested = 0
        for chosen in combinations(all_cuts, 3):
            if sum(len(c) for _, c in chosen) != len(set().union(*(c for _, c in chosen))):
                continue
            count += 1
            if any(not (a <= b or b <= a)
                   for (a, _), (b, _) in combinations(chosen, 2)):
                nonnested += 1
            K = max(len(c) for _, c in chosen)
            height = [sum(i in s for s, _ in chosen) for i in range(9)]
            nested = [{i for i, h in enumerate(height) if h >= z} for z in range(1, 4)]
            new = [cut(edges, s) for s in nested]
            self.assertEqual(set().union(*new), set().union(*(c for _, c in chosen)))
            self.assertEqual(sum(map(len, new)), len(set().union(*new)))
            self.assertGreaterEqual(sum(len(c) <= 2*K for c in new), 2)
            self.assertTrue(all(0 in s and 6 not in s for s in nested))
        self.assertGreater(count, 10)
        self.assertGreater(nonnested, 0)

    def test_site_last_exit(self):
        edges = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (1, 6), (6, 7), (7, 4)]
        pocket = {0, 1, 2, 4, 6}
        def connected(start, available):
            if start not in available:
                return set()
            c = {start}
            for _ in range(len(available)):
                for x, y in edges:
                    if x in available and y in available and (x in c or y in c):
                        c |= {x, y}
            return c
        for active in subsets(range(8)):
            if 5 not in connected(0, active):
                continue
            first = connected(0, active & pocket)
            outs = {b for i in cut(edges, pocket) for a, b in [edges[i], edges[i][::-1]]
                    if a in first}
            self.assertTrue(any(5 in connected(v, active-first) for v in outs))

    def test_one_round_weight(self):
        # Admissible number of parent edges at depth d is zero, one or two.
        self.assertGreater(1-exp(-1)-.25-6/63, .28)
        for p in (.1, .4, .7, .95, 1.0):
            rho = p**3/64
            for b in (0, 1, 2):
                for counts in product(range(3), repeat=4):
                    depth = [b+k+1 for k, s in enumerate(counts) for _ in range(s)]
                    # Divide expected exp(delta)-1 by prob(all-open) rho^b.
                    z = (exp(-rho**b)-1)/rho**b if rho**b > 1e-9 else -1+rho**b
                    z += (1-p)/p * expm1_scaled(p*rho**b/8, rho**b)
                    for i, d in enumerate(depth):
                        z += (1-p)*p**(-i-2)*expm1_scaled((1+p/8)*rho**d, rho**b)
                    self.assertLess(z, -.28)

    def test_all_multiroot_masks(self):
        cases = [
            (7, [(2, 4), (1, 5), (1, 2), (2, 3), (4, 5), (0, 1),
                 (5, 6), (3, 4), (0, 1)], [0, 6]),
            (8, [(2, 4), (3, 6), (1, 5), (0, 1), (1, 2), (2, 3),
                 (4, 5), (6, 7), (3, 5), (5, 6)], [0, 4, 7])]
        births = 0
        for n, edges, roots in cases:
            levels, _ = initial_forest(n, edges, roots)
            depth = [max(levels[x], levels[y]) for x, y in edges]
            samples = []
            for mask in subsets(range(len(edges))):
                groups, inter, closed, made, final = multiroot(n, edges, roots, mask)
                births += made
                d = shortest(n, edges, mask)
                for x, y in combinations(range(n), 2):
                    if groups[x] == groups[y]:
                        self.assertLessEqual(d[x][y], 2*max(depth))
                for x, y in combinations(roots, 2):
                    self.assertEqual(groups[x] == groups[y], d[x][y] == 0)
                samples.append((len(mask), inter, closed,
                                [final[r] for r in set(groups)]))
            for p in (.2, .55, .9, 1.0):
                rho = p**3/64
                w = [p*rho**d/8 for d in depth]
                moment = 0
                for size, inter, closed, roots_left in samples:
                    self.assertLessEqual(sum(w[j] for j in inter),
                                         sum(w[j] for j in closed)+1e-12)
                    moment += p**size*(1-p)**(len(edges)-size)*exp(
                        sum(w[j] for j in closed)+sum(rho**l for l in roots_left))
                self.assertLessEqual(moment, exp(len(roots))+1e-10)
        self.assertGreater(births, 0)


def expm1_scaled(x, s):
    from math import expm1
    return expm1(x)/s


if __name__ == "__main__":
    unittest.main()
