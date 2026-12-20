"""Independent finite checks of the two-root forest proof in Theorem 98.

Run at the project root with python3 -B checks/chemical_all_onset.py -v.
Uses only the standard library. Exhaustive examples do not replace the proof.
"""
from collections import Counter, deque
from fractions import Fraction as F
from itertools import combinations, product
from random import Random
import unittest


def mincut(n, edges):
    # Independent enumeration of all vertex partitions, 0 and 1 opposite.
    return min(sum(a[x] != a[y] for x, y in edges)
               for other in product((False, True), repeat=n-2)
               for a in [(False, True)+other])


def original_connection(n, edges, open_edges):
    adj = [[] for _ in range(n)]
    for i, (x, y) in enumerate(edges):
        if i in open_edges:
            adj[x].append(y)
            adj[y].append(x)
    seen, todo = {0}, [0]
    while todo:
        for x in adj[todo.pop()]:
            if x not in seen:
                seen.add(x)
                todo.append(x)
    return 1 in seen


def forest(n, edges):
    adj = [[] for _ in range(n)]
    for i, (x, y) in enumerate(edges):
        adj[x].append((y, i))
        adj[y].append((x, i))
    parent = {}
    level = {0: 0, 1: 0}
    todo = deque(level)
    while todo:
        x = todo.popleft()
        for y, i in adj[x]:
            if y not in level:
                parent[y] = x, i
                level[y] = 1+level[x]
                todo.append(y)
    if len(level) == n:
        return parent, level


def simulate(n, edges, open_edges, init, known_cut, counts):
    parent, level = map(dict, init)
    dmax = max(level.values())
    own = list(range(n))
    remaining = set(range(len(edges)))
    failed = set()

    def endpoints(i):
        u, v = edges[i]
        return own[u], own[v]

    def root(x):
        while x in parent:
            x = parent[x][0]
        return x

    def check_tree():
        assert set(own) == set(level)
        for x, (y, i) in parent.items():
            assert level[x] > level[y]
            assert i in remaining and {x, y} == set(endpoints(i))
        assert sum(k == 0 for k in level.values()) == len({own[0], own[1]})

    def merge(child, into):
        assert child != into and level[child] >= level[into]
        own[:] = [into if v == child else v for v in own]
        del level[child]
        parent.pop(child, None)
        for z, (v, i) in list(parent.items()):
            if v == child:
                parent[z] = into, i
        check_tree()

    def roots():
        return Counter(level[x] for x in level if x not in parent)

    check_tree()
    while own[0] != own[1]:
        for i in sorted(remaining):
            x, y = endpoints(i)
            if root(x) != root(y):
                break
        else:
            side = {j for j in range(n) if root(own[j]) == own[0]}
            cut = {j for j, (x, y) in enumerate(edges)
                   if (x in side) != (y in side)}
            assert 1 not in side and cut <= failed and len(cut) >= known_cut
            counts["separated"] += 1
            return False
        if level[root(x)] > level[root(y)]:
            x, y = y, x
        a, b = level[root(x)], level[root(y)]
        todo = []
        for z in (x, y):
            while level[z] > b:
                u, f = parent[z]
                todo.append((level[z], f, z, u))
                z = u
        todo.sort(reverse=True)
        assert len(todo) <= 2*(dmax-b)
        old = roots()
        counts["rounds"] += 1
        for j, (d, f, z, u) in enumerate(todo):
            assert d > b and len(todo)-j+1 <= 2*(d-b)+1
            remaining.remove(f)
            if f not in open_edges:
                del parent[z]
                failed.add(f)
                old[d] += 1
                assert roots() == old
                counts["new_root"] += 1
                check_tree()
                break
            merge(z, u)
        else:
            remaining.remove(i)
            if i not in open_edges:
                failed.add(i)
                assert roots() == old
                counts["miss_join"] += 1
                continue
            z, u = endpoints(i)
            if level[root(z)] < level[root(u)]:
                u, z = z, u
            assert level[z] == b and z not in parent

            counts["unequal"] += a < b
            counts["graft_nonroot"] += u in parent
            merge(z, u)
            old[b] -= 1
            assert roots() == +old
    counts["joined"] += 1
    return True


class OnsetChecks(unittest.TestCase):
    def test_all_simple_five_vertex_graphs(self):
        n = 5
        pairs = list(combinations(range(n), 2))
        counts = Counter()
        for g in product((False, True), repeat=len(pairs)):
            edges = [e for e, v in zip(pairs, g) if v]
            f = forest(n, edges)
            if not f:
                continue
            k = mincut(n, edges)
            for bits in product((False, True), repeat=len(edges)):
                flags = {i for i, b in enumerate(bits) if b}
                self.assertEqual(simulate(n, edges, flags, f, k, counts),
                                 original_connection(n, edges, flags))
        self.assertGreater(counts["joined"]+counts["separated"], 50000)
        for name in ("new_root", "miss_join", "unequal", "graft_nonroot"):
            self.assertGreater(counts[name], 0, name)

    def test_parallel_edges_and_uneven_trees(self):
        rng = Random(98)
        n = 9
        counts = Counter()
        for _ in range(110):
            edges = [(x, rng.randrange(x)) for x in range(1, n)]
            edges += [tuple(rng.sample(range(n), 2)) for _ in range(9)]
            edges += rng.choices(edges, k=4)
            rng.shuffle(edges)
            k = mincut(n, edges)
            f = forest(n, edges)
            for _ in range(20):
                p = rng.random()
                flags = {i for i in range(len(edges)) if rng.random() < p}
                self.assertEqual(simulate(n, edges, flags, f, k, counts),
                                 original_connection(n, edges, flags))
        self.assertGreater(counts["graft_nonroot"], 10)

    def test_exact_potential_upper_bound(self):
        # Since 5/2 < e < 3, we can use 1-1/e > 3/5 and e-1 < 2.
        for p in (F(1, 97), F(1, 4), F(2, 3), F(1)):
            w = p**3/64
            self.assertGreater(F(3, 5)-4*w/(p*(p*p-w)), F(1, 2))
            D = 5
            for b in range(D+1):
                branches = [tuple(i for i in range(b+1, D+1) if i in s)
                            for j in range(D-b+1)
                            for s in combinations(range(b+1, D+1), j)]
                for left, right in product(branches, repeat=2):
                    read = sorted(left+right, reverse=True)
                    q = p**(len(read)+1)
                    loss = sum(2*p**j*(1-p)*w**d for j, d in enumerate(read))
                    gain = F(3, 5)*q*w**b
                    self.assertGreaterEqual(gain-loss, p*w**D/2)

    def test_three_state_monotone_upgrade(self):
        for eps, v, u in [(F(3, 5), F(-2, 5), F(1, 7)),
                          (F(99, 100), F(-2, 3), F(7, 9)),
                          (F(1, 2), F(1, 3), F(1001, 3000))]:
            h = (u-v)/2
            xi = min(h, 1-eps)/2
            lo = ((eps-v)/2, 1-eps, (eps+v)/2)
            hi = ((eps-u)/2, 1-eps, (eps+u)/2)
            table = [(lo[0]-h, xi, h-xi), (0, lo[1]-xi, xi),
                     (0, 0, lo[2])]
            self.assertEqual(tuple(map(sum, table)), lo)
            self.assertEqual(tuple(map(sum, zip(*table))), hi)
            self.assertTrue(all(row[-1] > 0 for row in table))
            self.assertTrue(all(x >= 0 for row in table for x in row))


if __name__ == "__main__":
    unittest.main()
