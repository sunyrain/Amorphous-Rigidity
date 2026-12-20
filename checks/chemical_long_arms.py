"""Finite checks for the cut, arm and displacement steps in CO7-CO17."""
import itertools
import unittest
from fractions import Fraction as F
from functools import lru_cache


def partitions(n):
    if n == 1:
        yield (0,)
        return
    for p in partitions(n-1):
        for x in range(max(p)+2):
            yield p+(x,)


V = tuple(range(5))
ROOT = V[-1]
EDGES = tuple(itertools.combinations(V, 2))
PARTS = {n: tuple(partitions(n)) for n in range(1, 6)}


def boundary(w, a, j):
    return sum(k for k, (x, y) in zip(w, EDGES)
               if x in j and y in j and ((x in a) != (y in a)))


def subsets(v):
    for mask in range(1 << len(v)):
        yield tuple(x for i, x in enumerate(v) if mask & (1 << i))


@lru_cache(None)
def rank(w, v):
    if len(v) <= 1:
        return 0
    weights = {(x, y): k for k, (x, y) in zip(w, EDGES)
               if x in v and y in v}
    return min(6*(len(v)-len(set(p))) +
               sum(k for (x, y), k in weights.items()
                   if p[v.index(x)] != p[v.index(y)])
               for p in PARTS[len(v)])


def rootblock(w):
    saturated = [v for v in subsets(V)
                 if ROOT in v and rank(w, v) == 6*(len(v)-1)]
    return tuple(sorted(set().union(*saturated)))


def maxflow(w, j, source):
    # Residual on the two orientations of every undirected capacity.
    r = [[0]*6 for _ in range(6)]
    for (x, y), z in zip(EDGES, w):
        if x in j and y in j:
            r[x][y] = r[y][x] = z
    for x in source:
        r[5][x] = 1000
    value = 0
    while True:
        queue, by = [5], {5: None}
        for x in queue:
            for y in j:
                if y not in by and r[x][y]:
                    by[y] = x
                    queue.append(y)
        if ROOT not in by:
            return value
        y = ROOT
        while by[y] is not None:
            x = by[y]
            r[x][y] -= 1
            r[y][x] += 1
            y = x
        value += 1


class ArmChecks(unittest.TestCase):
    def test_six_forest_rooted_cuts(self):
        count = strict = examples = 0
        for w in itertools.product((1, 4), repeat=len(EDGES)):
            j = rootblock(w)
            self.assertEqual(rank(w, j), 6*(len(j)-1))
            subsets_j = list(subsets(j[:-1]))
            for a in subsets_j[1:]:
                b = boundary(w, a, j)
                gap = 6*(len(a)-1) - rank(w, a)
                self.assertLessEqual(gap, b-6)
                strict += gap < b-6
                count += 1
            prior = 0
            for r in range(4):
                source = tuple(x for x in j if x <= r)
                cut = min(boundary(w, a, j) for a in subsets_j
                          if set(a).issuperset(source))
                self.assertGreaterEqual(cut, prior)
                self.assertEqual(maxflow(w, j, source), cut)
                prior = cut
                examples += cut > 0
        self.assertGreater(count, 5000)
        self.assertGreater(strict, 0)
        self.assertGreater(examples, 2000)

    def test_partition_budget_and_all_smaller_wirings(self):
        examples = nonroot = 0

        def colors(w, inside):
            # All five original labels remain visible. Vertices outside
            # "inside" are sent to ROOT before the six-forest test.
            phi = {x: x if x in inside else ROOT for x in V}
            reduced = [0]*len(EDGES)
            for (x, y), weight in zip(EDGES, w):
                edge = tuple(sorted((phi[x], phi[y])))
                if edge[0] != edge[1]:
                    reduced[EDGES.index(edge)] += weight
            group = tuple(sorted(set(phi.values())))
            label = dict(phi)
            for a in subsets(group):
                if len(a) > 1 and rank(tuple(reduced), a) == 6*(len(a)-1):
                    prior = {label[i] for i in a}
                    for i in label:
                        if label[i] in prior:
                            label[i] = min(prior)
            return label

        for w in itertools.product((1, 4), repeat=len(EDGES)):
            j = rootblock(w)
            for p in PARTS[len(j)]:
                parts = [tuple(x for x, v in zip(j, p) if v == c)
                         for c in sorted(set(p))]
                z = sum(boundary(w, a, j) for a in parts)//2
                gap = sum(6*(len(a)-1)-rank(w, a) for a in parts)
                self.assertLessEqual(6*(len(parts)-1)+gap, z)
            large = colors(w, V[:-1])
            for inside in subsets(V[:-1]):
                small = colors(w, inside)
                for x, y in EDGES:
                    if large[x] == large[y]:
                        self.assertEqual(small[x], small[y])
                    if small[x] == small[y] != small[ROOT]:
                        self.assertEqual(large[x], large[y])
                        nonroot += 1
                    examples += 1
        self.assertGreater(nonroot, 0)
        self.assertEqual(examples, 1024*16*10)

    def test_displacement_cover_in_two_dimensions(self):
        # Enumerate all nonempty patterns in a 3-by-3 displacement set.
        # The difference of representatives of adjacent path sites has
        # two positive and two negative allowed displacements plus one step.
        points = tuple(itertools.product(range(-1, 2), repeat=2))

        def add(x, y):
            return x[0]+y[0], x[1]+y[1]

        def sub(x, y):
            return x[0]-y[0], x[1]-y[1]

        path = [(i, 0) for i in range(8)] + [(7, j) for j in range(1, 8)]
        examples = 0
        for d in subsets(points):
            if not d:
                continue
            diff = {sub(a, b) for a in d for b in d}
            allowed = {add(add(a, b), c) for a in diff
                       for b in diff for c in points}
            centers, union = [], set()
            for x in path:
                shifted = {add(x, y) for y in d}
                if not union & shifted:
                    centers.append(x)
                    union.update(shifted)
            self.assertEqual(len(union), len(d)*len(centers))
            self.assertLessEqual(len(union), 100)
            walk = [path[0]]
            for x in path:
                z = next(c for c in centers if sub(x, c) in diff)
                if z != walk[-1]:
                    walk.append(z)
            walk.append(path[-1])
            seen = []
            for x in walk:
                if x in seen:
                    seen = seen[:seen.index(x)+1]
                else:
                    seen.append(x)
            self.assertEqual((seen[0], seen[-1]), (path[0], path[-1]))
            self.assertLessEqual(len(seen), len(centers)+2)
            self.assertTrue(all(sub(x, y) in allowed
                                for x, y in zip(seen, seen[1:])))
            examples += 1
        self.assertEqual(examples, 511)

    def test_probe_sprinkling_is_independent_per_copy(self):
        # Two labels with four and three requests, respectively.
        # One edge uses only the first label. Three others demand both.
        requests = ((0,), (0, 1), (0, 1), (0, 1))
        p = F(1, 11)
        opening = (F(2, 5), F(3, 7))
        residual = tuple(1-(1-u)/(1-p)**sum(i in r for r in requests)
                         for i, u in enumerate(opening))
        self.assertTrue(all(0 < x < 1 for x in residual))
        index = [(i, j) for i, req in enumerate(requests) for j in req]
        proof = {}
        final = {}
        for sample in itertools.product((0, 1), repeat=len(index)+2):
            dist = (p,)*len(index) + residual
            pr = F(1)
            for x, coin in zip(sample, dist):
                pr *= coin if x else 1-coin
            hard = tuple(any(b for (k, l), b in zip(index, sample) if l == j)
                         or bool(sample[len(index)+j]) for j in range(2))
            flags = tuple(all(b for (k, l), b in zip(index, sample) if k == i)
                          for i in range(len(requests)))
            for flag, req in zip(flags, requests):
                if flag:
                    self.assertTrue(all(hard[i] for i in req))
            proof[flags] = proof.get(flags, 0)+pr
            final[hard] = final.get(hard, 0)+pr
        for law, probs in ((proof, tuple(p**len(r) for r in requests)),
                           (final, opening)):
            self.assertEqual(sum(law.values()), 1)
            for outcome, mass in law.items():
                expected = F(1)
                for b, v in zip(outcome, probs):
                    expected *= v if b else 1-v
                self.assertEqual(mass, expected)


if __name__ == "__main__":
    unittest.main()
