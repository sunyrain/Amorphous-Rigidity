"""A sharper hard-end bound using the same finite graph as generic_onset.

Uses only Python's standard library.  The overlap of the stress supports is
certified separately by checks/generic_onset.py.  Here the cuts optimize a
lower bound on redundancy, and the planar counting and probabilities are
exact integers.  No floating point enters the decision.
"""
from collections import Counter, defaultdict, deque
from fractions import Fraction
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import generic_onset as go  # noqa: E402


class Excess:
    """Maximize twice the induced capacity minus 12 per retained body.

    A residual arc and its reverse have indices differing in the low bit.
    Each variable edge has its own auxiliary vertex.  To change P to Q,
    only the auxiliary-to-sink capacities increase.  Thus the full P flow
    can be reused.  A query rolls back all changes to its residual graph.
    """

    def __init__(self, vertices, edges, weights):
        self.s, self.t = len(vertices), len(vertices) + 1
        variable = sum(weights.values())
        self.adj = [[] for _ in range(self.t + 1 + variable)]
        self.rem = []
        self.to = []
        self.penalty = defaultdict(list)
        self.constant = 0
        self.flow = 0

        def arc(u, v, cap, back=0):
            k = len(self.rem)
            self.adj[u].append(k)
            self.adj[v].append(k + 1)
            self.rem.extend((cap, back))
            self.to.extend((v, u))
            return k

        labels = {v: key for key, v in vertices.items()}
        charge = [-12] * len(vertices)
        aux = self.t
        for i, j, c in edges:
            z, b = labels[i]
            w, d = labels[j]
            if (b, d) in ((6, 32), (32, 56)):
                assert c == 4 and z == w
                aux += 1
                arc(self.s, aux, 8)
                arc(aux, i, 8)
                arc(aux, j, 8)
                self.penalty[z].append(arc(aux, self.t, 0))
                self.constant += 8
            else:
                arc(i, j, c, c)
                charge[i] += c
                charge[j] += c
        assert aux == len(self.adj) - 1
        assert {z: len(v) for z, v in self.penalty.items()} == weights
        for i, g in enumerate(charge):
            if g > 0:
                arc(self.s, i, g)
                self.constant += g
            if g < 0:
                arc(i, self.t, -g)
        # Enforce a nonempty set even for a graph with little redundancy.
        arc(self.s, vertices[(3, 3, 3), 0], 10**6)
        self._base_flow()
        self.value = self._score(self.flow)
        assert self.value == 215

    def _score(self, flow):
        assert (self.constant - flow) % 2 == 0
        return 6 + (self.constant - flow) // 2

    def _base_flow(self):
        """Dinic for the pure P patch."""
        s, t, adj, to, rem = self.s, self.t, self.adj, self.to, self.rem
        while True:
            levels = [-1] * len(adj)
            levels[s] = 0
            todo = deque([s])
            while todo:
                v = todo.popleft()
                for k in adj[v]:
                    w = to[k]
                    if rem[k] and levels[w] < 0:
                        levels[w] = levels[v] + 1
                        todo.append(w)
            if levels[t] == -1:
                return
            it = [0] * len(adj)

            def augment(v, cap):
                if v == t:
                    return cap
                row = adj[v]
                while it[v] < len(row):
                    k = row[it[v]]
                    w = to[k]
                    if rem[k] and levels[v] + 1 == levels[w]:
                        gain = augment(w, min(cap, rem[k]))
                        if gain:
                            rem[k] -= gain
                            rem[k ^ 1] += gain
                            return gain
                    it[v] += 1
                return 0

            while True:
                gain = augment(s, 10**6)
                if not gain:
                    break
                self.flow += gain

    def loss(self, sites):
        """Min-cut increment divided by two, for one group of Q sites."""
        s, t, rem, to, adj = self.s, self.t, self.rem, self.to, self.adj
        extra = [k for z in sites for k in self.penalty[z]]
        assert len(extra) == len(set(extra))
        for k in extra:
            assert rem[k] == 0
            rem[k] = 6
        # Reverse exploration from the sink. The original source-reachable
        # set has no outgoing residual arcs. Only penalty arcs to t are
        # added. No path can escape that set except through a penalty arc,
        # and all augmentations change only internal arcs and penalty arcs.
        increase = 0
        changes = []
        while True:
            pred = {t: -1}
            todo = deque()
            for k in extra:
                if rem[k]:
                    v = to[k ^ 1]
                    pred[v] = k
                    todo.append(v)
            while todo and s not in pred:
                w = todo.popleft()
                for j in adj[w]:
                    v = to[j]
                    if rem[j ^ 1] and v not in pred:
                        pred[v] = j ^ 1
                        todo.append(v)
            if s not in pred:
                break
            v = s
            path = []
            while v != t:
                k = pred[v]
                path.append(k)
                v = to[k]
            gain = min(rem[k] for k in path)
            increase += gain
            for k in path:
                rem[k] -= gain
                rem[k ^ 1] += gain
                changes.append((k, gain))
        for k, gain in changes:
            rem[k] += gain
            rem[k ^ 1] -= gain
        for k in extra:
            rem[k] = 0
        assert increase % 2 == 0
        return increase // 2


def forest(ex, sites):
    """Select interactions around the edges of the 7 x 7 x 7 inner box."""
    cost = {z: ex.loss([z]) for z in sites}
    assert Counter(cost.values()) == {6: 273, 5: 1, 4: 49, 3: 5, 2: 11, 1: 44, 0: 9}
    bounds = ((0, 6), (0, 6), (1, 7))
    pairs = []
    for axis in range(3):
        for z in sites:
            if any(z[i] not in bounds[i] for i in range(3) if i != axis):
                continue
            y = tuple(j + int(i == axis) for i, j in enumerate(z))
            if y not in cost or not cost[z] or not cost[y]:
                continue
            delta = cost[z] + cost[y] - ex.loss([z, y])
            assert 0 <= delta <= min(cost[z], cost[y])
            pairs.append((delta, z, y))
    assert Counter(d for d, _, _ in pairs) == {0: 20, 1: 16, 2: 19, 3: 17}
    sets = {z: {z} for z in sites}
    graph = {z: [] for z in sites}
    for d, z, y in sorted(pairs, reverse=True):
        if d and y not in sets[z]:
            joint = sets[z] | sets[y]
            for k in joint:
                sets[k] = joint
            graph[z].append((d, y))
            graph[y].append((d, z))
    edges = [(d, z, y) for z in sites for d, y in graph[z] if z < y]
    assert (len(edges), sum(d for d, _, _ in edges)) == (51, 104)
    return cost, graph


def convolution(x, y):
    out = [0] * (len(x) + len(y) - 1)
    for j, c in enumerate(y):
        if c:
            for i, w in enumerate(x):
                out[i + j] += w * c
    return out


def add(x, y):
    out = [0] * max(len(x), len(y))
    for seq in (x, y):
        for j, c in enumerate(seq):
            out[j] += c
    return out


def bad_probability(cost, graph):
    """Exact P=459/500. A true failure implies the forest score >= 213."""
    a, b = 459, 500
    seen = set()

    def subtree(z, parent=None):
        assert z not in seen
        seen.add(z)
        p, q = [a], [0] * cost[z] + [b-a]
        for d, y in graph[z]:
            if y == parent:
                continue
            x, w = subtree(y, z)
            # If z is Q, the y=Q sector receives a discount d.
            assert not any(w[:d])
            p = convolution(p, add(x, w))
            q = convolution(q, add(x, w[d:]))
        return p, q

    full = [1]
    for z in sorted(cost):
        if z not in seen:
            full = convolution(full, add(*subtree(z)))
    assert sum(full) == b ** len(cost)
    return Fraction(sum(full[213:]), sum(full))


def path_ratio():
    """Shortest extracted path in a y,z slice, keeping the last two steps."""
    steps = [u for u in product(range(-7, 8), repeat=2)
             if max(map(abs, u)) == 7]

    def distant(u, v):
        return max(abs(u[0]+v[0]), abs(u[1]+v[1])) > 7

    index = {state: i for i, state in enumerate(
        (u, v) for u, v in product(steps, repeat=2) if distant(u, v))}
    assert len(steps) == 56 and len(index) == 2072
    rows = [[index[v, w] for w in steps if (v, w) in index
             and distant((u[0]+v[0], u[1]+v[1]), w)] for u, v in index]
    assert sum(map(len, rows)) == 70728
    h = [1] * len(rows)
    for _ in range(4):
        h = [sum(h[i] for i in row) for row in rows]
    assert min(h) > 0
    return max(Fraction(sum(h[i] for i in row), h[j]) for j, row in enumerate(rows))


def main():
    vertices, edges, sites = go.lifted_graph()
    assert {z[1:] for z in sites} == set(product(range(7), range(1, 8)))
    ex = Excess(vertices, edges, sites)
    cost, graph = forest(ex, sorted(sites))
    q = bad_probability(cost, graph)
    ratio = path_ratio()
    assert ratio < Fraction(172, 5) and 172*q < 5
    print('pure P induced excess', ex.value)
    print('single losses', sorted(Counter(cost.values()).items()))
    print('selected pairs', sum(map(len, graph.values())) // 2)
    print('path ratio', ratio, 'forest tail', float(q), '34.4*tail', float(172*q/5))
    print('p_* <= 459/500 with the overlap certificate of checks/generic_onset.py')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions when checking this proof')
    main()
