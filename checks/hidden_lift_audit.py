"""Independent integer audit of Theorem 68 at the calibration centre.

Use only raw positions and the 2.75 A cutoff.  A connected quotient alone
would not certify connectivity of the three-dimensional chemical lift.
"""
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path
import unittest

DATA = Path(__file__).resolve().parents[1] / "research/data/spatial/matched_center.json"
ZERO = (0, 0, 0)
LOOPS = (
    (0, 65, 19, 60, 3, 28, 66, 7, 0),
    (0, 65, 19, 5, 25, 33, 24, 7, 0),
    (0, 44, 34, 12, 75, 37, 7, 0),
)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def minus(a, b):
    return tuple(x - y for x, y in zip(a, b))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def triple(a, b, c):
    return sum(a[i]*(b[i-2]*c[i-1] - b[i-1]*c[i-2]) for i in range(3))


def compress(adj, moved):
    """Retain gains and parallel multiplicities. Count interior Se in both directions."""
    ge_edges, switched, visited = Counter(), Counter(), Counter()
    for start in range(76):
        for first, gain, _ in adj[start]:
            previous, current = start, first
            seen = {}
            while current >= 76:
                assert current not in seen
                seen[current] = gain
                visited[current] += 1
                (nxt, step, _), = (arm for arm in adj[current] if arm[0] != previous)
                gain = add(gain, step)
                previous, current = current, nxt
            assert start != current
            if start < current and moved.intersection(seen):
                # Every modified chain belongs to the event in the cell
                # of its smaller Ge endpoint, including all its Se sites.
                assert moved.issuperset(seen) and set(seen.values()) == {ZERO}
                switched[start, current, gain] += 1
            ge_edges[start, current, gain] += 1
    assert visited == Counter({i: 2 for i in range(76, 380)})
    return ge_edges, switched


class LiftAudit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        raw = json.loads(DATA.read_text())
        s, L = raw["scale"], raw["side"]
        assert s % 10**6 == 0 and L * 10**6 == 22448700 * s
        cls.scale = s
        cls.moved = moved = set(raw["moved"])
        options = [[(None if i not in moved else 0, x)] for i, x in enumerate(raw["xyz"][:380])]
        for i, x in zip(raw["moved"], raw["xyz"][380:]):
            options[i].append((1, x))
        cls.graph = [[[] for _ in range(380)] for _ in range(2)]
        cls.owners = [set() for _ in range(380)]
        # Nearest distance and second image distance from a Cartesian product.
        # All same-slot distinct-cell pairs are also checked for moving slots.
        for i in range(380):
            for j in range(i, 380):
                for (a, x), (b, y) in product(options[i], options[j]):
                    raw_delta = minus(y, x)
                    shift = tuple(-((t + L//2)//L) for t in raw_delta)
                    d = tuple(t + L*q for t, q in zip(raw_delta, shift))
                    r2 = dot(d, d)
                    alt = r2 + L*L - 2*L*max(abs(t) for t in d)
                    assert alt > (L//2 + s//40)**2
                    for bound in (425, 650, 875, 1100):
                        t, pad = s * bound//100, s//20000
                        assert not (t-pad)**2 <= r2 <= (t+pad)**2
                    pad = 3*s//10**6
                    assert not (L//2-pad)**2 <= r2 <= (L//2+pad)**2
                    if i == j and shift == ZERO:
                        continue
                    if a is not None and b is not None:
                        if shift != ZERO:
                            assert r2 > (76617*s//10000)**2
                        elif a != b:
                            continue
                    if r2 > (275*s//100)**2:
                        continue
                    assert r2 > (231*s//100)**2 and r2 < (242*s//100)**2
                    assert i != j
                    if a is not None:
                        cls.owners[i].add(ZERO)
                        cls.owners[j].add(minus(ZERO, shift))
                    if b is not None:
                        cls.owners[i].add(shift)
                        cls.owners[j].add(ZERO)
                    for mode, graph in enumerate(cls.graph):
                        if a in (None, mode) and b in (None, mode):
                            graph[i].append((j, shift, d))
                            graph[j].append((i, minus(ZERO, shift), minus(ZERO, d)))

    def test_lifted_connectivity(self):
        (q, events_q), (p, events_p) = (compress(graph, self.moved) for graph in self.graph)
        self.assertEqual(q, p)
        self.assertEqual(events_q, events_p)
        self.assertEqual(sum(events_q.values()), 4)
        component = {0}
        for _ in range(76):
            component.update([j for i, j, g in q if i in component])
        self.assertEqual(component, set(range(76)))
        for axis, cycle in enumerate(LOOPS):
            reachable = {ZERO}
            for a, b in zip(cycle, cycle[1:]):
                reachable = {add(x, g) for i, j, g in q if i == a and j == b for x in reachable}
            self.assertIn(tuple(int(i == axis) for i in range(3)), reachable)

    def test_all_star_arms_and_angles(self):
        self.assertLessEqual(max(map(len, self.owners)), 1)
        for graph in self.graph:
            for i, arms in enumerate(graph):
                self.assertEqual(len(arms), 4 if i < 76 else 2)
                pts = [d for j, g, d in arms]
                for a, b in combinations(pts, 2):
                    ab = dot(a, a)*dot(b, b)
                    self.assertGreater((ab - dot(a, b)**2)*10**10, 73783**2*ab)
                if i < 76:
                    for a, b, c, d in combinations([ZERO]+pts, 4):
                        det = triple(minus(b, a), minus(c, a), minus(d, a))
                        self.assertGreater(abs(det)*10**4, 446*self.scale**3)


if __name__ == "__main__":
    unittest.main()
