"""Independent checks on the equal-angle family (Python standard library)."""
from collections import Counter
from itertools import product
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import chemical_angle_geometry as a


def typed_balls(letter, size):
    """Root graphs of a chain, including the two exterior stars.

    These are actual induced radius-two graphs around each of the chain Se.
    All other exterior arms stop as soon as the first Se is inserted.
    A Ge flag distinguishes Ge in the dimer. No angle-group label is read
    from the geometry program to construct the graph.
    """
    adjacency, tags = {}, {}
    def node(k, species):
        tags[k] = species
        adjacency[k] = set()
    def edge(s, t):
        adjacency[s].add(t)
        adjacency[t].add(s)
    node(0, 'G*' if letter == 'D' else 'G')
    node(size+1, 'G')
    for j in range(1, size+1):
        node(j, 'S')
    for j in range(size+1):
        edge(j, j+1)
    for root in (0, size+1):
        for k in range(3):
            endpoint = (root, k)
            node(endpoint, 'S*' if letter == 'D' and root == 0 and k < 2 else 'S')
            edge(root, endpoint)
    result = Counter()
    for root in range(1, size+1):
        # No cycle reaches the radius-two ball rooted at an exterior
        # chain Se.  Record left/right branches separately as stronger data.
        def branch(j):
            return tags[j], tuple(sorted(tags[t] for t in adjacency[j] if t != root))
        mark = a.classes(letter+str(size))[root-1]
        result[mark, branch(root-1), branch(root+1)] += 1
    return result


class EqualAngle(unittest.TestCase):
    def test_certificate(self):
        out = a.verify()
        self.assertLess(out['inverse_error'], 0.00003)
        self.assertGreater(out['nonbond'], 2.814)
        self.assertGreater(out['ge_to_mobile'], 3.219)

    def test_typed_histogram(self):
        unit = ('middle', ('S', ('S',)), ('S', ('S',)))
        for letter, n in product('DRU', range(4, 8)):
            if letter == 'U' and n > 5:
                continue
            self.assertEqual(typed_balls(letter, n),
                             typed_balls(letter, 4)+Counter({unit: n-4}))
        # In particular changing the type of chain on which one Se is
        # counted leaves the joint local data fixed, not just its sum.
        self.assertEqual(typed_balls('D', 7)+typed_balls('R', 4),
                         typed_balls('D', 5)+typed_balls('R', 6))

    def test_inverse_damage(self):
        t, p = a.load()
        f, j = a.equations(t, p)
        self.assertEqual(len(f), 132)
        b = a.candidate(j)
        a.check_inverse(j, b)
        for row in b:
            row[0] = 0
        with self.assertRaises(AssertionError):
            a.check_inverse(j, b)

    def test_broken_chord(self):
        t, p = a.load()
        x, y, z = p['R073']
        p['R073'] = x+1000, y, z
        with self.assertRaises(AssertionError):
            a.check_ift(t, p)

    def test_equations_scale_and_incidence(self):
        # Every equation is quadratic. Verify Jacobian by exact symmetric
        # differences with a non-symmetric displacement of all 71 points.
        t, p = a.load()
        slots = sorted({a.canonical(k) for k in p})
        signs = [((i*43+5) % 59)-29 for i in range(len(slots)*3)]
        def moved(sign):
            def point(k):
                j = 3*slots.index(a.canonical(k))
                return tuple(x+sign*signs[j+i] for i, x in enumerate(p[k]))
            return {k: point(k) for k in p}
        _, j = a.equations(t, p)
        plus = a.equations(t, moved(1))[0]
        minus = a.equations(t, moved(-1))[0]
        for x, y, row in zip(plus, minus, j):
            self.assertEqual(x-y, 4*sum(v*signs[i] for i, v in row.items()))

    def test_independent_segments(self):
        _, p = a.load()
        def dist(s, t):
            return sum((u-v)**2 for u, v in zip(p[s], p[t]))
        ref = None
        for m in 'DRU':
            group = []
            start = dict(D='DA0', R='RA', U='UA')[m]
            for n in ((4, 5) if m == 'U' else (4, 5, 6, 7)):
                names = [start]+[f'{m}0{n}{j}' for j in range(n)]+['B']
                self.assertEqual(p[names[1]], p[m+'040'])
                self.assertEqual(p[names[-2]], p[m+'043'])
                for i, (s, t) in enumerate(zip(names, names[1:])):
                    nominal = (237 if i in (0, n) else 235)*a.H//100
                    self.assertLess(abs(dist(s, t)-nominal**2), 13*a.H)
                chords = [dist(s, t) for s, t in zip(names, names[2:])]
                modal = chords[:2]+chords[-2:]
                group.append(modal)
                for c in chords[2:-2]:
                    ref = c if ref is None else ref
                    self.assertLess(abs(c-ref), 30*a.H)
            for row in group[1:]:
                self.assertTrue(all(abs(s-t) < 30*a.H for s, t in zip(row, group[0])))


if __name__ == '__main__':
    unittest.main()
