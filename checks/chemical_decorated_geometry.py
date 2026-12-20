"""Independent graph, integer geometry and bookkeeping checks (standard library)."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import chemical_decorated_geometry as d


class DecoratedGeometry(unittest.TestCase):
    def test_certificate(self):
        for case in d.CASES:
            m = d.verify(case)
            self.assertEqual(m['pairs'], 94532)
            self.assertGreater(m['nonbond'], 2.883)
            if case.startswith('common_'):
                self.assertGreater(m['ge_to_mobile'], 3.219)
                self.assertGreater(m['nonbond'], 2.929)
            else:
                self.assertGreater(m['without_D7'], 2.939)
            self.assertGreater(m['GeGe'], 3.33)
            self.assertLess(m['GeGe'], 3.47)
            for species in ('Ge', 'Se'):
                self.assertGreater(m[species][0], 81)
                self.assertLess(m[species][1], 139)
            _, p = d.load(case)
            self.assertEqual((p['D040'], p['D043']), (p['D050'], p['D054']))

    def test_shared_shell(self):
        for case in ('common_scan', 'common_balanced'):
            basis, p = d.load(case)
            self.assertEqual(basis, d.load(case.split('_')[-1])[0])
            centers = [p[k] for k in ['B', 'DA0', 'DA1', 'RA', 'TA', 'UA']]
            for letter in 'DRU':
                for n in ((4, 5) if letter == 'U' else (4, 5, 6, 7)):
                    chain = [p[f'{letter}0{n}{i}'] for i in range(n)]
                    self.assertEqual(chain[0], p[f'{letter}040'])
                    self.assertEqual(chain[-1], p[f'{letter}043'])
                    # Check all possible Ge environments, omitting other
                    # labels when their location is in this very cell.
                    for z in product((-1, 0, 1), repeat=3):
                        q = [sum(v[k]*w for v, w in zip(basis, z)) for k in range(3)]
                        for center in centers:
                            if not any(z) and center != p['B']:
                                owners = [p['DA0'], p['DA1']] if letter == 'D' else [p[letter+'A']]
                                if center not in owners:
                                    continue
                            for se in chain[1:-1]:
                                sq = sum((y+x-a)**2 for y, x, a in zip(center, q, se))
                                self.assertGreater(sq*10**6, (3219*d.UNIT)**2)

    def test_mixed_torus(self):
        # Use all thirteen legal cells.  Directly reconstruct atoms, chain
        # endpoints and degrees on an asymmetric 4 x 2 x 2 repeat.
        dims = (4, 2, 2)
        cells = list(product(*(range(m) for m in dims)))
        pattern = 'D6 R4 T2 U4 R5 T3 R7 U5 D6 R6 T4 U5 D4 D5 D7 R5'.split()
        self.assertEqual(set(pattern), set(d.STATES))
        for case in d.CASES:
            lattice, p = d.load(case)
            points, want = {}, set()
            def bond(a, b):
                want.add(frozenset((a, b)))
            def shift(z):
                return tuple(sum(a*b[k] for a, b in zip(z, lattice))
                             for k in range(3))
            for z, letter in zip(cells, pattern):
                m, n = letter[0], int(letter[1])
                names = ['B']
                if m == 'D':
                    names.extend(['DA0', 'DA1', 'DS0', 'DS1'])
                    for i, j in product((0, 1), repeat=2):
                        bond((z, f'DA{i}'), (z, f'DS{j}'))
                else:
                    names.append(m+'A')
                for i, size in enumerate((n, dict(T=3, U=2).get(m, 1), 1, 1)):
                    dest = tuple((a-int(i == k)) % h
                                 for k, (a, h) in enumerate(zip(z, dims), 1))
                    base = ('DA0', 'DA1', 'DA1', 'DA0')[i] if m == 'D' else m+'A'
                    prev = z, base
                    for j in range(size):
                        atom = f'{m}{i}{size}{j}'
                        names.append(atom)
                        bond(prev, (z, atom))
                        prev = z, atom
                    bond(prev, (dest, 'B'))
                self.assertEqual(set(names), d.slot_names(letter))
                origin = shift(z)
                for a in names:
                    points[z, a] = tuple(x+y for x, y in zip(origin, p[a]))
            got = set()
            items = list(points.items())
            for q in product((-1, 0, 1), repeat=3):
                u, v, w = shift(tuple(t*h for t, h in zip(q, dims)))
                for j, (a, (x, y, z)) in enumerate(items):
                    for b, (i, k, l) in items[:j]:
                        dist = (x-i+u)**2+(y-k+v)**2+(z-l+w)**2
                        if 16*dist < (11*d.UNIT)**2:
                            pair = frozenset((a, b))
                            self.assertNotIn(pair, got)
                            got.add(pair)
            self.assertEqual(got, want)
            degree = Counter(u for e in got for u in e)
            for u, point in points.items():
                self.assertEqual(degree[u], 4 if u[1] == 'B' or 'A' in u[1] else 2)

    def test_reject_collision(self):
        for case in d.CASES:
            t, p = d.load(case)
            p['U043'] = p['U040']
            with self.assertRaises(AssertionError):
                d.check_pairs(t, p)

    def test_periods(self):
        balanced = dict(D6=194, R6=194, T3=265)
        scan = dict(D6=250, R5=123, R6=250, T3=127, U4=250)
        for weights, count, ge, u in [(balanced, 653, 1500, F(97, 1500)),
                                     (scan, 1000, 2250, F(1, 18))]:
            self.assertEqual(sum(weights.values()), count)
            m = d.composition(weights)
            self.assertEqual((m['Ge'], m['Se']), (ge, 4*ge))
            self.assertEqual(m['q'], F(347, 1000))
            self.assertEqual((m['U'], m['phi']), (u, u))
        self.assertEqual(d.composition(dict(D6=2, R6=2, T3=3))['q'], F(11, 32))
        self.assertEqual(d.composition(dict(D6=2, R5=1, R6=2, T3=1, U4=2))['q'],
                         F(25, 72))

    def test_scan_identity(self):
        for a, b, c in product((0, 4, 17), (0, 6, 22), (0, 5, 21)):
            weights = dict(D6=250, R4=a, R5=123-a+c, R6=250-c, R7=0,
                           U4=250-b, U5=b, T3=127)
            m = d.composition(weights)
            delta = b-a-c
            self.assertEqual(m['Se'], 9000+delta)
            for key, value in [('A', 1123+delta), ('B', 1746), ('C', 254),
                               ('U', 500-c), ('q', 3123+delta)]:
                self.assertEqual(m[key]*m['Se'], value)
            s = m['Se']
            self.assertEqual(4*m['Ge']-s+s*(m['U']-m['phi']), a-b)


if __name__ == '__main__':
    unittest.main()
