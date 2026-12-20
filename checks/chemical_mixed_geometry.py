"""Offline, standard-library cross-checks for the mixed diamond paths."""
import sys
import unittest
from fractions import Fraction as F
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import chemical_mixed_geometry as m, bath_diagnostics as bath


class MixedGeometry(unittest.TestCase):
    def test_metrics(self):
        for name, expected in zip(m.CASES, (6449, 6281, 6449)):
            out = m.verify(name)
            self.assertEqual(out['pairs'], expected)
            self.assertGreater(out['nonbond'], 3.1599)
            self.assertLess(out['bond'][1], 2.412)
            self.assertGreater(out['GeGe'], 4.10)
            self.assertLess(out['Se'][1], 126.51)
            self.assertGreater(out['Se'][0], 90.19)
            self.assertGreater(out['Ge'][0], 90.29)
            self.assertLess(out['Ge'][1], 126.51)

    def test_supercell_contacts(self):
        # Reconstruct a 2x2x2 torus with all allowed local choices mixed.
        # Compute bonds by direct squared distances, independently of
        # coexist(), check_pairs(), line(), move() and shift().
        cells = tuple(product(range(2), repeat=3))
        for name in m.CASES:
            d, basis, paths = m.load(name)
            atoms, expected = {}, set()
            for j, z in enumerate(cells):
                origin = tuple(sum(row[k]*t for row, t in zip(basis, z))
                               for k in range(3))
                def position(q):
                    return tuple(b+a for b, a in zip(origin, q))
                atoms[z, 'A'] = origin
                atoms[z, 'B'] = position(d[0])
                if name == 'lines':
                    a = (5, 1) if z[1] == z[2] else (2+j % 3, 3)
                else:
                    a = (2+j//2, 1+2*(j % 2))
                for direction, ell in enumerate(a+(1, 1)):
                    dest = tuple((t-int(direction == k)) % 2
                                 for k, t in enumerate(z, start=1))
                    route = [(z, 'A')]
                    for i, q in enumerate(paths[direction, ell]):
                        atom = (z, direction, i)
                        atoms[atom] = position(q)
                        route.append(atom)
                    route.append((dest, 'B'))
                    expected.update(frozenset(pair) for pair in zip(route, route[1:]))
            contacts = set()
            threshold = (m.UNIT*11//4)**2
            items = list(atoms.items())
            for shift in product((-2, 0, 2), repeat=3):
                a, b, c = (sum(row[k]*t for row, t in zip(basis, shift))
                           for k in range(3))
                for j, (v, (x, y, z)) in enumerate(items):
                    for w, (u, l, r) in items[:j]:
                        rr = (x-u+a)**2 + (y-l+b)**2 + (z-r+c)**2
                        if rr < threshold:
                            pair = frozenset((v, w))
                            self.assertNotIn(pair, contacts)
                            contacts.add(pair)
            self.assertEqual(contacts, expected)

    def test_corrupted_path_fails(self):
        d, t, paths = m.load()
        paths[1, 1] = (paths[2, 1][0],)
        with self.assertRaises(AssertionError):
            m.check_pairs('independent', d, t, paths)

    def test_obstruction(self):
        fraction, mean = m.obstruction()
        self.assertGreater(fraction, 0.308)
        self.assertGreater(mean, 3.939)
        lo, lo_relaxed = m.check_minorant()
        self.assertEqual((lo, lo_relaxed), (F('1.49628'), F('1.47756')))
        self.assertLess(m.upper(), F('1.253'))
        self.assertLess(m.upper(scale=F(3, 2)), lo_relaxed)
        self.assertLess(m.upper(B1=1), lo_relaxed)
        self.assertGreater(m.upper(B1=2), lo)

    def test_reciprocal(self):
        # Compare the rational enclosure with an independent floating
        # evaluation of the Fourier weights from the earlier Bath script.
        save = bath.A, bath.R0
        try:
            bath.A, bath.R0 = 3, 4.25
            value, _, envelope, low = bath.reciprocal(bath.read_data()['S4_GeGe'], 4)
        finally:
            bath.A, bath.R0 = save
        for x, y in zip((value, envelope, low), m.neutron()):
            self.assertAlmostEqual(x, y, places=11)

    def test_ring_window(self):
        save = bath.A, bath.R0, bath.DENSITY[4]
        try:
            bath.A, bath.R0, bath.DENSITY[4] = 2.5, 5.25, 0.03356
            value, _, envelope, low = bath.reciprocal(bath.read_data()['S4_GeGe'], 4)
        finally:
            bath.A, bath.R0, bath.DENSITY[4] = save
        for x, y in zip((value, envelope, low), m.neutron(ring=True)):
            self.assertAlmostEqual(x, y, places=11)
        for delta, upper in [('0', '.2721'), ('.05', '.3314'),
                             ('.10', '.4073'), ('.15', '.5042')]:
            a, b = m.ring_upper(F(delta))
            self.assertLess(a+b, F(upper))
            self.assertLess(F(upper), m.ring_lower())
        self.assertGreater(m.ring_lower(), F('.5601'))
        self.assertGreater(m.ring_lower(scale=F(3, 2)), F('.3357'))

    def test_ring_span_and_lift(self):
        # Independent residue and edge-role calculation from the six
        # ordered vertices A_y,B_y,A_{y+e1},B_{y+e1-e2},A_{y+e1-e2},B_{y-e2}.
        positions = ((0, -1, 5, -1), (-1, 1, 2, -1), (3, 4, -1, -1))
        rows = list(m.ring_rows())
        for t, c, i in product(range(2), range(3), range(4)):
            z = [c, 0, t]
            if i:
                z[i-1] -= 1
            b = 6+3*(z[2] % 2)+(z[0]-z[1]-z[2]//2) % 3
            row, kind = rows[12*t+4*c+i]
            self.assertEqual(row[:11], tuple((j == b)-(j == 3*t+c) for j in range(11)))
            self.assertEqual(row[11:], (z[0]-c, z[1], z[2]-t))
            q = positions[c][i]
            self.assertEqual(kind, 0 if q < 0 else 2 if q == 3 else 1 if q % 2 == 0 else 3)
        for spec in m.RING_SPANS:
            left, right, low, high = m.ring_span(spec)
            self.assertAlmostEqual(right-left, 0.001)
            self.assertLess(low, 10/.03359)
            self.assertGreater(high, 10/.03359)
        self.assertEqual(m.ring_shift(), F('.191'))


if __name__ == '__main__':
    unittest.main()
