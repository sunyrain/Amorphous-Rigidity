"""Offline tests, including an independent small-matrix elimination."""
import csv
from gzip import decompress
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import random
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from research import gese_partition as g


def prime_rank(rows, n):
    a = [[dict(r).get(j, 0) for j in range(n)] for r in rows]
    p = 0
    for j in reversed(range(n)):
        k = next((i for i in range(p, len(a)) if a[i][j]), None)
        if k is None:
            continue
        a[k], a[p] = a[p], a[k]
        for i in range(p+1, len(a)):
            v = a[i][j]*pow(a[p][j], -1, g.P)
            a[i] = [(u-v*z) % g.P for u, z in zip(a[i], a[p])]
        p += 1
    return p


class Structure(unittest.TestCase):
    def test_files(self):
        wpd = decompress((g.DATA/'GeSe4.wpd.gz').read_bytes())
        self.assertEqual(sha256(wpd).hexdigest(),
                         '083e73571c1f6c2954031d89a118b56414295f2ad090bb44fb3f6623e5d16abf')
        self.assertIn(b'Simulation box lengths (A): 45.042, 45.016, 45.028', wpd)
        archive = g.DATA/'traj.zip'
        self.assertEqual(sha256(archive.read_bytes()).hexdigest(),
                         'b9efa97775c9e845dc7f651a1c20f77173442d5e4b8183b56997a6c2a251ad5d')
        with ZipFile(archive) as z:
            cells = []
            for tag in ('40Se60', '50Se50', '60Se40'):
                raw = z.read(f'traj/traj_Ge{tag}.pdb')
                self.assertTrue(raw.startswith(b'CRYST1'))
                self.assertNotIn(b'CONECT', raw)
                cells.append(sum(bool(t.strip()) for t in raw.split(b'\n', 1)[1].split(b'END')))
        self.assertEqual(cells, [19, 15, 38])

    def test_integer_periodic_bins(self):
        rng = random.Random(1809)
        box = (250, 290, 310)
        x = [tuple(rng.randrange(m) for m in box) for _ in range(60)]
        cell = g.Cell('test', 1, 1, box, x, [False]*len(x))
        got = g.contacts(cell, 48)
        want = []
        for i, j in combinations(range(len(x)), 2):
            for h in product(range(-1, 2), repeat=3):
                d2 = sum((q-p+s*L)**2 for p, q, s, L in zip(x[i], x[j], h, box))
                if d2 <= 48**2:
                    want.append((d2, i, j, h))
        self.assertEqual(got, sorted(want))

    def test_control(self):
        with (g.DATA/'md.csv').open() as fp:
            rows = list(csv.DictReader(fp))
        self.assertEqual(len(rows), 72)
        self.assertEqual([int(a['frame']) for a in rows[:19] if int(a['stars'])],
                         [1, 3, 8, 13, 14])
        self.assertEqual([int(a['atoms']) > 0 for a in rows[19:]], [True]*15+[False]*38)
        for a in rows:
            n, z, n0, n1 = (int(a[k]) for k in ('n', 'blocks', 'isolated', 'leaves'))
            rho = 6*(n-z)+5*int(a['cross'])
            self.assertEqual(rho, int(a['rho']))
            self.assertEqual(rho-3*n+3*n0+n1, int(a['r']))

    def test_lattice(self):
        a = [(1, 1, 0), (1, -1, 0), (0, 0, 1)]
        self.assertFalse(g.spans_lattice(a))
        self.assertTrue(g.spans_lattice(a+[(3, 0, 0)]))


@unittest.skipUnless(shutil.which('c++'), 'rebuilding sparse lower bounds requires C++17')
class Solver(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = TemporaryDirectory()
        cls.exe = Path(cls.tmp.name)/'rank'
        subprocess.run(['c++', '-O2', '-std=c++17', str(ROOT/'research/gese_partition.cpp'),
                        '-o', str(cls.exe)], check=True)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_small(self):
        rng = random.Random(59)
        for m, n in [(31, 29), (47, 41), (13, 23), (30, 30)]:
            rows = [[(j, rng.randrange(1, g.P)) for j in range(n)
                     if rng.random() < .18] for _ in range(m)]
            rows += rows[:4]
            rk, _ = g.solve(self.exe, n, rows)
            self.assertEqual(rk, prime_rank(rows, n))

    def test_transition(self):
        cell = g.antipas()
        pairs = g.contacts(cell, 2900000)
        a = g.certify(self.exe, cell, pairs[:3508])
        b = g.certify(self.exe, cell, pairs[:3509])
        self.assertEqual((a.rank, a.twist, len(a.pinned)), (7677, 15390, 0))
        self.assertEqual((b.rank, b.twist, len(b.pinned), len(b.locked)), (7678, 15391, 808, 1037))
        st, _ = g.stars_bars(cell, pairs[:3508])
        self.assertEqual((pairs[3508][1:3], len(st[38]), len(st[1495])), ((38, 1495), 4, 3))
        actual = g.crossing(self.exe, cell, pairs[:3509], a, b)
        expected = json.loads((g.DATA/'crossing.json').read_text())[0]
        self.assertEqual(actual, expected)
        self.assertEqual(actual['forced'], 576)
        self.assertEqual(actual['support'], 74)
        self.assertEqual(actual['stresses'], 4)


if __name__ == '__main__':
    unittest.main()
