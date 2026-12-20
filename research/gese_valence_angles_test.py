"""Rebuild the rank checker and audit the angle, conflict and lift tests."""
import itertools
import math
from pathlib import Path
import random
import subprocess
import tempfile
import unittest

if __package__:
    from . import gese_valence_angles as va
else:
    import gese_valence_angles as va


class AngleCheck(unittest.TestCase):
    def test_local_solver_by_enumeration(self):
        r = random.Random(57)
        for n in range(1, 10):
            edges = list(itertools.combinations(range(n), 2))
            for _ in range(10):
                E = [ij for ij in edges if r.randrange(5) < 2]
                A = [0]*n
                for i, j in E:
                    A[i] |= 1 << j
                    A[j] |= 1 << i
                for price in (1, 3):
                    table = []
                    for U in range(1 << n):
                        inside = sum(bool(U >> i & 1 and U >> j & 1) for i, j in E)
                        table.append((inside, n-U.bit_count()))
                    independent = n-min(t for v, t in table if v == 0)
                    best = min(v+price*t for v, t in table)
                    options = {t for v, t in table if v+price*t == best}
                    self.assertEqual(va.component_value(A, price),
                                     (independent, best, sum(1 << t for t in options)))

    def test_angles_and_conflicts(self):
        for image in (False, True):
            for rad, max_edges, min_bad, centers in (
                    (2_900_000, 2820, 1309, 904), (2_950_000, 2822, 1299, 897),
                    (3_000_000, 2856, 1166, 801)):
                info = va.conflict_counts(image, rad)
                self.assertEqual((info['max_eligible'], info['min_defects'],
                                  info['min_bad_centers']), (max_edges, min_bad-image, centers))
            for radius, se, ge, kind in va.CASES:
                c, b, D, good, conflicts = va.template(image, radius, se, ge)
                for i, arms in D.items():
                    for j, k in itertools.combinations(arms, 2):
                        x, y = arms[j][0], arms[k][0]
                        angle = math.degrees(math.acos(va.gp.dot(x, y) /
                                                       (math.hypot(*x)*math.hypot(*y))))
                        lo, hi = ge if c.ge[i] else se
                        self.assertEqual((i, j, k) in good, lo <= angle <= hi)
                leaf, _ = va.leaf_shadow(b, D, good)
                if kind == 'demand':
                    via, _ = va.demand_shadow(b, D, good)
                    self.assertTrue(set(via) <= set(leaf))

    def test_unrolled_cycle(self):
        # A cycle can satisfy the ordinary two-core test but has < 6 per vertex.
        n = 12
        b = [(1, i, (i+1) % n, (0, 0, 0)) for i in range(n)]
        D = {i: [(i-1) % n, (i+1) % n] for i in range(n)}
        G = {(i, j, k) for i, v in D.items() for j, k in itertools.permutations(v)}
        self.assertEqual(va.leaf_shadow(b, D, G)[0], b)
        self.assertFalse(va.demand_shadow(b, D, G)[0])

    def test_ranks(self):
        src = Path(va.gp.__file__).with_suffix('.cpp')
        with tempfile.TemporaryDirectory() as d:
            exe = Path(d)/'rank'
            subprocess.run(['c++', '-std=c++17', '-O3', str(src), '-o', str(exe)],
                           check=True)
            for image in (False, True):
                n = [2238, 2252, 1764+2*image, 1266, 545, 447]
                r = [4730, 4764, 3666+2*image, 2727, 1175, 946]
                for k, args in enumerate(va.CASES):
                    data = va.check_shadow(exe, image, *args)
                    self.assertEqual((data['retained'], data['laurent_rank']), (n[k], r[k]))
                    self.assertEqual(bool(data['wraps']), k != 5)


if __name__ == '__main__':
    unittest.main()
