"""Run from the project root with python3 -B research/gese_valence_positive_test.py."""
import subprocess
import tempfile
import unittest
from pathlib import Path

if __package__:
    from . import gese_valence_positive as vp
    from . import gese_valence_positive_iid as iid
else:
    import gese_valence_positive as vp
    import gese_valence_positive_iid as iid


class Contacts(unittest.TestCase):
    def test_fixed_pairs(self):
        [(_, p, L, _)] = list(vp.parse())
        q = vp.exchanged(p)
        self.assertEqual(len(vp.as_pairs(p) ^ vp.as_pairs(q)), 4)
        for image in (False, True):
            a, b = [vp.build(z, L, image)[-1] for z in (p, q)]
            for field in ('active', 'chains', 'Ge_degrees', 'edges', 'last_sq',
                          'last_id', 'omitted_275', 'extra_275'):
                self.assertEqual(a[field], b[field])
            self.assertEqual(a['chains'], [349, 169, 43, 9])
            self.assertEqual(a['Ge_degrees'], [14, 108, 197])
            self.assertEqual((a['active'], a['edges']), (1171, 1422))
            self.assertEqual(a['last_sq'], 11104896778765 if image else 11104741730789)
            self.assertEqual(a['last_id'], [344, 2213] if image else [1273, 2863])
        self.assertRaises(AssertionError, vp.build, p, L-1, True)
        self.assertRaises(AssertionError, vp.build, p+[p[0]], L)

    def test_caps(self):
        [(_, p, L, _)] = list(vp.parse())
        for image in (False, True):
            a = vp.cover_bound(p, L, image)
            self.assertEqual(a, vp.cover_bound(vp.exchanged(p), L, image))
            self.assertEqual(a['max_add'], 1631)
            self.assertEqual(a['max_total'], 3053)
            self.assertEqual(a['max_active'], 2865)
            self.assertEqual(a['isolated'], 130)
            self.assertEqual(sum(t % 2 for _, t in a['half']), 3)

    def test_ranks(self):
        expected = {'plus': (3510, 3516, 3513, 1171),
                    'minus': (3509, 3510, 3510, 0),
                    'plus_extended': (6882, 6888, 6885, 1171),
                    'minus_extended': (6881, 6882, 6882, 0)}
        with tempfile.TemporaryDirectory() as folder:
            solver = Path(folder)/'solver'
            subprocess.run(['c++', '-O3', '-std=c++17',
                            str(Path(vp.gp.__file__).with_suffix('.cpp')),
                            '-o', str(solver)], check=True)
            for image in (False, True):
                series = iid.run(solver, image)
                self.assertEqual(series['vertices'], 737)
                self.assertEqual(series['hinges'], 884)
                self.assertEqual(series['extra'], [368, 227, 7966])
                self.assertEqual(series['high']['anchor_paths'], [34, 47, 42])
                self.assertEqual(series['tolls'], [2, 4, 5, 5, 5, 6, 6])
                result = vp.run_pair(solver, image)
                self.assertTrue(all(result['loads']))
                self.assertEqual(result['core']['support'], 1422)
                self.assertEqual(result['junction']['triangle'], 60)
                self.assertEqual(result['junction']['projected'], 9)
                for name, truth in expected.items():
                    row = result['response'][name]
                    self.assertEqual(tuple(row[t] for t in ('rank0', 'rank6', 'rank', 'pin')), truth)
                    if name.endswith('_extended'):
                        self.assertEqual(row['Ge'], [3, 19, 79, 134, 365])
                        self.assertEqual(row['Se'], [132, 469, 1799])


if __name__ == '__main__':
    unittest.main()
