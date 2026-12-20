"""Independent rebuild, histogram checks and translated-switch smoke tests."""
from collections import Counter
from itertools import product
from pathlib import Path
import subprocess
import tempfile
import unittest

if __package__:
    from . import gese_valence_trico as vt
else:
    import gese_valence_trico as vt


class SwitchTests(unittest.TestCase):
    def test_switch_registry(self):
        P, N, J, L, full, half = vt.cases()
        for image in (False, True):
            c = vt.gp.antipas(image)
            gains = {(i, j): h for d, i, j, h in vt.gp.contacts(c, L)}
            # A switch is indexed by the copy of Ge 13. Check the physical
            # switches in an alternating supercell, not just repeated labels.
            sc = (2, 2, 4)
            def endpoint(i, z):
                return i, tuple(t % a for t, a in zip(z, sc))
            def site(z):
                values = []
                for k in (13, 885, 1307, 245, 1513, 1905):
                    s = z if k in (13, 885, 1513) else vt.gp.sub(z, (0, 0, 1))
                    values.append(endpoint(k-1, s))
                return values
            counts, pairs = Counter(), set()
            for z in product(*map(range, sc)):
                a, u, v, b, w, x = site(z)
                links = [(u, w), (v, x)] if sum(z) % 2 else [(u, v), (w, x)]
                for m, n in links+[(a, u), (a, v), (b, w), (b, x)]:
                    i, h = m
                    j, g = n
                    self.assertEqual(endpoint(j, vt.gp.add(h, gains[i, j])), n)
                    self.assertNotIn((m, n), pairs)
                    pairs.add((m, n))
                    counts.update([m, n])
            self.assertEqual(len(counts), 6*16)
            self.assertEqual(set(counts.values()), {2})

    def test_two_boxes(self):
        src = Path(vt.gp.__file__).with_suffix('.cpp')
        with tempfile.TemporaryDirectory() as d:
            exe = Path(d)/'solver'
            subprocess.run(['c++', '-std=c++17', '-O3', str(src), '-o', str(exe)],
                           check=True)
            for image in (False, True):
                ans = vt.run(exe, image)
                self.assertEqual(len(ans['trico']), 16)
                self.assertEqual(ans['positive']['rank'], 2508)
                self.assertEqual(ans['positive']['supported'], 508)
                self.assertEqual(ans['sheet']['rank'], 2484)
                self.assertEqual(ans['sheet']['supported'], 503)
                self.assertEqual(ans['maximum']['covered'], 2886)
                for ext, row in enumerate(ans['readings']):
                    P, N, L = (row[k] for k in ('positive', 'negative', 'sheet'))
                    self.assertEqual([P['q'], N['q'], L['q']], [4, 1, 3])
                    self.assertEqual(N['pinned'], 0)
                    self.assertEqual(P['pinned'], [418, 423][ext])
                    self.assertEqual(P['contacts'], [508, 3070][ext])
                    self.assertEqual(P['max_sq'], 10556538452100)
                    self.assertEqual(P['Ge'], N['Ge'])
                    self.assertEqual(P['Se'], N['Se'])
                    self.assertEqual(P['bad_center_angles']['60'][1], [150, 718][ext]-image)
                    self.assertEqual(N['bad_center_angles']['60'][1], [152, 720][ext]-image)
                    self.assertEqual(P['r0'], [1251, 6842][ext])
                    self.assertEqual(N['r0'], [1249, 6840][ext])
                    self.assertEqual(L['r0'], [1239, 6828][ext])


if __name__ == '__main__':
    unittest.main()
