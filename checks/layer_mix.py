"""Replay the finite, integer witnesses in research/LAYER_MIX.md."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import layer_mix as m


class MixedLayerTests(unittest.TestCase):
    def test_geometry(self):
        self.assertTrue(m.P == 1000003 and all(m.P % j for j in range(2, 1001)))
        self.assertEqual(m.verify_geometry(), (113664, 5382378070566, 5760638350676,
                                                8496761796786))
        self.assertEqual(m.verify_bodies(), [(3, 71), (13, 69), (42, 66)])
        self.assertEqual(m.OWNS[252], (252, 0))
        self.assertEqual(m.OWNS[105], (252, 1))
        self.assertEqual(m.OWNS[101], (252, 1))

    def test_free_sets(self):
        self.assertEqual(m.soft_exclusions(),
                         [(-2, 252), (-1, 126), (-1, 146), (-1, 252), (-1, 366),
                          (0, 117), (0, 126), (0, 146), (0, 252), (0, 366)])
        for n, w, expected in ((1, None, (594, 594, 594)), (2, None, (912, 909, 909)),
                               (3, 126, (1233, 1232, 1232)), (3, 146, (1230, 1229, 1228))):
            t, _, rows = m.soft_matrix(n, w)
            self.assertEqual((t, len(rows), m.rank(rows)), expected)
        self.assertEqual(m.short_plane(), (36, 35, 33, 35))

    def test_stress_patches(self):
        cases = {
            "l2": (123, 467, 1576, 1398, 1399),
            "l3": (202, 787, 2648, 2358, 2361),
            "l5a": (199, 775, 2606, 2322, 2323),
            "l5b": (198, 767, 2581, 2298, 2299),
            "l6": (201, 784, 2636, 2349, 2351),
            "s1": (45, 152, 523, 453, 454),
            "s2": (119, 444, 1506, 1329, 1332),
        }
        z = {}
        for label, dims in cases.items():
            actual, z[label] = m.hard_test(label)
            self.assertEqual(actual, dims)
        self.assertEqual(m.hard_test("s2", 0)[0], cases["s2"])
        for label in ("l2", "l6", "s1"):
            self.assertTrue(all(z[label][0]))  # yy, zz and yz tested separately.
        self.assertEqual(m.determinant(z["l2"]), 207868)
        self.assertEqual(m.determinant(z["s1"]), 689583)
        self.assertEqual(m.determinant([z[k][0] for k in ("l2", "l5a", "l5b")]), 621206)

    def test_clusters(self):
        self.assertEqual(m.verify_clusters(), ((3, 30, 298, 2961), (10, 12, 12)))


if __name__ == "__main__":
    unittest.main()
