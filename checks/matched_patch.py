"""Finite patches for the matched 20% pair. No floating point rank tests."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import matched_patch as mp


SOURCES = ("center",)
if __name__ == "__main__" and "--rounded" in sys.argv:
    sys.argv.remove("--rounded")
    SOURCES += ("rounded",)


class MatchedPatchTests(unittest.TestCase):
    def test_core(self):
        self.assertTrue(mp.t.P == 1000003 and all(mp.t.P % i for i in range(2, 1001)))
        for source in SOURCES:
            self.assertEqual(mp.mixed_cores(source), ((132, 390), (135, 399), (135, 399), (138, 408)))

    def test_hard(self):
        for source in SOURCES:
            self.assertEqual(mp.patch_rank(mp.P, source),
                             ((138, 408, 69, 213), (38616, 38624, 38610)))

    def test_soft(self):
        for source in SOURCES:
            self.assertEqual(mp.patch_rank(mp.Q, source),
                             ((132, 390, 69, 207), (21006, 20984, 20984)))

    def test_supports(self):
        self.assertEqual(mp.read_sets(), {
            "D": (5, ((1, 2), (1, 2), (1, 2))),
            "H": (199, ((-2, 3), (-2, 3), (-3, 2))),
            "K": (397, ((-1, 5), (-1, 7), (0, 6))),
            "Q": (241, ((-2, 4), (-1, 4), (-1, 5))),
            "P": (432, ((-1, 5), (-1, 7), (0, 6))),
        })


if __name__ == "__main__":
    unittest.main()
