"""Run from the project root with python3 -B checks/threed_mix.py -v."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import threed_mix as t


PRIMES = (t.P,)
if __name__ == "__main__" and "--second" in sys.argv:
    sys.argv.remove("--second")
    PRIMES += (1000033,)


class IndependentMixtureTests(unittest.TestCase):
    def test_geometry(self):
        self.assertEqual(t.P, 1000003)
        for prime in PRIMES:
            self.assertTrue(all(prime % j for j in range(2, 1001)))
        self.assertEqual(t.independent_geometry(), (113664, 5382378070566, 5760638350676,
                                                    8496761796786))
        self.assertEqual(t.m.verify_bodies(), [(3, 71), (13, 69), (42, 66)])
        self.assertEqual(t.m.verify_geometry(), t.independent_geometry())

    def test_compact_right_inverse(self):
        for prime in PRIMES:
            self.assertEqual(t.patch_rank(t.BASE, prime), (21006, 20984, 20984))

    def test_rigid_patches(self):
        for prime in PRIMES:
            self.assertEqual(t.patch_rank(t.LONG, prime), (35598, 35608, 35592))
            self.assertEqual(t.patch_rank(t.SHORT, prime), (3474, 3480, 3468))

    def test_supports(self):
        U = t.soft_set()
        self.assertEqual(len(U), 3501)
        self.assertEqual(t.initial_inputs(U), {(1, 1, 1), (1, 1, 2), (1, 2, 1),
                                               (2, 1, 1), (2, 2, 1)})
        for code, target in ((t.LONG, (234, 1504, 221, 2142)), (t.SHORT, (199, 1266, 36, 364))):
            low = t.low_free(code, U)
            high = t.high_stencil(code)
            self.assertEqual((len(low), t.degree(low), len(high), t.degree(high, True)), target)
            limits = (902, 1258) if code == t.LONG else (758, 210)
            self.assertEqual((t.path_bound(low), t.path_bound(high, True)), limits)
            for w in t.ACTIVE[code]:
                self.assertTrue(t.event_ends(code, w))


if __name__ == "__main__":
    unittest.main()
