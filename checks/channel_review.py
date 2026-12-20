"""Extra exact checks for the recovery field of theorem 72.

Use microcell coordinates in units of b; one segment has length 8.
Arbitrary deterministic gate placements below are probes of the pointwise
interpolation bounds, not simulated thermodynamic samples.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import unittest

CENTRE = Path(__file__).resolve().parents[1]/"research/data/spatial/matched_center.json"
ZERO = (0, 0, 0)


def clip(x):
    return min(F(1), max(F(0), x))


def shift(p, axis, dx):
    return tuple(x+(dx if i == axis else 0) for i, x in enumerate(p))


def place(axis, axial, u, v):
    p = [u, v]
    p.insert(axis, axial)
    return tuple(map(F, p))


def sparse(a):
    return {k: v for k, v in a.items() if v}


def gates(m):
    # The first edge opens. The other two include the end segments.
    return ((), (0,), (*range(4), *range(m-5, m)))


def ramp(x, m, gaps):
    return sum(clip((x-m-8*j-2)/4) for j in gaps)/len(gaps)


def profile(p, m):
    """All three axes, including pillars meeting from other coarse cells."""
    p = tuple(map(F, p))
    k = tuple((x+1)//(9*m) for x in p)
    v = tuple(clip((x-9*m*j-m-1)/(8*m-2)) for x, j in zip(p, k))
    w = defaultdict(F)
    for bits in product(range(2), repeat=3):
        c = F(1)
        for i, bit in enumerate(bits):
            c *= v[i] if bit else 1-v[i]
        w[tuple(j+d for j, d in zip(k, bits))] += c
    # The ring cutoff is one on [4.75m,5.75m]^3 and zero off [4m,6m]^3.
    r = tuple(x//(9*m) for x in p)
    dist = tuple(x-9*m*j for x, j in zip(p, r))
    chi_r = clip(min(min(x-4*m, 6*m-x) for x in dist)*4/m)
    if chi_r:
        for j in w:
            w[j] *= 1-chi_r
        w[r] += chi_r
    tapers = {}
    for i, gaps in enumerate(gates(m)):
        if not gaps:
            continue
        origin = tuple((x+(0 if l == i else m))//(9*m) for l, x in enumerate(p))
        x = tuple(y-9*m*j for y, j in zip(p, origin))
        transverse = max(max(-y, y-m) for l, y in enumerate(x) if l != i)
        chi = clip((F(m, 4)-transverse)/(F(m, 4)-1))
        if not chi:
            continue
        tapers[origin, i] = chi
        d = chi*(ramp(x[i], m, gaps)-clip((x[i]-m-1)/(8*m-2)))
        w[origin] -= d
        w[shift(origin, i, 1)] += d
    return sparse(w), tapers


class ChannelReview(unittest.TestCase):
    def test_copying_slot_velocities_fails(self):
        tab = json.loads(CENTRE.read_text())
        s = tab["scale"]
        ge = tab["xyz"][6]
        q = tuple(x-y for x, y in zip(tab["xyz"][242], ge))
        p = tuple(x-y for x, y in zip(tab["xyz"][380+tab["moved"].index(242)], ge))
        norm2 = sum(x*x for x in p)
        self.assertLess(16*norm2, (11*s)**2)
        # Unit infinitesimal rotation about x, evaluated at the old Q slot.
        bad = F(q[1]*p[2]-q[2]*p[1], norm2)
        self.assertLess(F("-7.66351"), bad)
        self.assertLess(bad, F("-7.66350"))
        self.assertEqual(p[1]*p[2]-p[2]*p[1], 0)

    def test_hubs_ring_boxes_and_incoming_edges(self):
        for m in (64, 576):
            for c in product((-1, m+1), repeat=3):
                self.assertEqual(profile(c, m)[0], {ZERO: 1})
            for c in product((5*m-1, 11*m//2+1), repeat=3):
                self.assertEqual(profile(c, m)[0], {ZERO: 1})
            for i, holes in enumerate(gates(m)):
                for j in sorted({0, 1, m//2, m-2, m-1}):
                    for x in map(F, (m+8*j+F(1, 2), m+8*j+4, m+8*j+7)):
                        y = F(9*m)-x
                        for axial in (x, -y):
                            lower = shift(ZERO, i, axial//(9*m))
                            z = shift(lower, i, 1)
                            t = (ramp(x, m, holes) if holes
                                 else clip((x-m-1)/(8*m-2)))
                            for u, v in ((-1, m+1), (m+1, m+1), (-1, -1)):
                                got, _ = profile(place(i, axial, u, v), m)
                                self.assertEqual(got, sparse({lower: 1-t, z: t}))

    def test_no_steep_term_leaks_to_another_edge(self):
        # Subtract the same-edge steep increment. A uniform O(1/m) remainder
        # must hold even when two transverse shoulders overlap near a hub.
        for m in (64, 576):
            for i in range(3):
                for x in (0, m, m+2, m+4, 9*m-4, 9*m-2, 9*m, 5*m):
                    for u, v in ((-2, m+4), (m+4, m+4), (0, 0), (5*m, 5*m)):
                        p = place(i, x, u, v)
                        q = tuple(y+F(1, 2) for y in p)
                        a, _ = profile(p, m)
                        b, chi = profile(q, m)
                        self.assertEqual(sum(a.values()), 1)
                        self.assertEqual(sum(b.values()), 1)
                        diff = defaultdict(F, b)
                        for z, value in a.items():
                            diff[z] -= value
                        for (z, j), value in chi.items():
                            dx = 9*m*z[j]
                            holes = gates(m)[j]
                            t = value*(ramp(q[j]-dx, m, holes)-ramp(p[j]-dx, m, holes))
                            diff[shift(z, j, 1)] -= t
                            diff[z] += t
                        self.assertLessEqual(sum(map(abs, diff.values()))*m, 48*F(1, 2))


    def test_integrated_gap_need_not_have_a_common_frequency(self):
        # Positive matrix spectra from the audit. This is a counterexample
        # to an inference from R2 alone, not an asserted atomistic model.
        def loss(x, r):
            return x*r/(x*x+r*r)
        for x in (F(1, 256), F(1, 16), F(1), F(16), F(256)):
            soft = loss(x, F(1, 16)), loss(x, F(16))
            hard = loss(x, F(1))/2
            self.assertGreater(min(soft), F(1, 4097))
            self.assertLessEqual(min(soft), F(64, 257)*hard)
        # arctan y <= y and pi>3 bound both tails of the soft spectra.
        self.assertGreater(F(1, 2)-F(2, 3)*(F(1, 16)+F(1, 4096)), F(45, 100))


if __name__ == "__main__":
    unittest.main()
