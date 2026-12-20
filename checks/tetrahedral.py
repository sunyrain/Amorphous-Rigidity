"""Checks for the tetrahedral glass-network construction in TETRAHEDRAL.md.

Finite local computations only.  A unit in integer coordinates is sqrt(3).
No statistical simulations or claims about a particular sample are used.
"""
import itertools as it
import math
import random
import unittest
from fractions import Fraction as Q
from collections import Counter

try:
    from .selenium import Molecule, diff, axes
    from .chain_observables import cross, dot
    from .chain_energy import add, mul, rank
except ImportError:
    from selenium import Molecule, diff, axes
    from chain_observables import cross, dot
    from chain_energy import add, mul, rank


U = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
DIRECTIONS = [(0, 1), (2, 3), (1, 0), (3, 2)]
ZERO = (0, 0, 0)


def ge_edges(n):
    for s in range(n):
        for i in range(4):
            yield 4*s+i, 4*s+(i+1) % 4
        for i in range(2):
            yield 4*s+i, 4*((s+1) % n)+i+2


def long_paths(a, b):
    for i, j, k in it.permutations(range(4), 3):
        if a != i and k != b:
            yield [U[a], mul(-1, U[i]), U[j], mul(-1, U[k]), U[i],
                   mul(-1, U[j]), U[k], mul(-1, U[b])]


def norm(v):
    return math.sqrt(dot(v, v))


def unit(v):
    return mul(1/norm(v), v)


def points_along(steps):
    path = [ZERO]
    for step in steps:
        path.append(add(path[-1], mul(1/math.sqrt(3), step)))
    return path


def on_circle(a, b, y):
    axis = unit(diff(a, b))
    centre = mul(.5, add(a, b))
    d = diff(y, centre)
    r = math.sqrt(1-.25*math.dist(a, b)**2)
    return add(centre, mul(r, unit(diff(d, mul(dot(d, axis), axis)))))


def bent_path(steps, rng):
    """Distinct slightly perturbed end Ge. Close the last two unit edges exactly."""
    base = points_along(steps)
    def jitter():
        return tuple(rng.uniform(-.0003, .0003) for _ in range(3))
    seq = [add(base[0], jitter())]
    end = add(base[-1], jitter())
    for d in steps[:-2]:
        seq.append(add(seq[-1], unit(add(d, jitter()))))
    return seq + [on_circle(seq[-1], end, add(base[-2], jitter())), end]


def rotated(p, axis, theta):
    c, s = math.cos(theta), math.sin(theta)
    return add(add(mul(c, p), mul(s, cross(axis, p))),
               mul((1-c)*dot(p, axis), axis))


class TetrahedralChecks(unittest.TestCase):
    def test_layer_types_and_edge_connectivity(self):
        for n in (1, 2, 3, 4, 5, 8):
            edges = list(ge_edges(n))
            self.assertEqual(len(edges), 6*n)
            near = [[] for _ in range(4*n)]
            for x, y in edges:
                near[x].append(y % 4)
                near[y].append(x % 4)
            for x, nb in enumerate(near):
                self.assertEqual(sorted(nb+[x % 4]), list(range(4)))
            for gone in it.combinations(range(len(edges)), 2):
                seen = {0}
                while True:
                    old = len(seen)
                    for i, (x, y) in enumerate(edges):
                        if i not in gone and (x in seen or y in seen):
                            seen.update((x, y))
                    if len(seen) == old:
                        break
                self.assertEqual(len(seen), 4*n)

    def test_generic_internal_rank(self):
        for n in (1, 2, 3, 4, 8, 12):
            h = Molecule()
            h.ng = 4*n
            h.chains = [(a, b, 1) for a, b in ge_edges(n)]
            total, rows, r, _, _ = h.measures()
            self.assertEqual((total, rows, r), (10*n, 30*n, 30*n-6))

    def test_ideal_tetrahedra_and_loops(self):
        for a, b in it.product(range(4), repeat=2):
            self.assertEqual(dot(U[a], U[b]), 3 if a == b else -1)
            walks = list(long_paths(a, b))
            self.assertTrue(walks)
            if a != b:
                walks.append([U[a], mul(-1, U[b])])
            for steps in walks:
                self.assertTrue(all(dot(d, d) == 3 for d in steps))
                self.assertTrue(all(dot(c, d) == 1 for c, d in zip(steps, steps[1:])))
                self.assertEqual(tuple(map(sum, zip(*steps))), diff(U[a], U[b]))
                offset = add(steps[-2], steps[-1])
                self.assertEqual(dot(offset, offset), 8)
                if len(steps) == 8:
                    self.assertEqual(tuple(map(sum, zip(*steps[1:-1]))), ZERO)

    def test_local_unit_circle_construction(self):
        rng = random.Random(849712)
        for a, b in it.product(range(4), repeat=2):
            walks = list(long_paths(a, b))
            if a != b:
                walks.append([U[a], mul(-1, U[b])])
            for steps in walks:
                path = bent_path(steps, rng)
                for c, d in zip(path, path[1:]):
                    self.assertAlmostEqual(math.dist(c, d), 1., delta=2e-14)
                for c, d, e in zip(path, path[1:], path[2:]):
                    self.assertAlmostEqual(dot(diff(c, d), diff(e, d)), -1/3, delta=.007)
                for i, j in it.combinations(range(len(path)), 2):
                    distance = math.dist(path[i], path[j])
                    self.assertGreater(distance, 1e-9)
                    if j > i+1:
                        self.assertGreater(abs(distance-1), 1e-10)

    def test_bridge_axis_certificate(self):
        h = (1, 0, 0)
        both = axes([ZERO, (0, 1, 0), h]) + axes([ZERO, (0, 0, 1), h])
        self.assertEqual(rank(both), 4)
        rng = random.Random(196)
        path = [tuple(rng.randrange(-9, 10) for _ in range(3)) for _ in range(9)]
        self.assertEqual(rank(axes(path)), 6)
        self.assertEqual(len(axes(path))-rank(axes(path)), 2)

    def test_rotating_frames_and_sockets(self):
        self.assertTrue(all(pair[1] != nxt[0] for pair, nxt in
                            zip(DIRECTIONS, DIRECTIONS[1:]+DIRECTIONS[:1])))
        for i, u in enumerate(U):
            x, y, z = u
            self.assertEqual((x, -z, -y), U[(1, 0, 2, 3)[i]])
        for J in (8, 32, 128):
            for theta in (.07, math.pi/2, math.pi):
                axis = unit((2, 3, -1))
                seq = DIRECTIONS*(J//4)
                vectors = [mul(2/math.sqrt(3), diff(U[a], U[b])) for a, b in seq]
                steps = [rotated(u, axis, theta*i/J) for i, u in enumerate(vectors)]
                tot = tuple(map(sum, zip(*steps)))
                self.assertLessEqual(norm(tot), 6*math.pi)
                dest = mul(3, unit((1, -8, 2)))
                shift = mul(1/J, diff(dest, tot))
                base = ZERO
                for i, ((a, b), step) in enumerate(zip(seq, steps)):
                    p = add(base, mul(2, rotated(unit(U[a]), axis, theta*i/J)))
                    base = add(base, add(step, shift))
                    q = add(base, mul(2, rotated(unit(U[b]), axis, theta*(i+1)/J)))
                    self.assertLessEqual(math.dist(p, q), (3+8*math.pi)/J)
                self.assertLess(norm(diff(base, dest)), 1e-12)

    def test_composition_from_counting_all_sockets(self):
        edges = [(0, 1), (1, 3), (0, 1), (2, 1), (2, 3), (0, 3)]
        degree = Counter(v for xy in edges for v in xy)
        e = len(edges)
        for J in (8, 12, 20):
            n_layers = sum(4*d for d in degree.values()) + e*4*(J-1)
            ge = 4*n_layers
            sockets = ge
            used = 2*4*J*e
            self.assertGreaterEqual(sockets, used)
            for active, extra in it.product(range(e+1), (0, e, (J-1)*e)):
                cut = 4*(e-active)
                long = (sockets-used)//2 + cut + 2*((J-1)*e-extra)
                short = sockets//2-long
                self.assertEqual(short, 2*(J-1)*e+2*extra+4*active)
                self.assertEqual(ge, 16*(J+1)*e)
                self.assertEqual(6*n_layers + 7*long + short, 80*(J+1)*e-6*short)
            for a in (0, Q(1, 5), e//2, e):
                zeta = (Q(8, 3)*(J+1)-Q(4*a, e))/(2*(J-1))-1
                self.assertTrue(0 < zeta < 1)
                short = (J-1)*(2+2*zeta)*e+4*a
                self.assertEqual(ge/(96*(J+1)*e-6*short), Q(1, 5))

    def test_anchors_and_cap(self):
        def primitive(h):
            return h-h**3/3
        cap = (primitive(Q(1))-primitive(Q(1, 2)))/(primitive(Q(1))-primitive(Q(-1)))
        self.assertEqual(cap, Q(5, 32))
        for lo, hi in ((False, False), (False, True), (True, True)):
            for odd in (0, 1):
                west, east = [True, lo], [hi, lo]
                thru = any(west[i] and east[i ^ odd] for i in range(2))
                self.assertEqual(thru, lo if odd else hi)
                self.assertEqual(sum(west+east), 1+hi+2*lo)


if __name__ == "__main__":
    unittest.main()
