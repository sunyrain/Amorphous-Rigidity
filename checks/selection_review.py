"""Independent finite checks for 79 and 79A–C. Uses only archived integers."""
import json
import unittest
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import isqrt, prod
from pathlib import Path
from random import Random

PATH = Path(__file__).resolve().parents[1] / "research/data/spatial/composition_onset_series.json"
DATA = json.loads(PATH.read_text())
R, L = DATA["R"], DATA["L"]
GE = tuple(range(76)) + tuple(range(190, 250, 5))
O = (0, 0, 0)
UP = (0, 0, 1)
DOWN = (0, 0, -1)
TARGETS = (22271000, 23005000, 40035000)
Q0, Q1 = F(1, 6), F(3, 8)


def shift(i, v):
    return tuple(x + L*y for x, y in zip(R[i], v))


def d2(x, y):
    return sum((a-b)**2 for a, b in zip(x, y))


def near(x, y, r, t):
    return (r-t)**2 <= d2(x, y) <= (r+t)**2


def step(axis, j=1):
    return tuple(j if axis == i else 0 for i in range(3))


def images(x, slot, upper):
    """Fold each difference first, then enumerate around the nearest image."""
    g0 = [(a-b+L//2)//L for a, b in zip(x, R[slot])]
    width = (2*upper + L)//(2*L)
    for h in product(range(-width, width+1), repeat=3):
        g = tuple(a+b for a, b in zip(g0, h))
        p = shift(slot, g)
        if d2(x, p) <= upper**2:
            yield g, p


def readable(axis, direct, side, u=O):
    pts = []
    for code in (direct, side):
        j = 4*axis + code
        b = 190 + 5*j
        for slot in (b, b+3, b+4, 388+2*j, 389+2*j):
            pts.append(shift(slot, u))
    return pts


def required(groups):
    d = {(i, j): min(d2(a, b) for a in groups[i] for b in groups[j])
         for i, j in combinations(range(len(groups)), 2)}
    # Allow an empty second ball. Each group is assigned to one ball seeing it.
    two = min(max(v for (i, j), v in d.items() if c[i] == c[j])
              for c in product((0, 1), repeat=len(groups)))
    return max(d.values()), two


def weights(k):
    z = [0, 1] + [14*j*j for j in range(1, k+1)]
    w = [F((-1)**(k+1)*prod(z[1:]), prod(x-y for y in z if y != x)) for x in z]
    return z, w, sum(w[::2])


def interpolation(k, u):
    z, w, total = weights(k)
    return [(x, max(0, -a)/total + u*a) for x, a in zip(z, w)]


def falling(n, k):
    return prod(n-i for i in range(k))


def word_prob(law, n, length, zeros):
    return sum(p*falling(z, zeros)*falling(n-z, length-zeros) for z, p in law) / falling(n, length)


def cycles(edges):
    parent = {}

    def root(v):
        while v != parent.setdefault(v, v):
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v

    b = 0
    for x, y in edges:
        a, c = root(x), root(y)
        if a == c:
            b += 1
        else:
            parent[c] = a
    return b


def segment(x, axis, count, period):
    for j in range(count):
        a = tuple((v+t) % period for v, t in zip(x, step(axis, j)))
        b = tuple((v+t) % period for v, t in zip(x, step(axis, j+1)))
        yield a, b


class IndependentReview(unittest.TestCase):
    def test_old_triangle_and_new_first_pair(self):
        self.assertEqual(L, 22448700)
        self.assertEqual(len(GE), 88)
        marks = [[], [], []]
        one = []
        for i in GE:
            for j in GE:
                for g, y in images(R[i], j, TARGETS[-1] + 29500):
                    if near(R[i], y, 19977181, 100):
                        one.append((i, j, g))
                    for r, bucket in zip(TARGETS, marks):
                        if near(R[i], y, r, 29500):
                            bucket.append((i, j, g))
        self.assertEqual(set(one), {(235, 245, DOWN), (245, 235, UP)})
        self.assertEqual(list(map(len, marks)), [272, 234, 740])
        triples = []
        for i, j, u in marks[0]:
            for ii, s, v in marks[1]:
                if i == ii and near(shift(j, u), shift(s, v), TARGETS[2], 29500):
                    triples.append((j, i, s, u, v))
        self.assertEqual(triples, [(245, 230, 235, DOWN, UP)])
        x, y, z = shift(245, DOWN), R[230], shift(235, UP)
        self.assertEqual((d2(x, y), d2(y, z), d2(x, z)),
                         (496005912227160, 529244713204997, 1602809190958573))
        for (a, b), r in zip(((x, y), (y, z), (x, z)), TARGETS):
            self.assertTrue(near(a, b, r, 400))

    def test_all_anchor_types(self):
        # Triangle order (p2, p1, p0). The reversed equal-slot copy
        # requires two adjacent terminal 235s and is chemically impossible.
        targets = {
            (230, 230): (22448700, 23005319, 44611857),
            (230, 245): (31788509, 19977181, 44611857),
            (245, 230): (22271190, 23005319, 40035099),
            (245, 245): (22448700, 19977181, 40035099),
        }
        found = {pair: set() for pair in targets}
        radii = {r for a, b, _ in targets.values() for r in (a, b)}
        for i in GE:
            buckets = {d: [] for d in radii}
            for j in GE:
                for g, y in images(R[i], j, max(radii) + 16000):
                    s = d2(R[i], y)
                    for d in radii:
                        if (d-16000)**2 <= s <= (d+16000)**2:
                            buckets[d].append((j, g, y))
            for pair, (a, b, c) in targets.items():
                for j, u, p in buckets[a]:
                    for l, v, q in buckets[b]:
                        if near(p, q, c, 16000):
                            found[pair].add((j, i, l, u, v))
        for (a, b), radii in targets.items():
            expected = {(a, b, 235, DOWN, UP)}
            if a == b:
                expected.add((235, 235, a, UP, DOWN))
            self.assertEqual(found[a, b], expected)
            x, y, z = shift(a, DOWN), R[b], shift(235, UP)
            for (u, v), r in zip(((x, y), (y, z), (x, z)), radii):
                self.assertTrue(near(u, v, r, 1))

    def test_eight_continuations(self):
        # Two prescribed distances suffice to extend by one true Ge, if present.
        for a, b, c in product((230, 245), repeat=3):
            x, y, z = shift(a, DOWN), R[b], shift(c, UP)
            d, f = isqrt(d2(x, y)), isqrt(d2(x, z))
            self.assertLessEqual(max(d, f), 52721849)
            found = [(j, g) for j in GE for g, p in images(y, j, d+100000)
                     if near(y, p, d, 100000) and near(z, p, f, 100000)]
            self.assertEqual(found, [(a, DOWN)])

    def test_old_visibility_and_signed_count(self):
        groups = []
        for i, choices in enumerate(([(0, 2), (0, 3), (0, 3)],
                                     [(0, 2), (0, 3), (0, 3)],
                                     [(0, 3), (0, 3), (1, 3)])):
            groups.append([readable(i, *c, step(i, j)) for j, c in enumerate(choices)])
            value = 0
            for bits in product((0, 1), repeat=3):
                points = [shift(190+5*(4*i+c[1-v]), step(i, j))
                          for j, (c, v) in enumerate(zip(choices, bits))]
                d = sorted(d2(x, y) for x, y in combinations(points, 2))[1]
                self.assertTrue(d < 23500000**2 or d > 28500000**2)
                value += prod(2*a-1 for a in bits)*(d < 26000000**2)
            self.assertEqual(value, (1, 1, 0)[i])
        groups.append([readable(0, 1, 3, (1, 1, 0)), readable(1, 1, 3, (2, 1, 0)),
                       readable(1, 0, 2, (1, 1, 0)), readable(0, 0, 2, (1, 2, 0))])
        one, two = map(min, zip(*(required(s) for s in groups)))
        self.assertTrue(24092513**2 < one < 24092514**2)
        self.assertTrue(14936594**2 < two < 14936595**2)

    def test_new_visibility(self):
        for i in range(3):
            pts = readable(i, 0, 3)
            for direct in range(1 + int(i == 2)):
                after = readable(i, direct, 3, step(i))
                self.assertGreater(min(d2(a, b) for a in pts for b in after), 16960000**2)
            if i == 2:
                pts += readable(i, 1, 3)
            span = max(a[i] for a in pts) - min(a[i] for a in pts)
            self.assertLess(span, 9720000)
        both = readable(0, 0, 3) + readable(1, 0, 3)
        self.assertLess(max(max(a)-min(a) for a in zip(*both)), 21770000)

    def test_arbitrary_spacing(self):
        self.assertEqual(L % 2, 0)
        for a, residue, gap in [(230, 43564397, 4807), (245, 26936173, 8968)]:
            same = []
            distances = []
            for i, j in combinations_with_replacement(GE, 2):
                d = (d2(R[i], R[j]) - residue) % (2*L)
                if d == 0:
                    same.append((i, j))
                else:
                    distances.append(min(d, 2*L-d))
            self.assertEqual(same, [tuple(sorted((235, a)))])
            self.assertEqual(min(distances), gap)
            self.assertNotEqual(2*(R[235][2] - R[a][2]) % L, 0)
            self.assertLess(d2(R[235], R[a]), L**2)

    def test_broad_window(self):
        # Distances along one group, after subtracting s times the cell size.
        sides = ((190, 205), (210, 225), (230, 245))
        regular = [(a, b, i) for i, side in enumerate(sides) for a, b in product(side, repeat=2)]
        terminal = [(a, 235, 2) for a in (230, 245)]

        def offset(p):
            a, b, i = p
            return R[b][i] - R[a][i]

        def length(p, s):
            a, b, i = p
            return isqrt(d2(R[a], shift(b, step(i, s))))

        for x in regular + terminal:
            self.assertLess(abs(offset(x)), 7000000)
            self.assertLess(d2(R[x[0]], R[x[1]]), 16000000**2)
            self.assertLess(length(x, 1) - L, 10000000)
        self.assertLess(16000000**2, 2*(16*L-7000000)*364000)
        for x in terminal:
            for y in regular + terminal:
                if x == y:
                    continue
                self.assertGreater(abs(offset(x)-offset(y)), 1130000)
                for j in range(1, 16):
                    self.assertGreater(abs(length(x, j)-length(y, j)), 285500)
        self.assertLess(max(d2(R[a], R[b]) for a, b in combinations(sides[0]+sides[1], 2)), L**2)

    def test_local_modular_continuation(self):
        for a, b in product((230, 245), repeat=2):
            def distance(i):
                d = (d2(R[i], R[b])-d2(R[a], R[b])) % (2*L)
                return min(d, 2*L-d)
            self.assertEqual([i for i in GE if distance(i) == 0], [a])
            self.assertGreaterEqual(min(distance(i) for i in GE if i != a), 10290)
            if a != b:
                self.assertNotEqual(2*(R[a][2]-R[b][2]) % L, 0)

    def test_interpolation_and_switches(self):
        for k in [*range(1, 11), 16, 32]:
            m = 16*k*k
            n = m-k-1
            z, w, total = weights(k)
            self.assertEqual(w[0], 1)
            self.assertLessEqual(z[-1], n)
            self.assertEqual(total, -sum(w[1::2]))
            self.assertGreaterEqual(1/total, F(13, 17))
            for j in range(k+1):
                self.assertEqual(sum(a*falling(x, j) for a, x in zip(w, z)), 0)
            for q in [Q0, F(1, 5), F(7, 24), Q1]:
                gamma = (q-Q0)/(Q1-Q0)
                u = 2*q - gamma/2**k
                for r in (u, F(3, 8), F(3, 512), 1/total):
                    law = interpolation(k, r)
                    self.assertGreaterEqual(min(p for x, p in law), 0)
                    self.assertEqual(sum(p for x, p in law), 1)
                    self.assertEqual(law[0][1], r)
                self.assertEqual((u+gamma/2**k)/2, q)
                if k > 8:
                    continue
                tail = {bit: (gamma if bit.count(0) % 2 == 0 else 1-gamma)/2**k
                        for bit in product((0, 1), repeat=k+1)}
                self.assertEqual(sum(tail.values()), 1)
                target = tuple(int(j != min(k, 2)) for j in reversed(range(k+1)))
                self.assertEqual(Q1 - (Q1-Q0)*2**(k+1)*tail[target]/2, q)
                self.assertEqual((u + tail[(1,)*(k+1)])/2, q)
                event = sum(p for bit, p in tail.items() if bit[-1] and bit.count(0) % 2) / 2
                self.assertEqual(event, (1-gamma)/4)
                self.assertEqual(Q1 - F(5, 6)*event, q)
                self.assertEqual(event, 2**(k-1)*tail[target]/2)
                for j in range(k+1):
                    for a in range(j+1):
                        self.assertEqual(word_prob(interpolation(k, u), n, j, a),
                                         word_prob(interpolation(k, 0), n, j, a))
                    self.assertEqual(sum(p for bit, p in tail.items() if not any(bit[:j])), F(1, 2**j))

    def test_subdivision_and_square(self):
        rng = Random(7910)
        for k, h in [(1, 1), (1, 2), (2, 1), (2, 3)]:
            m = 16*k*k
            H = m*h
            side = 3*H
            groups = []
            owners = set()
            for u in product(range(0, side, H), repeat=3):
                for i in range(3):
                    e = list(segment(u, i, H, side))
                    gates = set(range(0, H, h))
                    groups.append((e, gates, (u, e[-1][-1])))
                square = []
                gates = set()
                for axis in (0, 1):
                    for delta in (0, H//2):
                        b = [u[0]+H//4, u[1]+H//4, u[2]+H//2]
                        b[1-axis] += delta
                        gates.update(len(square)+(j+2)*h for j in range(m//4))
                        square.extend(segment(b, axis, H//2, side))
                groups.append((square, gates, None))
            for e, gates, _ in groups:
                self.assertEqual(len(gates), m)
                self.assertTrue(all(0 <= j < len(e) for j in gates))
                for pair in e:
                    self.assertNotIn(pair, owners)
                    owners.add(pair)
            for mode in range(3):
                expanded, coarse, loops = [], [], 0
                for path, gates, tag in groups:
                    count = 0 if mode == 0 else (m if mode == 1 else rng.randrange(4))
                    closed = set(rng.sample(sorted(gates), count))
                    expanded.extend(edge for i, edge in enumerate(path) if i not in closed)
                    if not count:
                        if tag is None:
                            loops += 1
                        else:
                            coarse.append(tag)
                self.assertEqual(cycles(expanded), cycles(coarse)+loops)

    def test_bending_weights(self):
        for H in (3, 16, 64, 192, 1024):
            w = [F(6*j*(H-j), H*(H*H-1)) for j in range(H+1)]
            self.assertEqual((w[0], w[-1], sum(w)), (0, 0, 1))
            self.assertLessEqual(max(w), F(2, H))
            self.assertLessEqual(max(abs(x-y) for x, y in zip(w, w[1:])), F(6, H**2))


if __name__ == "__main__":
    unittest.main()
