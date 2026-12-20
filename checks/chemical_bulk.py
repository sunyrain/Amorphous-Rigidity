"""Independent finite checks for CHEMICAL_BULK and its surface estimate.

All graphs in the rank tests have six body variables per site.  The last
vertex represents a fixed exterior.  Finite tests do not estimate a critical
probability or imply an infinite-volume theorem.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product, combinations
from random import Random
import unittest


def bits(m):
    while m:
        b = m & -m
        yield b
        m -= b


def subs(mask):
    m = mask
    while m:
        yield m
        m = (m-1) & mask


@lru_cache(None)
def parts(m):
    if not m:
        return ((),)
    low = m & -m
    return tuple((b,) + q for b in subs(m) if b & low
                 for q in parts(m ^ b))


N = 5
ROOT = 1 << N
D = ROOT-1
EDGES = ((0, 1, 3), (1, 2, 3), (0, 3, 3), (2, 4, 2), (4, 5, 2),
         (3, 4, 2), (0, 2, 3), (1, 3, 3), (2, 3, 3),
         (0, 5, 2), (1, 5, 2), (3, 5, 1))
ALL_Y = tuple(product((-1, 0, 1), repeat=5))


def graph(y):
    return tuple(((1 << i) | (1 << j), w + (y[k] if k < len(y) else 0))
                 for k, (i, j, w) in enumerate(EDGES))


class Rank:
    def __init__(self, y):
        self.e = graph(y)
        self.f = {}
        self.phi = {}
        self.k = {}
        self.w = {}
        self.free = {}
        self.wired = {}
        self.score = {}
        self.touch = {}
        self.conn = {}
        for a in range(ROOT):
            self.w[a] = sum(w for e, w in self.e if e & a == e)
            cut = tuple((e, w) for e, w in self.e if 0 < (e & a) < e)
            self.k[a] = sum(w for e, w in cut)
            self.touch[a] = sum(w for e, w in cut if not (e & ROOT))
            self.conn[a] = self.component(a, a & -a) == a
        # Maximize internal saved weight minus six times the number
        # of identifications. Select the coarsest optimizer on ties.
        for a in range(ROOT):
            n = a.bit_count()
            costs = ((sum(self.w[b] for b in q)-6*(n-len(q)), -len(q), q)
                     for q in parts(a))
            self.f[a], _, self.free[a] = max(costs)
            costs = []
            for q in parts(ROOT | a):
                pin = next(b ^ ROOT for b in q if b & ROOT)
                saved = sum(self.w[b & a] for b in q)
                saved += sum(w for e, w in self.e if e & pin and e & ~a)
                costs.append((saved-6*(n+1-len(q)), -len(q), pin))
            excess, _, self.wired[a] = max(costs)
            self.phi[a] = 6*n - self.w[a] - self.k[a] + excess
            # Twice F in (92.3), integer even for odd boundary capacity.
            self.score[a] = (2*self.w[a]+self.k[a]-12*n
                             -2*self.f[a]+2*self.phi[a])

    def component(self, a, v):
        mask = v
        while True:
            old = mask
            for e, _ in self.e:
                if e & mask:
                    mask |= e & a
            if mask == old:
                return mask


@lru_cache(None)
def ranks(y):
    return Rank(y)


def independent_rank(y, a, pin, rng):
    """Direct row rank over a prime field, no partition formula used."""
    p = 2147483647
    pivot = {}
    for e, w in graph(y):
        u, v = tuple(bits(e))
        if not e & a or (not pin and e & ~a):
            continue
        for _ in range(w):
            z = [0]*(6*N)
            for k in range(6):
                x = rng.randrange(1, p)
                if u & a:
                    z[6*(u.bit_length()-1)+k] = x
                if v & a:
                    z[6*(v.bit_length()-1)+k] = p-x
            for i in range(6*N):
                if not z[i]:
                    continue
                if i not in pivot:
                    inv = pow(z[i], -1, p)
                    pivot[i] = [(t*inv) % p for t in z]
                    break
                b = z[i]
                z = [(t-b*q) % p for t, q in zip(z, pivot[i])]
    return len(pivot)


class LocalRanks(unittest.TestCase):
    def test_actual_linear_rows_against_partitions(self):
        rng = Random(28523)
        for _ in range(96):
            y = rng.choice(ALL_Y)
            a = rng.choice((D, D, rng.randrange(1, ROOT)))
            r = ranks(y)
            self.assertEqual(r.w[a]-r.f[a], independent_rank(y, a, False, rng))
            self.assertEqual(6*a.bit_count()-r.phi[a],
                             independent_rank(y, a, True, rng))

    def test_locality_of_both_marginals(self):
        # Each tested pair of nested sets differs by one point.  All
        # larger nestings follow by iteration, including prefixes.
        activated = [0, 0]
        for y in ALL_Y:
            r = ranks(y)
            for a in range(1, ROOT):
                for v in bits(a):
                    b = next(b for b in r.free[a] if b & v)
                    mob = a & ~r.wired[a]
                    c = r.component(mob, v) if v & mob else v
                    for j, (fn, support, limit) in enumerate((
                            (r.f, b, r.k[v]), (r.phi, c, 6))):
                        gain = fn[a]-fn[a ^ v]
                        self.assertTrue(0 <= gain <= limit)
                        self.assertEqual(gain, fn[support]-fn[support ^ v])
                        if j and not (v & mob):
                            self.assertEqual(0, gain)
                        for u in bits(a ^ v):
                            lost = gain - (fn[a ^ u]-fn[a ^ u ^ v])
                            self.assertGreaterEqual(lost, 0)
                            if lost:
                                activated[j] += 1
                                self.assertTrue(support & u)
                                self.assertTrue(r.conn[support])
                                if j:
                                    self.assertFalse(r.wired[support])
                                else:
                                    self.assertEqual(1, len(r.free[support]))
        self.assertTrue(all(activated))

    def test_interface_identities_and_residual_split(self):
        both = 0
        for y in ALL_Y:
            r = ranks(y)
            for a in range(1, ROOT):
                self.assertLessEqual(abs(r.score[a]), r.k[a])
                if not r.wired[a]:
                    self.assertEqual(r.score[a], -r.k[a])
                if len(r.free[a]) == 1:
                    self.assertGreaterEqual(r.score[a], r.k[a]-12)
                self.assertEqual(r.f[a], sum(r.f[b] for b in r.free[a]))
                both += r.phi[a] > 0 and r.f[a] > 0
                for b in r.free[a]:
                    self.assertGreaterEqual(r.score[a],
                                            r.score[b]+r.score[a ^ b])
        self.assertGreater(both, 0)

    def test_one_increment_has_at_most_one_assigned_site(self):
        # No translation invariance or symmetry assumed for this identity.
        changes = [0, 0]
        for y in ALL_Y:
            f = ranks(y)
            for i, s in enumerate(y):
                if s == 1:
                    continue
                g = ranks(y[:i]+(s+1,)+y[i+1:])
                for j, (p, q) in enumerate(((f.f, g.f), (g.phi, f.phi))):
                    for seq in ((0, 1, 2, 3, 4), (4, 2, 1, 3, 0)):
                        a, prev = 0, 0
                        for v in seq:
                            a |= 1 << v
                            inc = q[a]-p[a]
                            self.assertTrue(prev <= inc <= 1)
                            changes[j] += inc-prev
                            prev = inc
        self.assertTrue(all(changes))


class BoundaryChecks(unittest.TestCase):
    def test_minimal_cuts_are_plaquette_connected(self):
        # Enumerate both sides of each minimal cut of a 2x2x3 open box.
        vertices = tuple(product(range(2), range(2), range(3)))
        edges = tuple((1 << i) | (1 << j)
                      for i, j in combinations(range(len(vertices)), 2)
                      if sum(abs(x-y) for x, y in zip(vertices[i], vertices[j])) == 1)
        loops = []
        for four in combinations(edges, 4):
            a, b, c, d = four
            if a ^ b ^ c ^ d == 0:
                loops.append(set(four))
        self.assertEqual(len(loops), 11)

        def connected(a):
            x = a & -a
            while True:
                old = x
                for edge in edges:
                    if edge & x:
                        x |= a & edge
                if x == old:
                    return a == x
        full = (1 << len(vertices))-1
        count = 0
        for a in range(1, full, 2):
            if not connected(a) or not connected(full ^ a):
                continue
            count += 1
            cut = {e for e in edges if 0 < (e & a) < e}
            chosen = {min(cut)}
            while True:
                old = len(chosen)
                for loop in loops:
                    self.assertEqual(len(loop & cut) % 2, 0)
                    if loop & chosen:
                        chosen.update(cut & loop)
                if len(chosen) == old:
                    break
            self.assertEqual(cut, chosen)
        self.assertGreater(count, 80)

    def test_strip_discrepancy_with_true_degree(self):
        # Use a periodic 3x3x90 sample. Recompute both endpoint charges
        # directly on the four outgoing bonds, including both interfaces.
        rng = Random(17128)
        size = (3, 3, 90)
        sites = tuple(product(*map(range, size)))
        deg, charge = {}, {}
        bonds = []
        for z in sites:
            pure = z[2] == 0
            wa = (3, 3, 3, 3) if pure else (0, 4, 3, 5)
            wb = (3, 3, 3, 3) if pure else (0, 4, 5, 3)
            for i in range(4):
                a = (0, z)
                b = (1, tuple((x-int(j+1 == i)) % size[j]
                              for j, x in enumerate(z)))
                w = (wa[i]+wb[i]) // 2
                self.assertEqual(2*w, wa[i]+wb[i])
                if not w:
                    continue
                delta = rng.choice((-1, 0, 1)) if pure and i == 0 else 0
                bonds.append((a, b, w+delta, w-wa[i]))
                for u, x in ((a, wa[i]), (b, wb[i])):
                    deg[u] = deg.get(u, 0)+w
                    charge[u] = charge.get(u, 0)+x
        self.assertEqual({12}, set(charge.values()))
        self.assertEqual({11, 12, 13}, set(deg.values()))
        self.assertEqual(0, sum(w-12 for w in deg.values()))
        for _ in range(100):
            s = {k for k in deg if rng.random() < .5}
            err = sum(deg[k]-12 for k in s)
            k = sum(w for a, b, w, _ in bonds if (a in s) != (b in s))
            self.assertEqual(err, sum(t*((a in s)-(b in s))
                                      for a, b, _, t in bonds))
            self.assertLessEqual(4*abs(err), k)

    def test_strict_scale_margins(self):
        beta, gamma = F(1, 32), F(1, 512)
        es, eq, em = F(1, 1024), F(1, 64), F(1, 8)
        self.assertTrue(8*es < eq and 5*eq < em)
        self.assertGreater(1-2*beta-(3+2*beta)/8, F(1, 2))
        self.assertGreater(16-2*5-beta, 0)
        self.assertGreater(5-3-beta, 0)
        self.assertTrue(min(em-(3+beta)*eq, eq/2, 1-3*em)
                        > F(1, 256) > gamma)


if __name__ == "__main__":
    unittest.main()
