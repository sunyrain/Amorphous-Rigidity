"""Short Se chains and the Ge4/Se2 rigidity transition. Standard library only.

An integer nonzero minor modulo a prime certifies a real rank lower bound.
Real upper bounds and thermodynamic limits are arguments in the manuscript.
Run with python3 -B checks/selenium.py.
"""
import itertools as it
from collections import Counter
from fractions import Fraction as Q
import math
import random
import unittest

P = 1000003


def rank(rows):
    """Sparse modular row elimination. Geometric coordinates stay integral."""
    pivots = {}
    for row in rows:
        row = {i: v % P for i, v in row.items() if v % P}
        while row:
            j = max(row)
            a = row[j]
            if j not in pivots:
                inv = pow(a, -1, P)
                pivots[j] = {i: (inv * b) % P for i, b in row.items()}
                break
            for i, b in pivots[j].items():
                c = (row.get(i, 0) - a * b) % P
                if c:
                    row[i] = c
                else:
                    row.pop(i, None)
    return len(pivots)


def det(a):
    """Exact integer determinant by fraction-free elimination with row pivoting."""
    a = [list(row) for row in a]
    n = len(a)
    assert all(len(row) == n for row in a)
    denom, sign = 1, 1
    for k in range(n - 1):
        if not a[k][k]:
            r = next((r for r in range(k + 1, n) if a[r][k]), None)
            if r is None:
                return 0
            a[r], a[k] = a[k], a[r]
            sign = -sign
        p = a[k][k]
        for r in range(k + 1, n):
            for c in range(k + 1, n):
                u = a[r][c] * p - a[r][k] * a[k][c]
                assert u % denom == 0
                a[r][c] = u // denom
        denom = p
    return sign * a[-1][-1]


def diff(p, q):
    return tuple(x - y for x, y in zip(p, q))


def line(p, q):
    a, b, c = p
    x, y, z = q
    return diff(q, p) + (b * z - c * y, c * x - a * z, a * y - b * x)


def axes(path):
    return [line(p, q) for p, q in zip(path, path[1:])]


def points(n, seed=151):
    g = random.Random(seed)
    return [tuple(g.randrange(-4, 5) for _ in range(3)) for _ in range(n)]


def bridge_certificate():
    # Two sockets at the same end share a rigid velocity field.
    # Specialize their positions to the same point to simplify this certificate.
    # The resulting nonzero polynomials are nonzero for generic distinct sockets.
    ps = points(22)
    x, y, z, w = ps[:4]
    short = axes([x, ps[4], ps[5], y]) + axes([x, ps[7], ps[8], y])
    six = axes(ps[:7])
    cols = []
    for j, (a, b) in enumerate(((x, y), (y, z), (z, w))):
        for k in range(2):
            first = 4 + 6*j + 3*k
            for h in axes([a] + ps[first:first+3] + [b]):
                col = [0] * 24
                col[6*j:6*j+6] = [(-1)**k * v for v in h]
                if k == 0:
                    col[18:] = h
                cols.append(col)
    return det(six), det(short), det(cols)


def partitions(a):
    if not a:
        yield ()
        return
    for pp in partitions(a[1:]):
        yield ((a[0],),) + pp
        for i in range(len(pp)):
            yield pp[:i] + ((a[0],) + pp[i],) + pp[i+1:]


def defect(n, weighted):
    return max(6 * (len(pp) - 1)
               - sum(w for a, b, w in weighted if not any(a in s and b in s for s in pp))
               for pp in partitions(tuple(range(n))))


class Molecule:
    def __init__(self):
        self.ng = 0
        self.chains = []

    def ge(self):
        self.ng += 1
        return self.ng - 1

    def hub(self, d):
        # K4 for d=2.  Triangular or longer prism for d>=3.
        assert d >= 2
        v = [self.ge() for _ in range(2*d)]
        if d == 2:
            edges = list(it.combinations(v, 2))
        else:
            edges = [(v[i], v[i+d]) for i in range(d)]
            for start in (0, d):
                edges.extend((v[start+i], v[start+(i+1) % d]) for i in range(d))
        for i, (a, b) in enumerate(edges):
            self.chains.append((a, b, 2 if i < 6 else 1))
        return list(zip(v[::2], v[1::2]))

    def link(self, a, b, stages, on):
        assert stages >= 3
        for i in range(stages):
            if i == stages - 1:
                c = b
            else:
                g = self.ge()
                c = (g, g)
            self.chains.extend((j, k, 2 if on else 3) for j, k in zip(a, c))
            a = c

    def neighbors(self):
        addr = self.ng
        adj = [set() for _ in range(self.ng + sum(l for _, _, l in self.chains))]
        for a, b, l in self.chains:
            path = [a] + list(range(addr, addr+l)) + [b]
            for x, y in zip(path, path[1:]):
                assert x != y and y not in adj[x]
                adj[x].add(y)
                adj[y].add(x)
            addr += l
        return adj

    def measures(self, seed=731):
        adj = self.neighbors()
        n = len(adj)
        # Use a larger integer box for large molecules to avoid coincidences.
        g = random.Random(seed)
        xyz = [tuple(g.randrange(-20000, 20001) for _ in range(3)) for _ in range(n)]
        assert len(set(xyz)) == n
        rows = []

        def add_bar(i, j):
            d = diff(xyz[i], xyz[j])
            row = {3*i+k: a for k, a in enumerate(d)}
            row.update({3*j+k: -a for k, a in enumerate(d)})
            rows.append(row)

        for i, nei in enumerate(adj):
            for j in sorted(nei):
                if i < j:
                    add_bar(i, j)
            for j, k in it.combinations(sorted(nei), 2):
                add_bar(j, k)  # angle after elimination of radial rows
        r = rank(rows)
        return n, len(rows), r, 3*n-6-r, len(rows)-r-self.ng


def ports(bit, u, t):
    """Effective terminal graph after contracting the two complete paths."""
    # 0 left, 1 right. Lanes 2 and 3 labeled from the left.
    edges = [(0, 2)]
    if u < min(6*t, 1):
        edges.append((1, 2+bit))
    if u < t:
        edges.extend(((0, 3), (1, 3-bit)))
    return edges


def components(n, edges):
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for a, b in edges:
        parent[find(a)] = find(b)
    return [find(i) for i in range(n)]


def composition(t):
    return Q(693)/(3513-36*min(6*t, 1)-72*t)


def mesh_counts(m, seed=321):
    """Build one full block and representative double blocks without atom expansion.

    Each directed positive-neighbor slot is kept. At the far end of a row
    it is reflected, giving a distinct parallel connection rather than a loop.
    Return head graph, layer graph and degree data. A 3-torus is unnecessary
    because the right terminal can be kept as a second copy of the head.
    """
    assert m >= 4 and not m % 4
    g = random.Random(seed)
    steps = [0]*(2*m-1)
    lo, hi = 3*m//4, 5*m//4
    for i in range(lo, hi):
        steps[i] = g.randrange(2)
    n = m**3

    def grid(sides, lane):
        a, b, c = sides
        base = []
        for i, j, k in it.product(range(a), range(b), range(c)):
            p = (i*b+j)*c+k
            for d, (x, w, stride) in enumerate(zip((i,j,k), sides, (b*c,c,1))):
                q = p + (1 if x < w-1 else -1)*stride
                if not lane:
                    base.append((p, q, True))
                else:
                    z = steps[min(i, i + (q-p)//stride)] if d == 0 else 0
                    for u in range(2):
                        for v in (range(2) if d == 0 else (u,)):
                            base.append((2*p+u, 2*q+v, u ^ v == z))
        return base

    head = grid((m, m, m), False)
    lanes = grid((2*m, m, m), True)
    roots = components(4*n, [(a, b) for a, b, on in lanes if on])
    assert len(set(roots)) == 2
    assert roots[0] == roots[4*n - 2 + sum(steps) % 2]
    assert roots[0] != roots[1]
    for j in range(lo*m*m):
        assert roots[2*j] == roots[0]
        assert roots[4*n-2-2*j] == roots[4*n-2]
    assert len(set(components(n, [(a, b) for a, b, on in head]))) == 1
    hd = Counter(i for a, b, on in head for i in (a, b))
    ld = Counter(i for a, b, on in lanes for i in (a, b))
    # Head sites have 12 additional terminal links. Lanes have one apiece.
    assert sum(d+12 for d in hd.values()) + 3*sum(d+1 for d in ld.values()) == 126*n
    assert min(ld.values()) + 1 >= 2 and min(hd.values()) + 12 >= 2
    return len(head), len(lanes), sum(on for _, _, on in lanes), lo*m*m


class SeleniumTests(unittest.TestCase):
    def test_integer_screws(self):
        self.assertEqual(bridge_certificate(), (-76530, 1728, 22095567544566251520))
        self.assertTrue(all(P % i for i in range(2, math.isqrt(P) + 1)))

    def test_eliminate_chains(self):
        # Expand paths and compare the two partition optimizations directly.
        instances = [((0, 1, l),) for l in range(8)]
        instances += [((0, 1, a), (0, 1, b)) for a in range(1, 5)
                      for b in range(1, 5) if a+b <= 6]
        instances += [((0, 1, a), (1, 2, b), (2, 0, c)) for a, b, c in
                      ((1, 1, 1), (1, 1, 3), (1, 2, 2), (0, 1, 5), (0, 0, 0))]
        for links in instances:
            g = 1 + max(max(a, b) for a, b, l in links)
            w = [(a, b, max(5-l, 0)) for a, b, l in links]
            compressed = defect(g, w) + sum(max(l-5, 0) for a, b, l in links)
            orig, n = [], g
            for a, b, l in links:
                path = [a, *range(n, n+l), b]
                orig.extend((i, j, 5) for i, j in zip(path, path[1:]))
                n += l
            self.assertEqual(compressed, defect(n, orig), links)

    def test_cores(self):
        for d in (2, 3, 4, 5, 6, 8, 9, 12, 13, 15, 18, 21):
            h = Molecule()
            h.hub(d)
            n, m, r, f, _ = h.measures()
            self.assertEqual((n, m, r, f), (5*d+6, 15*d+12, 15*d+12, 0))

    def assert_counts(self, h, u, nodes, edges, active, c, seed=731):
        n, m, r, f, s = h.measures(seed)
        self.assertEqual(h.ng, (u+3)*edges)
        self.assertEqual(n-h.ng, 6*(u+1)*edges+6*nodes-2*u*active)
        self.assertEqual(m, 8*h.ng+2*(n-h.ng))
        self.assertTrue(all(len(v) == (4 if i < h.ng else 2)
                            for i, v in enumerate(h.neighbors())))
        self.assertEqual(f, 6*(c-1) + (2*u-6)*(edges-active))
        self.assertEqual(s, 6*(active-nodes+c))
        self.assertEqual(s-f, 5*h.ng-n+6)

    def test_two_cores(self):
        for u in (3, 4, 8):
            for on in range(3):
                h = Molecule()
                a, b = h.hub(2), h.hub(2)
                for j in range(2):
                    h.link(a[j], b[j], u, j < on)
                self.assert_counts(h, u, 2, 2, on, 1 if on else 2)

    def test_triangle_first_cycle(self):
        for u in (3, 8):
            for on in range(4):
                h = Molecule()
                v = [h.hub(2) for _ in range(3)]
                for i in range(3):
                    h.link(v[i][0], v[(i+1) % 3][1], u, i < on)
                self.assert_counts(h, u, 3, 3, on, max(1, 3-on), 457)

    def test_two_networks_same_chain_histogram(self):
        # Complete graph on four cores. Three active links give either a
        # spanning path or a triangle and an isolated vertex.
        for u in (3, 8):
            hist = []
            for act, c in (({(0,1), (0,2), (1,2)}, 2),
                           ({(0,1), (1,2), (2,3)}, 1)):
                h = Molecule()
                slots = [h.hub(3) for j in range(4)]
                for i, j in it.combinations(range(4), 2):
                    h.link(slots[i].pop(), slots[j].pop(), u, (i,j) in act)
                self.assert_counts(h, u, 4, 6, 3, c, 863)
                hist.append(Counter(l for _, _, l in h.chains))
            self.assertEqual(*hist)

    def test_even_odd_marginals(self):
        for n in range(2, 9):
            for omit in range(n):
                hist = [Counter(), Counter()]
                for bits in it.product(range(2), repeat=n):
                    hist[sum(bits) % 2][bits[:omit]+bits[omit+1:]] += 1
                self.assertEqual(*hist)
                self.assertTrue(all(v == 1 for v in hist[0].values()))

    def test_activation(self):
        for k in range(61):
            t = Q(k, 60)
            for bit in (0, 1):
                success = 0
                for j in range(60):
                    u = Q(2*j+1, 120)
                    edges = ports(bit, u, t)
                    comp = components(4, edges)
                    success += comp[0] == comp[1]
                    self.assertEqual(len(edges), 1 + int(u < 6*t) + 2*int(u < t))
                self.assertEqual(Q(success, 60), t if bit else min(6*t, 1))

    def test_uniform_blocks(self):
        for m in (4, 8, 12):
            n = m**3
            for seed in (21, 34, 888):
                head, lanes, on, zone = mesh_counts(m, seed)
                self.assertEqual((head, lanes, on, zone), (3*n, 16*n, 12*n, 3*n//4))
                self.assertEqual(head+3*lanes+12*n, 63*n)
                self.assertEqual(head+3*on, 39*n)

    def test_thresholds(self):
        self.assertEqual(composition(Q(1, 6)), Q(1, 5))
        self.assertLess(composition(Q(1, 12)), Q(1, 5))
        self.assertGreater(composition(Q(1, 5)), Q(1, 5))
        for t in map(lambda j: Q(j, 60), range(61)):
            h, e = 13, 63
            a = 39 + Q(9,4)*(1 + min(6*t, 1) + 2*t)
            ge = 11*e
            se = 54*e + 6*h - 16*a
            self.assertEqual(Q(ge)/(ge+se), composition(t))


if __name__ == '__main__':
    unittest.main(verbosity=2)
