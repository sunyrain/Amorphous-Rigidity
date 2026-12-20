"""Independent small finite checks for CHEMICAL_CLOSURE.md.

All combinatorial calculations are over integers. No geometry or empirical
critical probability enters a rank test. Run with plain Python 3.10+.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import floor
import random
import unittest


class SixForests:
    """Maintain a basis for the union of six graphic matroids."""

    def __init__(self, n):
        self.arcs = [[] for _ in range(n)]
        self.rank = 0

    def admit(self, u, v, commit=True):
        assert u != v
        arcs = self.arcs
        while len(arcs[u]) + len(arcs[v]) > 5:
            parent = {u: None, v: None}
            todo = [u, v]
            for x in todo:
                if x != u and x != v and len(arcs[x]) < 6:
                    break
                for y in arcs[x]:
                    if y not in parent:
                        parent[y] = x
                        todo.append(y)
            else:
                return False
            while parent[x] is not None:
                t = parent[x]
                arcs[t].remove(x)
                arcs[x].append(t)
                x = t
        if commit:
            arcs[u].append(v)
            self.rank += 1
        return True

    def put(self, u, v, cap):
        for _ in range(cap):
            if not self.admit(u, v):
                break

    def locked(self, u, v):
        return u == v or not self.admit(u, v, commit=False)


def partitions(n, p=(0,)):
    if len(p) == n:
        yield p
        return
    for i in range(max(p) + 2):
        yield from partitions(n, p + (i,))


def all_minimum_parts(n, edges):
    best, opt = 6 * n, []
    for p in partitions(n):
        val = 6 * (n - 1 - max(p)) + sum(
            w for u, v, w in edges if p[u] != p[v])
        if val < best:
            best, opt = val, [p]
        elif val == best:
            opt.append(p)
    return best, opt


def delta(z, j, sign):
    return tuple(x + sign * (j == i+1) for i, x in enumerate(z))


def cube(m, lengths, wired=False):
    """Induced finite diamond box; wired merges all outside Ge into one root."""
    cells = list(product(range(m), repeat=3))
    idx = {z: 2*i for i, z in enumerate(cells)}
    root = 2 * len(cells)
    f = SixForests(root + int(wired))
    edges = []
    for z in cells:
        for j in range(4):
            y = delta(z, j, -1)
            if y in idx or wired:
                v = idx[y] + 1 if y in idx else root
                edges.append((idx[z], v, 5-lengths(z, j)))
            y = delta(z, j, 1)
            if wired and y not in idx:
                edges.append((root, idx[z]+1, 5-lengths(y, j)))
    for u, v, w in edges:
        f.put(u, v, w)
    return idx, f, edges


def min_cuts(d):
    coords = list(product(range(2), repeat=d))
    n = len(coords)
    idx = {z:i for i,z in enumerate(coords)}
    adj = []
    for z in coords:
        for j in range(d+1):
            t = delta(z, j, -1)
            if t in idx:
                adj.append((1 << idx[z]) | (1 << (n + idx[t])))
    mins = [10**6] * (2*n + 1)
    for s in range(1, 1 << (2*n)):
        k = s.bit_count()
        cut = (d+1)*k - 2*sum((s & a) == a for a in adj)
        mins[k] = min(mins[k], cut)
    return mins[1:]


def mixed(z, i, change=0):
    # The line type may depend on z_2,z_3, never on z_1.
    flexible = (z[1] + 2*z[2]) % 3 == 1
    l = (3+change, 3, 1, 1) if flexible else (5, 1, 1, 1)
    return l[i]




def ring_kind(z, j):
    """Return one of the six directed ring slots or -1 for an outside edge."""
    x, y, t = z
    phase = (x - y - t//2) % 3
    return ((0, -1, 5, -1), (-1, 1, 2, -1), (3, 4, -1, -1))[phase][j]


def ring_length(z, j, state=9):
    slot = ring_kind(z,j)
    if slot < 0:
        return 1
    if state == 9:
        return (1,5)[slot%2]
    return 3 + (state if slot == 3 else 0)


def neighbors(vertex, kind=0):
    """kind 0 = base positive edges, 1 = selected rings, 2 = outside."""
    z = vertex[:3]
    a = vertex[-1]
    for j in range(4):
        y = z if a == 0 else delta(z,j,1)
        if kind == 0:
            valid = ring_length(y,j) < 5
        else:
            valid = (ring_kind(y,j) >= 0) == (kind == 1)
        if valid:
            yield (*(delta(z,j,-1) if a == 0 else y), 1-a)


def route_radius():
    """Explore all representative A sites and two sublattices in a one-cell halo."""
    worst = 0
    for x,t in product(range(3),range(6)):
        source = x,0,t,0
        remain = {(x+i,j,t+k,b) for i,j,k in product(range(-1,2),repeat=3)
                  for b in [0,1]}
        todo = [source]
        dist = {source:0}
        for v in todo:
            remain.discard(v)
            if not remain:
                worst = max(worst,dist[v])
                break
            if dist[v] >= 64:
                raise AssertionError(remain)
            for u in neighbors(v):
                if u not in dist:
                    dist[u] = dist[v] + 1
                    todo.append(u)
    return worst



def feasible_receipt(n, edges, low, high):
    """Exhaustive attainable site sums via DP (independent of cut test)."""
    cur = {(0,)*n}
    for u,v,l in edges:
        nxt = set()
        for old in cur:
            for a in range(max(0,l-2),min(2,l)+1):
                b = l-a
                if old[u]+a > high or old[v]+b > high:
                    continue
                y = list(old)
                y[u] += a
                y[v] += b
                nxt.add(tuple(y))
        cur = nxt
    return any(min(x) >= low for x in cur)


def feasible_cut(n, edges, low, high):
    for s in range(1,1<<n):
        lower = upper = 0
        for u,v,l in edges:
            i = ((s>>u)&1) + ((s>>v)&1)
            if i == 2:
                lower += l
                upper += l
            elif i == 1:
                lower += max(0,l-2)
                upper += min(2,l)
        if lower > high*s.bit_count() or upper < low*s.bit_count():
            return False
    return True


class Closure(unittest.TestCase):
    def test_forest_rank_is_partition_minimum(self):
        rng = random.Random(138)
        for n in range(2, 8):
            pairs = list(combinations(range(n), 2))
            for _ in range(12):
                edges = [(u, v, rng.randrange(9)) for u,v in pairs]
                best, opt = all_minimum_parts(n, edges)
                f = SixForests(n)
                rng.shuffle(edges)
                for e in edges:
                    f.put(*e)
                self.assertEqual(f.rank, best)
                for u,v in pairs:
                    self.assertEqual(f.locked(u,v), any(p[u] == p[v] for p in opt))

    def test_diamond_and_honeycomb_cuts(self):
        f, h = min_cuts(3), min_cuts(2)
        self.assertEqual(f[:2], [4, 6])
        self.assertGreaterEqual(min(f[2:]), 8)
        self.assertEqual(h[:2], [3, 4])
        self.assertGreaterEqual(min(h[2:]), 5)

    def test_critical_star_spectra(self):
        stars = {tuple(sorted(t)) for t in product(range(1,6),repeat=4)
                 if sum(t) == 8}
        self.assertEqual(stars, {(1,1,1,5), (1,1,2,4), (1,1,3,3),
                                 (1,2,2,3), (2,2,2,2)})
        for s in stars:
            self.assertEqual(sum(5-l for l in s),12)
            self.assertLessEqual(s.count(1), 2 + (s == (1,1,1,5)))
        self.assertEqual(8*Q(347,1000)-2,Q(97,125))
        self.assertEqual((8*Q(347,1000)-2)/4,Q(97,500))

    def test_budget_and_nmr(self):
        beta = Q(28,125)
        for x, t in [(Q(125,639),1), (Q(1,5),0), (Q(125,611),-1)]:
            b = 1/x - 1
            self.assertEqual((2*b - 8)/beta, t)
            self.assertEqual((8+t*beta)/2, b)
        low, high = Q(347,1847), Q(1653,8153)
        for x in [low, Q(199,1000), Q(1,5), Q(201,1000), high]:
            b = 1/x - 1
            y = 2*b*(1-Q(347,1000))-5
            self.assertTrue(Q(224,1653) <= y <= Q(224,347))
            self.assertGreaterEqual(floor(16*y), 2)
            t = (2*b-8)/y
            self.assertTrue(-1 <= t <= 1)
            self.assertEqual(abs(t)==1, x in {low, high})
            self.assertEqual(1-(5+y)/(2*b),Q(347,1000))
            self.assertEqual(8-2*b,10-2/x)
            if x == Q(1,5):
                self.assertEqual(y, beta)

    def test_critical_free_wired_split(self):
        for lengths in (lambda z,j: 2, mixed):
            for m in (2,3,4):
                idx, f, e = cube(m, lengths)
                self.assertEqual(f.rank, sum(w for _,_,w in e))
                center = idx[m//2, m//2, m//2]
                self.assertFalse(any(f.locked(center,i) for i in range(2*m**3)
                                     if i != center))
                idx, f, e = cube(m, lengths, wired=True)
                self.assertEqual(f.rank, 12*m**3)
                self.assertTrue(f.locked(center, 2*m**3))

    def test_low_and_high_ranks(self):
        for lengths in (lambda z,j:3, lambda z,j:mixed(z,j,1)):
            idx, f, e = cube(4, lengths)
            self.assertEqual(f.rank, sum(w for _,_,w in e))
        for lengths in (lambda z,j:1, lambda z,j:mixed(z,j,-1)):
            idx, f, e = cube(4, lengths, wired=True)
            self.assertEqual(f.rank, 12*4**3)

    def test_genuinely_three_dimensional_rings(self):
        self.assertEqual(route_radius(),15)
        for x,t,b in product(range(3),range(6),range(2)):
            z = x,0,t
            u = (*z,b)
            self.assertEqual(len(list(neighbors(u,2))),2)
            near = {u}
            for _ in range(3):
                near |= {w for v in near for w in neighbors(v,1)}
            self.assertEqual(len(near),6)
            for v in near:
                self.assertTrue(set(neighbors(v,1)) <= near)
            edges = [(z if b == 0 else delta(z,j,1), j) for j in range(4)]
            for st in [9,-1,0,1]:
                active = any(ring_kind(*e)==3 for e in edges)
                actual = sum(ring_length(*e,st) for e in edges)
                self.assertEqual(actual,8 + (st if active and st!=9 else 0))

    def test_ring_nmr_scan(self):
        for x in [Q(2347,11847), Q(199,1000), Q(1,5), Q(201,1000),
                  Q(3653,18153)]:
            b = 1/x - 1
            beta = 2*b*(1-Q(347,1000))-5
            t = 3*(2*b - 8)/beta
            self.assertTrue(-1 <= t <= 1)
            self.assertEqual(1-(5+beta)/(2*b),Q(347,1000))
            self.assertEqual((24+beta*t)/6,b)
            self.assertEqual(beta*abs(t),6*abs(b-4))

    def test_finite_saturated_interiors(self):
        for m, length, expected in [(4,lambda z,j:1,758),
                                    (9,lambda z,j:1+(j>0),8722)]:
            idx, f, e = cube(m,length)
            self.assertEqual(f.rank,expected)
            u = idx[(m//2,)*3]
            c = range(m//4,m-m//4)
            self.assertTrue(all(f.locked(u,idx[z]+a) for z in product(c,repeat=3)
                                for a in range(2)))

    def test_integer_assignment_equivalent_to_cuts(self):
        rng = random.Random(748)
        for n in range(2,8):
            for _ in range(70):
                edges = [(i,j,rng.randrange(1,5)) for i,j in combinations(range(n),2)
                         if rng.random() < .56]
                b = Q(sum(l for i,j,l in edges),n)
                low,high = floor(b), -floor(-b)
                self.assertEqual(feasible_receipt(n,edges,low,high),
                                 feasible_cut(n,edges,low,high))
        for l in product(range(1,5),repeat=4):
            edges = [(i,(i+1)%4,k) for i,k in enumerate(l)]
            self.assertEqual(feasible_receipt(4,edges,2,3),
                             feasible_cut(4,edges,2,3))

    def test_directed_diamond_counts(self):
        from collections import Counter
        for u in range(3):
            for v in range(3):
                self.assertEqual((5-2*u)+(5-2*v),2*(5-u-v))
        for a in range(1,6):
            for b in range(a+1):
                if a+b==1:
                    continue
                ub = min(a*b,(3*a+b*(b-1)//2)//2)
                self.assertLess(4*ub,6*(a+b-1))
        self.assertEqual(Counter(6+i+j for i,j in product(range(3),repeat=2)),
                         {6:1,7:2,8:3,9:2,10:1})
        vertices, f, e = cube(3,lambda z,j:1)
        self.assertEqual(len(e),81)
        self.assertEqual(len(vertices),27)
        self.assertGreaterEqual(4*len(e)-f.rank,6)

    def test_independent_site_balance(self):
        for b in (3,4,5):
            rng = random.Random(663+b)
            receipt = {}
            def amount(ge,arm):
                if ge not in receipt:
                    s = b-2
                    first = rng.randint(max(0,s-2),min(2,s))
                    receipt[ge] = first,s-first
                return receipt[ge][arm]
            def lengths(z,j):
                if j<2:
                    return 1+amount((z,0),j)
                return 1+amount((delta(z,j,-1),1),j-2)
            idx, free, e = cube(5,lengths)
            if b>=4:
                self.assertEqual(free.rank,sum(w for _,_,w in e))
            if b<=4:
                idx, pin, e = cube(5,lengths,wired=True)
                self.assertEqual(pin.rank,12*5**3)


if __name__ == "__main__":
    unittest.main()
