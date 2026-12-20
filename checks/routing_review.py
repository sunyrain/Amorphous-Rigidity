"""Independent finite checks for routing, notably the order-18 trace gap.

No call to the routing site's probability or matrix-support implementations.
Real lifts are retained; all numerical certificates use integers or fractions.
"""
import sys
import unittest
from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import composition_onset_series as cs

co = cs.co
GEO = cs.geometry()
O = (0, 0, 0)
AXES = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
M_GE, M_SE = F(7263, 100), F(78971, 1000)
TAGS = tuple(range(12))


def grades(triple):
    """Build R4 directly from the two integer tables, not by rescaling R1."""
    marks = [int(i in triple) for i in TAGS]
    a = [marks[i:i+4] for i in (0, 4, 8)]
    codes = [10*sum(row[:2]) + sum(row[2:]) for row in a]
    shape = sorted(codes)
    if shape == [0, 0, 21]:
        return 32, 20
    if shape == [0, 0, 12]:
        return 0, 12
    if shape in ([0, 1, 2], [0, 1, 20]):
        j = a[codes.index(1)][3]
        return (6+6*j, 6*j) if shape[-1] == 2 else (26-6*j, 32-6*j)
    if shape == [1, 1, 10]:
        i = codes.index(10)
        d = a[i][1]
        b, h = [row[3] for k, row in enumerate(a) if k != i]
        x = 2*(b ^ h) if i == 2 else (b ^ d) + (h ^ d)
        return 3*(x+1), 3*x
    return (0, 9) if shape == [1, 1, 1] else (0, 0)


LAWS = {t: grades(t) for t in combinations(TAGS, 3)}
DELTA = {t: F(a-b, 720) for t, (a, b) in LAWS.items() if a != b}


def mask(selected):
    return tuple(int(2*i in selected or 2*i+1 in selected or
                     (2*i+2 in selected and 2*i+3 in selected)) for i in (0, 2, 4))


def expanded(hard, addition):
    """Bernstein numerators. Each coefficient sums all subsets of fixed size."""
    out = Counter()
    for word, mass in LAWS.items():
        w = mass[0 if hard else 1]
        if w:
            pool = sorted(set(TAGS)-set(word)) if addition else word
            for j in range(len(pool)+1):
                for flips in combinations(pool, j):
                    out[j, mask(set(word)^set(flips))] += w
    return out


def open_masks(r, t, addition):
    w = 9 if addition else 3
    return {m: sum(r[j, m]*t**j*(1-t)**(w-j) for j in range(w+1))/720
            for m in product((0, 1), repeat=3)}


def add(x, y):
    return x[0]+y[0], x[1]+y[1], x[2]+y[2]


def sub(x, y):
    return x[0]-y[0], x[1]-y[1], x[2]-y[2]


def build_rows(n):
    """Each real bond/angle version has an optional gate and required bit."""
    live = set(range(250)) | set(range(388, 412))
    live.update(i for line in GEO.composition(n) for i in line)
    tags = {}
    for j in TAGS:
        w = 190+5*j
        tags.update({w: (j, None), w+3: (j, 0), w+4: (j, 0),
                     388+2*j: (j, 1), 389+2*j: (j, 1)})
    rows, marked, tag = [], defaultdict(set), {}
    incidence = defaultdict(list)
    for i in sorted(live):
        arms = [(j, g) for j, g in GEO.adj[i] if j in live]
        for rest in [[(j, g)] for j, g in arms if i < j]+list(combinations(arms, 2)):
            supp = ((i, O), *rest)
            if any(g == h and co.pair(j, k) in GEO.incompatible
                   for (j, g), (k, h) in combinations(supp, 2)):
                continue
            locations = {(tags[j][0], add(g, AXES[tags[j][0]//4]))
                         for j, g in supp if j in tags}
            values = {tags[j][1] for j, _ in supp if j in tags} - {None}
            assert len(locations) <= 1 and len(values) <= 1
            for val in values or ({0, 1} if locations else {None}):
                r = len(rows)
                if locations:
                    k, offset = next(iter(locations))
                    tag[r] = k, offset, val
                    marked[k].add((r, sub(O, offset)))
                for j, g in supp:
                    incidence[j].append((r, g))
                rows.append(supp)
    # True row intersections. Keep the two positions of a movable arm
    # distinct because no physical product can use both states at once.
    graph = defaultdict(set)
    for entries in incidence.values():
        for i, g in entries:
            for j, h in entries:
                if i != j:
                    graph[i].add((j, sub(g, h)))
    return rows, tag, marked, graph


def distances(graph, src, limit=5):
    dist = {src: 0}
    queue = deque([src])
    while queue:
        u = (i, g) = queue.popleft()
        radius = dist[u]+1
        if radius <= limit:
            for j, h in graph[i]:
                v = j, add(g, h)
                if v not in dist:
                    dist[v] = radius
                    queue.append(v)
    return dist


def geodesics(graph, src, dest, length):
    """Drop the start vertex; include the destination."""
    dist = distances(graph, src, length)
    assert dist[dest] == length

    def build(end):
        if end == src:
            yield []
        else:
            i, g = end
            for j, h in graph[i]:
                v = j, add(g, h)
                if dist.get(v) == dist[end]-1:
                    for path in build(v):
                        yield path+[end]
    return list(build(dest))


def turns(w):
    for i, (_, off) in enumerate(w):
        yield tuple((r, sub(g, off)) for r, g in w[i:]+w[:i])


def trace_words(n):
    rows, tag, marked, graph = build_rows(n)
    universe = set().union(*marked.values())
    table = {}
    for src in universe:
        d = distances(graph, src)
        table[src] = {v: d.get(v, 6) for v in universe}
    allowed = []
    for triple in DELTA:
        a, b, c = (marked[t] for t in triple)
        for u, v, w in product(a, b, c):
            x, y, z = table[u][v], table[v][w], table[w][u]
            total = x+y+z
            assert total - max(x, y, z) + 1 >= 6
            assert total >= 9
            if total == 9:
                assert max(x, y, z) <= 5
                allowed.append((triple, u, v, w))
    assert {t for t, *_ in allowed} == {(0, 1, 3), (4, 5, 7)}
    paths = {}
    seen = set()
    for _, u, v, w in allowed:
        pairs = ((u, v), (v, w), (w, u))
        for p, q in pairs:
            if (p, q) not in paths:
                paths[p, q] = geodesics(graph, p, q, table[p][q])
        for a, b, c in product(*(paths[t] for t in pairs)):
            word = a+b+c
            for orientation in (word, word[::-1]):
                cycle = min(turns(orientation))
                if cycle in seen:
                    continue
                tags = defaultdict(set)
                for r, g in cycle:
                    if r in tag:
                        k, h, bit = tag[r]
                        tags[k, add(g, h)].add(bit)
                if any(len(v) > 1 for v in tags.values()):
                    continue
                assert len({g for k, g in tags}) == 1 and len(tags) == 3
                assert len(set(turns(cycle))) == 9
                seen.add(cycle)
    return rows, tag, seen


def fixed(x):
    return x, x


def times(x, y):
    a, b = x
    c, d = y
    values = (a*c, a*d, b*c, b*d)
    return min(values), max(values)


def plus(x, y):
    return x[0]+y[0], x[1]+y[1]


def minus(x, y):
    return x[0]-y[1], x[1]-y[0]


def isum(values):
    result = (0, 0)
    for x in values:
        result = plus(result, x)
    return result


def dot(x, y):
    return isum(times(a, b) for a, b in zip(x, y))


def scale(a, x):
    return tuple(times(a, i) for i in x)


def difference(x, y):
    return tuple(minus(u, v) for u, v in zip(x, y))


def leg(i, j, shift, radius):
    d = sub(GEO.at(j, shift), GEO.pos[i])
    return tuple((x-2*radius, x+2*radius) for x in d)


def tensor(row, radius):
    (i, _), (j, g), *second = row
    p = leg(i, j, g, radius)
    a = dot(p, p)
    if not second:
        den = times(a, a)
        grad = {j: p, i: scale(fixed(-1), p)}
    else:
        k, h = second[0]
        q = leg(i, k, h, radius)
        b, c = dot(q, q), dot(p, q)
        ab = times(a, b)
        u = scale(b, difference(scale(a, q), scale(c, p)))
        v = scale(a, difference(scale(b, p), scale(c, q)))
        grad = {i: difference(scale(fixed(-1), u), v), j: u, k: v}
        den = times(times(ab, ab), minus(ab, times(c, c)))
    assert den[0] > 0
    return grad, (F(10**12, den[1]), F(10**12, den[0])), int(not second)


def evaluate(data, radius):
    rows, tag, seen = data
    cache = {r: tensor(rows[r], radius) for w in seen for r, g in w}
    totals = defaultdict(lambda: (F(0), F(0)))
    counts = Counter()
    for w in seen:
        a = {}
        coeff = fixed(F(9, 3*395))
        nbond = 0
        for r, g in w:
            if r in tag:
                i, _, val = tag[r]
                a[i] = val
            _, scalar, isbond = cache[r]
            coeff = times(coeff, scalar)
            nbond += isbond
        for (r, g), (s, h) in zip(w, w[1:]+w[:1]):
            left = {(i, add(g, j)) for i, j in rows[r]}
            right = {(i, add(h, j)) for i, j in rows[s]}
            common = left & right
            assert common and all(not 190 <= i < 250 or i % 5 for i, k in common)
            contraction = isum(
                times(dot(cache[r][0][i], cache[s][0][i]),
                      fixed(F(1, M_GE if i < 76 else M_SE))) for i, _ in common)
            coeff = times(coeff, contraction)
        triple = tuple(sorted(a))
        coeff = times(fixed(DELTA[triple]*prod(2*t-1 for t in a.values())), coeff)
        counts[triple, nbond] += 1
        totals[nbond] = plus(totals[nbond], coeff)
    assert counts == {((0, 1, 3), 0): 208, ((0, 1, 3), 1): 64,
                      ((4, 5, 7), 0): 224, ((4, 5, 7), 1): 64}
    return totals[0], totals[1]


class RoutingReview(unittest.TestCase):
    def test_grade_and_cuts(self):
        self.assertEqual(len(DELTA), 68)
        for k in (0, 1):
            weights = {s: w[k] for s, w in LAWS.items() if w[k]}
            self.assertEqual((sum(weights.values()), len(weights)), (720, 54))
            for i in TAGS:
                self.assertEqual(sum(v for s, v in weights.items() if i in s), 180)
        for i, j in combinations(TAGS, 2):
            self.assertEqual(sum(v for s, v in DELTA.items() if {i, j} <= set(s)), 0)
        counts = Counter()
        for s, (v, _) in LAWS.items():
            if v:
                primary, = (i for i, b in enumerate(mask(s)) if b)
                others = tuple(sum(r in s for r in (4*i+2, 4*i+3)) for i in range(3) if i != primary)
                counts[primary, others] += v
        for i in range(3):
            self.assertEqual([counts[i, pair] for pair in product((0, 1), repeat=2)], [64, 64, 64, 48])
        self.assertEqual(DELTA[0, 1, 3], F(1, 60))
        self.assertEqual(DELTA[4, 5, 7], F(1, 60))

    def test_mask_expansion(self):
        for addition in (True, False):
            for hard in (True, False):
                out = expanded(hard, addition)
                degree = 9 if addition else 3
                for j in range(degree+1):
                    self.assertEqual(sum(v for (i, _), v in out.items() if i == j), 720*comb(degree, j))
                    for m in product((0, 1), repeat=3):
                        self.assertEqual(out[j, m], out[j, tuple(sorted(m))])
                for j in range(13):
                    t = F(j, 12)
                    p = open_masks(out, t, addition)
                    for z in range(4):
                        if addition:
                            u, v = (1-t)**2*(1-t*t), (1-t)**3
                            a, b = u+(1-u)*z, v+(1-v)*z
                            target = F(z, 15)*(4*a*a+8*a*b+3*b*b)
                            if not hard:
                                target += v*(1-z)*b*b/10
                        else:
                            failure = (t+t*t)/2 + (0 if hard else (1-t)**3/10)
                            target = failure+(1-failure)*z
                        self.assertEqual(sum(x*z**sum(mask) for mask, x in p.items()), target)

    def test_first_spectral_gap(self):
        data = trace_words(395)
        self.assertEqual((len(data[0]), len(data[2])), (1510, 560))
        for r in (0, 1):
            a, b = evaluate(data, r)
            c = plus(a, b)
            if r == 0:
                self.assertEqual(c[0], c[1])
                self.assertLess(F("7.38959532e-31"), c[0])
                self.assertLess(c[1], F("7.38959534e-31"))
                self.assertTrue(F("195.95937") < -a[0]/b[0] < F("195.95938"))
            else:
                self.assertGreater(c[0], F("8.8e-32"))
                self.assertLess(c[1], F("1.4e-30"))
            print("coordinate radius in microangstroms", r, "angle-only", tuple(map(float, a)),
                  "one length row", tuple(map(float, b)), "combined", tuple(map(float, c)))


if __name__ == "__main__":
    unittest.main()
