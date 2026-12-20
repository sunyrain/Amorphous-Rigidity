"""Theorem 79. Fixed Ge counts, pair statistics and rank, with a triangle test.

Uses independent integer calculations for triangle identification. Coordinates
are measured in micro-Angstroms and never reduced modulo the cell in a patch.
"""
from fractions import Fraction as F
from collections import Counter
from itertools import product, combinations
import json
from math import prod, sqrt
from pathlib import Path

SOURCE = Path(__file__).resolve().parent / "data/spatial/composition_onset_series.json"
Z = (0, 0, 0)
AXES = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
N = 395
A, B, C = 22271000, 23005000, 40035000
GUARD = 29500


def add(v, w):
    return tuple(a+b for a, b in zip(v, w))


def mul(k, v):
    return tuple(a*k for a in v)


def d2(i, j):
    return sum((a-b)**2 for a, b in zip(i, j))


def data():
    d = json.loads(SOURCE.read_text())
    assert d["L"] == 22448700 and d["scale"] == 10**6 and len(d["gates"]) == 12
    assert len(d["alternates"]) == 14
    extra = [2]*3+[1]+[0]*10
    lens = []
    for paths, inc in zip(d["alternates"], extra):
        pick = paths[(0, -1, 1, -2, 2).index(inc)]
        assert len(pick) == len(paths[0])+inc
        lens.append(len(pick))
    assert sum(lens)+250 == N
    assert Counter(lens) == {12: 3, 11: 1, 10: 8, 9: 2}
    assert sum(m-5 for m in lens) == 75
    return d


def parity(q):
    """Triple on a main line. q = probability of three open edges."""
    assert F(1, 6) <= q <= F(3, 8)
    y = (24*q-4)/5
    return {b: F(5, 24)*(y if sum(b) % 2 else (1-y))
            + F(1, 6)*(b == (1, 1, 1)) for b in product(range(2), repeat=3)}


def loop(p):
    """The four random edges of a disconnected square."""
    assert 0 <= p <= 1
    return {b: (p if sum(b) % 2 == 0 else 1-p)*F(1, 8)
            for b in product(range(2), repeat=4)}


def line(d):
    return [(mul(t, AXES[d]), d) for t in range(3)]


def square(z):
    # Edges in order bottom, right, left and top.
    return [((1, 1, z), 0), ((2, 1, z), 1), ((1, 1, z), 1), ((1, 2, z), 0)]


def vertices(edges):
    return {v for pos, d in edges for v in (pos, add(pos, AXES[d]))}


def verify_blocks():
    main = set().union(*(vertices(line(i)) for i in range(3)))
    main = {tuple(v % 3 for v in pos) for pos in main}
    assert len(main) == 7
    for z in range(3):
        p = vertices(square(z))
        assert len(p) == 4 and not main & p
        main |= p
    assert len(main) == 19
    assert len(set(sum((line(i)+square(i) for i in range(3)), []))) == 21


def ge_places(d):
    return {i: tuple(d["R"][i]) for i in
            [*range(76), *range(190, 250, 5)]}


def triangle(d):
    """Enumerate all ordered triples with the specified three side bands."""
    p, L = ge_places(d), d["L"]
    # Some coordinates are outside [0,L). Bound all relevant relative gains.
    span = max(max(y)-min(y) for y in zip(*p.values()))
    assert 3*L-span > max(A, B)+GUARD
    displacements = list(product(range(-2, 3), repeat=3))
    copies = [(k, g, add(y, mul(L, g))) for g in displacements for k, y in p.items()]
    result = []
    for j, y in p.items():
        first, last = [], []
        for k, g, x in copies:
            h = ((x[0]-y[0])**2+(x[1]-y[1])**2+(x[2]-y[2])**2)
            if (A-GUARD)**2 <= h <= (A+GUARD)**2:
                first.append((k, g, x))
            if (B-GUARD)**2 <= h <= (B+GUARD)**2:
                last.append((k, g, x))
        for (i, pi, u), (k, pk, v) in product(first, last):
            if (C-GUARD)**2 <= d2(u, v) <= (C+GUARD)**2:
                lengths = d2(u, y), d2(y, v), d2(u, v)
                assert all((t-400)**2 < h < (t+400)**2
                           for h, t in zip(lengths, (A, B, C)))
                result.append((i, j, k, pi, pk, lengths))
    assert len(result) == 1
    assert result[0][:5] == (245, 230, 235, (0, 0, -1), (0, 0, 1))
    return result[0]


def labels(j):
    """(direct slot, dangling-series slot). All bits in one family are local."""
    return j//2, 2+j%2


CHOICES = [(0, 1, 1), (0, 1, 1), (1, 1, 3)]
LOOP_CHOICES = (3, 3, 0, 0)


def line_slots(ax, bits):
    return tuple(labels(j)[1-b] for b, j in zip(bits, CHOICES[ax]))


def candidates(ax, d):
    for b in product((0, 1), repeat=3):
        pts = [add(d["R"][190+5*(4*k+i)], mul(d["L"], j))
               for (j, k), i in zip(line(ax), line_slots(ax, b))]
        sign = prod(1 if h else -1 for h in b)
        yield sorted(d2(x, y) for x, y in combinations(pts, 2)), sign


def wedge(ax, d):
    """Signed count for a connected three-Ge set at a 26 A threshold."""
    z = 0
    for r, sign in candidates(ax, d):
        assert r[1] < 23500000**2 or r[1] > 28500000**2
        z += sign*(r[1] < 26000000**2)
    return z


def neighborhoods(d, rows, states):
    """Smallest squared separation of any two variables' moving slots."""
    sets = []
    for (n, k), t in zip(rows, states):
        values = []
        for i in labels(t):
            h = 4*k+i
            for slot in (190+5*h, 193+5*h, 194+5*h, 388+2*h, 389+2*h):
                values.append(add(d["R"][slot], mul(d["L"], n)))
        sets.append(values)
    return {(i, j): min(d2(a, b) for a in sets[i] for b in sets[j])
            for i, j in combinations(range(len(rows)), 2)}


def balls(d):
    """/2 times the two distances returned are sufficient ball radii."""
    from itertools import permutations
    a = [neighborhoods(d, line(i), CHOICES[i]) for i in range(3)]
    b = neighborhoods(d, square(0), LOOP_CHOICES)
    def dist(i, j):
        return b[min(i, j), max(i, j)]
    # A pair of balls can cover all four variables by (2+2) or (3+1).
    two = min(max(dist(i, j), dist(k, l)) for i, j, k, l in permutations(range(4)))
    three = min(max(dist(i, j), dist(j, k), dist(i, k))
                for i, j, k in combinations(range(4), 3))
    one_ball = min(max(row.values()) for row in a+[b])
    two_balls = min(two, three, min(min(row.values()) for row in a))
    assert one_ball > 24090000**2 and two_balls > 14930000**2
    return one_ball, two_balls


def triangular_count(q):
    """Count the identified ordered triple along the vertical line."""
    law = parity(q)
    total = F(0)
    for b, c in product(law, repeat=2):
        s = line_slots(2, b)+line_slots(2, c)
        for i in range(3):
            if s[i:i+3] == (3, 0, 1):
                assert i == 0 and b == (0, 1, 1)
                total += law[b]*law[c]
    # All lines except x=y=0 modulo 3 have no direct vertical gate.
    return total/27


def betabounds(q, n):
    """Tiny exact free-box cycle densities; rates here are coarse edge rates."""
    assert n in (1, 2)
    vertices = list(product(range(n), repeat=3))
    pairs = [(i, j) for i, j in combinations(vertices, 2) if d2(i, j) == 1]
    total = F(0)
    for bits in product(range(2), repeat=len(pairs)):
        parent = {v: v for v in vertices}
        def root(i):
            while parent[i] != i:
                i = parent[i]
            return i
        rank = 0
        for b, (i, j) in zip(bits, pairs):
            if b:
                i0, j0 = root(i), root(j)
                if i0 != j0:
                    rank += 1
                    parent[i0] = j0
        k = sum(bits)
        total += (k-rank)*q**k*(1-q)**(len(pairs)-k)
    val = total/F(n**3)
    return val, min(val+F(3, n), 3*q*q-q**3)


def gamma(q):
    return (24*q-4)/5


if __name__ == "__main__":
    d = data()
    verify_blocks()
    u = triangle(d)
    print("Unique ordered triple", u)
    print("Lengths in A", *(sqrt(i)*1.e-6 for i in u[-1]))
    print("26 A signed counts", [wedge(i, d) for i in range(3)])
    print("Bounds for one and two ball radii", *(sqrt(t)/2.e6 for t in balls(d)))
    for q in (F(1, 6), F(216, 1000), F(24881182, 10**8), F(3473, 10000), F(3, 8)):
        t = triangular_count(q)
        print("q, gamma, per-cell triangles", q, gamma(q), t, float(t))
