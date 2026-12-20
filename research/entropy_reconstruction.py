"""Finite certificates for Theorems 80 and 81. Only the Python standard library.

All distance tests are exact comparisons in integer micro-Angstroms.
The file contains no percolation estimates or Monte Carlo classification.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import prod

if __package__:
    from .pair_selection import data, ge_places, d2, add, mul, Z, AXES
else:
    from pair_selection import data, ge_places, d2, add, mul, Z, AXES

BANDS = (3315252, 3527091, 3358421, 3864701, 3596967, 4458318,
         4118020, 4257522, 4157949)
# Rows multiply [1,1,1,G(R_1)-c_1,...,G(R_9)-c_9]. Denominator 4.
WEIGHTS = ((-3, 2, -4, 6, -12, 3, -8, 7, 2, -8, -1, 11),
           (6, 8, 8, 4, -16, 10, -12, 6, 0, -4, -2, 10))
BAND_GUARD = 11000
FOUR = ((8631, 11615, 11806, 12574, 13669, 10693),
        (8315, 13440, 19031, 11245, 14962, 20162))
QUAD_GUARD = 200000
X, Y, _ = AXES
TEMPLATE = (
    ((205, Z), (210, X), (195, Y), (215, Z)),
    ((200, Z), (220, Z), (205, mul(-1, X)), (225, mul(-1, Y))))
SUPPORT = tuple(tuple((pos, (label-190)//20) for label, pos in row) for row in TEMPLATE)


@lru_cache(maxsize=1)
def universe():
    d = data()
    p, L = ge_places(d), d["L"]
    span = max(max(z)-min(z) for z in zip(*p.values()))
    assert 3*L-span > max(max(row) for row in FOUR)*1000+QUAD_GUARD
    assert max(BANDS)+BAND_GUARD < max(FOUR[0])*1000
    copies = tuple((j, g, add(y, mul(L, g)))
                   for g in product(range(-2, 3), repeat=3)
                   for j, y in p.items())
    return p, copies


@lru_cache(maxsize=1)
def bands():
    """[constant, candidate coefficients] in the order of BANDS."""
    p, copies = universe()
    table = [[0]*13 for _ in BANDS]
    lo = [(r-BAND_GUARD)**2 for r in BANDS]
    hi = [(r+BAND_GUARD)**2 for r in BANDS]
    mx = max(hi)
    for i, x in p.items():
        for j, g, y in copies:
            if i > j or (i == j and g <= Z):
                continue
            if i >= 190 and g == Z and (i-190)//20 == (j-190)//20:
                continue  # Mutually exclusive choices for the same directed edge.
            k = (x[0]-y[0])**2+(x[1]-y[1])**2+(x[2]-y[2])**2
            if k > mx:
                continue
            assert i < 190  # No two coexisting candidates in range.
            for a, row in enumerate(table):
                assert k < lo[a] or k > hi[a]
                if k < lo[a]:
                    row[0 if j < 190 else 1+(j-190)//5] += 1
    return tuple(map(tuple, table))


def inverse_rows():
    m = [tuple(int(i == j//4) for j in range(12)) for i in range(3)]
    m.extend(r[1:] for r in bands())
    return tuple(tuple(Fraction(sum(c*z for c, z in zip(w, col)), 4)
                       for col in zip(*m)) for w in WEIGHTS)


@lru_cache(maxsize=2)
def tetra(k):
    """No chemical assumptions for the negative part: allow all 88 Ge slots."""
    p, copies = universe()
    r = tuple(1000*x for x in FOUR[k])
    lo, hi = [(t-QUAD_GUARD)**2 for t in r], [(t+QUAD_GUARD)**2 for t in r]
    hits = []
    for i, x in p.items():
        near = [[], [], []]
        for j, g, y in copies:
            a = (x[0]-y[0])**2+(x[1]-y[1])**2+(x[2]-y[2])**2
            if lo[0] <= a <= hi[0]:
                near[0].append((j, g, y))
            if lo[1] <= a <= hi[1]:
                near[1].append((j, g, y))
            if lo[2] <= a <= hi[2]:
                near[2].append((j, g, y))
        for j, g, y in near[0]:
            for m, h, z in near[1]:
                if not lo[3] <= d2(y, z) <= hi[3]:
                    continue
                for n, f, a in near[2]:
                    if lo[4] <= d2(y, a) <= hi[4] and lo[5] <= d2(z, a) <= hi[5]:
                        hits.append(((i, Z), (j, g), (m, h), (n, f)))
                        for t, (u, v) in zip(r, combinations((x, y, z, a), 2)):
                            assert (t-500)**2 <= d2(u, v) <= (t+500)**2
    return tuple(hits)


def graph(k, dual):
    """Primal or dual spin endpoints. Dual cells are labelled by lower left."""
    out = []
    for n, i in SUPPORT[k]:
        if dual:
            out.append((n, add(n, mul(-1, AXES[1-i]))))
        else:
            out.append((n, add(n, AXES[i])))
    return tuple(out)


def signs(k, dual):
    edges = graph(k, dual)
    nodes = sorted({v for e in edges for v in e})
    ans = Counter()
    for values in product((-1, 1), repeat=len(nodes)):
        m = dict(zip(nodes, values))
        ans[tuple(m[u]*m[v] for u, v in edges)] += 1
    return ans


def readout(k, dual, p, a):
    """Frequency per 395-atom cell with independent fair choice within each pair."""
    law = signs(k, dual)
    plus = [int((j-190)//5 % 4 < 2) for j, _ in TEMPLATE[k]]
    mass = 0
    for w, count in law.items():
        mass += count*prod(p+a*s if d else 1-p-a*s for s, d in zip(w, plus))
    return mass/(16*sum(law.values()))


def partition_words(n=4):
    # First occurrence in a partition is labelled by the next unused integer.
    for w in product(range(n), repeat=n):
        if all(x <= max(w[:i], default=-1)+1 for i, x in enumerate(w)):
            yield w


def cycles(w, selected):
    """Cyclomatic number after identifying the boundary vertices."""
    comp = list(w)
    total = 0
    for i, b in enumerate(selected):
        if not b:
            continue
        u, v = comp[i], comp[(i+1) % len(w)]
        if u == v:
            total += 1
        else:
            comp = [u if a == v else a for a in comp]
    return total


def top_coefficient(w):
    return sum((-1)**sum(x)*cycles(w, x) for x in product(range(2), repeat=4))


if __name__ == "__main__":
    for r, row in zip(BANDS, bands()):
        print(r, row)
    print("two rows", inverse_rows())
    for k in range(2):
        print(FOUR[k], tetra(k))
        for dual in (False, True):
            print(k, dual, sorted(signs(k, dual).values()))
    print("square coefficient", Counter(top_coefficient(w) for w in partition_words()))
