"""Fixed-composition Se->Ge replacement. Standalone arithmetic and geometry audit.

Run from the project root with python3 -B research/substitution_law.py.
The mechanical checks use integer coordinates, squared distances and exact rank
lower bounds over a prime field. They do not import the template generator,
its proposed edge list, or its structural rank routine.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
import json
from math import comb, log, sqrt
from pathlib import Path

COORDS = Path(__file__).resolve().parent / "data/spatial/composition_onset.json"
RATIO = F(623, 143)
A, B = F(7, 20), F(11, 100)
S = F(8, 5)
Q_LO, Q_HI = F(216, 1000), F(3473, 10000)
Q_MC = F(24881182, 10**8)  # Wang et al., Phys. Rev. E 87, 052107 (numerical)


def favor(p, r):
    """Multiply the odds of a Bernoulli variable by r."""
    return r*p/(1+(r-1)*p)


def thresholds(q, r=RATIO):
    """Critical atomic fractions when external gates are favored or ordinary."""
    return ((76+3*q+5*favor(q, 1/r))/388,
            (76+5*q+3*favor(q, r))/388)


def selectivity(q, s=S):
    ordinary = (s-3*q)/5
    if not (0 < ordinary < 1 and 0 < q < 1):
        raise ValueError("both classes must be unsaturated")
    return q*(1-ordinary)/((1-q)*ordinary)


def cost(q, s=S):
    """Dimensionless fixed-composition mixing-entropy cost per labelled cell."""
    def h(t):
        return -float(t)*log(float(t))-float(1-t)*log(float(1-t))
    return 8*h(s/8)-3*h(q)-5*h((s-3*q)/5)


def canonical_weights(n, k, r=RATIO):
    """Unnormalised weights at fixed k. Index is the favored-class count."""
    return {j: comb(3*n, j)*comb(5*n, k-j)*r**j
            for j in range(max(0, k-5*n), min(k, 3*n)+1)}


def paired(bits):
    """Exchange the external class (0,1,2) and the inner class (3,6,7)."""
    return tuple(bits[i] for i in (3, 6, 7, 0, 4, 5, 1, 2))


def ge_distances(d):
    """Nominal unordered Ge pairs per cell, all potential positions.

    Distances squared in integer micro-Angstrom units. At radii below L/2
    there is at most one image. The two labels are -1 for a fixed Ge or
    0..7 for a switching site.
    """
    x, length = d["R"], d["L"]
    ids = [*range(76), *range(190, 230, 5)]
    label = lambda i: -1 if i < 76 else (i-190)//5
    for i, j in combinations(ids, 2):
        w = [(a-b+length//2) % length-length//2 for a, b in zip(x[i], x[j])]
        yield dot(w, w), label(i), label(j)


def shells(d):
    pairs = list(ge_distances(d))
    assert min(q for q, i, j in pairs if i >= 0) > 6387802**2
    counts = []
    for lower, upper in [(4517000, 4650000), (3200000, 3400000)]:
        c = [0]*9
        for q, i, j in pairs:
            for t in (lower, upper):
                assert q < (t-2500)**2 or q > (t+2500)**2
            if lower**2 < q < upper**2:
                assert i == -1
                c[1+j] += 1
        counts.append(tuple(c))
    assert counts == [(21, 1, 1, 1, 0, 0, 0, 0, 0),
                      (5, 0, 0, 0, 1, 0, 0, 1, 1)]
    return counts


def histogram(k):
    return {1: 114+4*k, 2: 8-k, 3: 8-k, 6: 3, 7: 12, 8: 7}


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def cross(a, b):
    x, y, z = a
    i, j, k = b
    return y*k-z*j, z*i-x*k, x*j-y*i


def rank(rows, prime=1000003):
    """Column echelon by sparse dictionary updates, exact modulo prime."""
    base = {}
    for row in rows:
        w = {i: x % prime for i, x in enumerate(row) if x % prime}
        while w:
            j = min(w)
            if j not in base:
                inv = pow(w[j], -1, prime)
                base[j] = {k: v*inv % prime for k, v in w.items()}
                break
            c = w[j]
            for k, v in base[j].items():
                t = (w.get(k, 0)-c*v) % prime
                if t:
                    w[k] = t
                else:
                    w.pop(k, None)
    return len(base)


def length_rows(xyz, pairs, moving):
    """Lengths of edges and opposite sides of angles in a fixed patch."""
    for i, j in pairs:
        v = sub(xyz[i], xyz[j])
        row = [0]*(3*len(moving))
        for k, sign in ((i, 1), (j, -1)):
            if k in moving:
                c = 3*moving[k]
                row[c:c+3] = [sign*x for x in v]
        yield row


def read_geometry():
    d = json.loads(COORDS.read_text())
    assert (d["scale"], d["N"], d["L"]) == (10**6, 388, 22448700)
    assert len(d["core"]) == 114 and len(d["gates"]) == 8
    assert [tuple(g) for _, g in d["gates"]] == [
        (1, 0, 0), (0, 1, 0), (0, 0, 1)]+[(0, 0, 0)]*5
    assert Counter(m for i, j, g, m in d["chains"]) == {6: 3, 7: 12, 8: 7}
    return d


def contacts(d):
    """Check the entire possible pair list, including neighboring cell choices.

    Only 388 atoms are present in any one labelled cell. Sites 388..403
    represent alternate positions for two Se atoms per gate. For unrelated
    cells the choices are independent, including for one and the same gate.
    """
    x, length = d["R"], d["L"]
    z = (0, 0, 0)
    edges = set()
    excluded = set()
    def bond(i, j, gain=z):
        assert i != j
        edges.add((i, j, tuple(gain)) if i < j
                  else (j, i, tuple(-t for t in gain)))
    for h, (i, j) in enumerate(d["core"]):
        bond(i, 76+h)
        bond(j, 76+h)
    for h, ((i, j, k, l), g) in enumerate(d["gates"]):
        w = 190+5*h
        v = 388+2*h
        bond(i, w+1)
        bond(j, w+2)
        bond(w, w+1)
        bond(w, w+2)
        bond(w+3, w+4)
        for u in (w+3, v):
            bond(u, k, g)
            bond(u+1, l, g)
        bond(w, v)
        bond(w, v+1)
        excluded.update(product([w+3, w+4], [v, v+1]))
    t = 230
    for i, j, g, m in d["chains"]:
        bond(i, t)
        for a in range(t, t+m-1):
            bond(a, a+1)
        bond(t+m-1, j, g)
        t += m
    assert t == 388
    seen = set()
    lo, hi, sep = length**2, 0, length**2
    assert length > 2*3000000
    for i, j in combinations(range(404), 2):
        u = sub(x[i], x[j])
        g = tuple((v+length//2)//length for v in u)
        v = tuple(q-s*length for q, s in zip(u, g))
        r = dot(v, v)
        if g == z and (i, j) in excluded:
            continue
        if r <= 2750000**2:
            lo, hi = min(lo, r), max(hi, r)
            seen.add((i, j, g))
        else:
            sep = min(sep, r)
    assert seen == edges, (seen-edges, edges-seen)
    assert 2354262**2 <= lo <= hi <= 2357001**2
    assert sep > 2975872**2
    return lo, hi, sep


def check_motion(d, prime=1000003):
    """Verify the exact kernels needed to compare active and inactive links."""
    x, length = d["R"], d["L"]
    def shifted(i, g):
        return tuple(t+length*h for t, h in zip(x[i], g))
    core = []
    links = [[] for _ in range(190)]
    for h, (i, j) in enumerate(d["core"]):
        for a in (i, j):
            core.append((a, 76+h))
            links[a].append(76+h)
            links[76+h].append(a)
    for i, js in enumerate(links):
        vec = [sub(x[j], x[i]) for j in js]
        if i < 76:
            assert len(js) == 3 and dot(cross(*vec[:2]), vec[2]) != 0
        else:
            assert len(js) == 2
        for j, k in combinations(js, 2):
            assert any(cross(sub(x[j], x[i]), sub(x[k], x[i])))
            core.append((j, k))
    assert len(core) == 570
    cr = rank(length_rows(x, core, {i: i for i in range(190)}), prime)
    assert cr == 564
    used = []
    def endpoint(i, point, center):
        used.append(i)
        for j in links[i]:
            assert any(cross(sub(point, center), sub(x[j], x[i])))
    gates = []
    for h, ((i, j, k, l), g) in enumerate(d["gates"]):
        w = 190+5*h
        v = 388+2*h
        endpoint(i, x[w+1], x[i])
        endpoint(j, x[w+2], x[j])
        for b, t in ((k, 0), (l, 1)):
            endpoint(b, x[v+t], shifted(b, g))
            for a in (w+3+t, v+t):
                assert all(any(cross(sub(x[a], shifted(b, g)), sub(x[c], x[b])))
                           for c in links[b])
        # The four inner Se and the four terminal Ge are in two rigid bodies.
        # Only W (free translation) and the second body's infinitesimal motion
        # need be unknown after fixing the first body.
        y = [x[w], x[w+1], x[w+2], x[v], x[v+1],
             x[i], x[j], shifted(k, g), shifted(l, g)]
        for t in range(1, 5):
            assert any(cross(sub(y[0], y[t]), sub(y[t+4], y[t])))
        for a, b in combinations(range(1, 5), 2):
            assert any(cross(sub(y[a], y[0]), sub(y[b], y[0])))
        inactive = (shifted(k, g), x[w+3], x[w+4], shifted(l, g))
        for a, b, c in zip(inactive, inactive[1:], inactive[2:]):
            assert any(cross(sub(a, b), sub(c, b)))
        rows = []
        for a, b in [*combinations(range(5), 2), *((0, t) for t in range(5, 9))]:
            row = [0]*9
            for j0, j1 in ((a, b), (b, a)):
                dv = sub(y[j0], y[j1])
                if j0 == 0:
                    row[:3] = list(dv)
                if j0 in (3, 4, 7, 8):
                    rot = cross(y[j0], dv)
                    for t, c in enumerate((*dv, *rot)):
                        row[t+3] += c
            rows.append(row)
        r = rank(rows, prime)
        assert r == 9
        gates.append(r)
    t = 230
    chains = []
    for i, j, g, m in d["chains"]:
        endpoint(i, x[t], x[i])
        endpoint(j, x[t+m-1], shifted(j, g))
        y = [x[i], *x[t:t+m], shifted(j, g)]
        for a, b, c in zip(y, y[1:], y[2:]):
            assert any(cross(sub(a, b), sub(c, b)))
        pairs = ([(a, a+1) for a in range(1, m)] +
                 [(a, a+2) for a in range(m)])
        r = rank(length_rows(y, pairs, {a: a-2 for a in range(2, m)}), prime)
        assert r == 2*m-1
        chains.append(r)
        t += m
    assert sorted(used) == list(range(76))
    return cr, gates, chains


def main():
    d = read_geometry()
    bounds = contacts(d)
    print("Ge-Ge shell counts", shells(d))
    print("Distance extrema in squared coordinate units", bounds)
    print("Bond extremes and nearest nonbond in A",
          *(sqrt(r)/d["scale"] for r in bounds))
    print("Core rank, gate ranks, chain ranks", check_motion(d))
    print("q, r_crit, log r_crit, x_A (%), x_B (%), gap (pp), cost per cell")
    for q in (Q_LO, Q_MC, Q_HI):
        ca, cb = thresholds(q)
        row = (q, selectivity(q), log(selectivity(q)), 100*ca, 100*cb,
               100*(cb-ca), cost(q))
        print(" ".join(f"{float(v):.9f}" for v in row))


if __name__ == "__main__":
    main()
