"""Three-coordinate Se sensitivity witnesses on the archived Antipas coordinates.
The selected graphs are mathematical counterexamples, not inferred networks.
"""
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import argparse
import json

if __package__:
    from . import gese_partition as gp, gese_valence_positive as vp
    from . import gese_valence_angles as va
else:
    import gese_partition as gp
    import gese_valence_positive as vp
    import gese_valence_angles as va


def edges(records):
    v = {(i-1, j-1) for i, j in records}
    assert len(v) == len(records) and all(0 <= i < j < 3000 for i, j in v)
    return v


# Archive IDs (1-based) in the following declarations only.
DEL = edges([(885, 1513), (1307, 1905)])
ADD = edges([(885, 1307), (1513, 1905)])
TRIANGLES = edges([(13, 885), (13, 1307), (245, 1513), (245, 1905)]) | ADD
PATH = (2024, 884, 1194, 510, 1955, 2531)
LINK = edges([sorted(p) for p in zip(PATH, PATH[1:])])
INPUT = Path(__file__).with_suffix('.json')


def degree(E):
    return Counter(i for e in E for i in e)


def cases():
    d = json.loads(INPUT.read_text())
    assert d['sha256'] == gp.CSV_HASH
    pos, extra = edges(d['positive']), edges(d['additional'])
    assert DEL | LINK <= pos and not ADD & pos
    neg = pos-DEL | ADD
    assert TRIANGLES <= neg and not extra & (pos | neg)
    V = set(range(3000))
    full, half = ({v-1 for v in d[k]} for k in ('full', 'half'))
    assert full | half <= V and not full & half
    assert degree(pos) == degree(neg)
    return pos, neg, extra, d['limit'], full, half


def degree_and_angles(cell, rows):
    stars, bars = gp.stars_bars(cell, rows)
    D = Counter((cell.ge[i], len(star)) for i, star in enumerate(stars))
    assert not any(n > (4 if ge else 3) for ge, n in D)
    types = [sum(cell.ge[j] for j, _, _ in star)
             for i, star in enumerate(stars) if not cell.ge[i] and len(star) == 3]
    counters = {}
    for lo, hi, ge in [(60, 150, (60, 150)), (70, 140, (90, 130))]:
        bad = Counter()
        for i, star in enumerate(stars):
            for (_, _, x), (_, _, y) in combinations(star, 2):
                if not va.compatible(x, y, ge if cell.ge[i] else (lo, hi)):
                    bad[i] += 1
        counters[str(lo)] = [len(bad), sum(bad.values())]
    sel = {(i, j) for _, i, j, _ in rows}
    short = {(i, j) for _, i, j, _ in gp.contacts(cell, 2_900_000)}
    return dict(Ge=[D[True, i] for i in range(5)], Se=[D[False, i] for i in range(4)],
                Ge_neighbors_at_trico=[types.count(k) for k in range(4)],
                bad_center_angles=counters, contacts=len(rows),
                short_unused=len(short-sel), over_290=len(sel-short),
                over_300=sum(d > 3_000_000**2 for d, *_ in rows),
                max_id=[i+1 for i in rows[-1][1:3]], max_sq=rows[-1][0])


def same_local_data(c, pos, neg, extra, table):
    assert pos ^ neg == DEL | ADD
    deg = degree(pos)
    T = {i for i, n in deg.items() if not c.ge[i] and n == 3}
    assert len(T) == 16
    S = set(degree(DEL))
    assert not T & S and all(deg[i] == 2 for i in S)
    assert all(not c.ge[i] for i in S)
    assert not set(degree(extra)) & (S | T)
    assert not any((i in S or j in S) for i, j in (pos-DEL | extra) if i >= 600)
    assert degree(pos | extra) == degree(neg | extra)
    assert not any(i in T and j in T for i, j in pos)
    assert all(i >= 600 or j >= 600 for i, j in pos | neg | extra)
    extended = degree(pos | extra)
    assert all(extended[i] <= (4 if c.ge[i] else 2+(i in T)) for i in range(3000))
    def se(E):
        return list(gp.connected({i for i in degree(E) if not c.ge[i]},
                                 [(i, j, table[i, j][1]) for i, j in E if not c.ge[i]]))
    answer = []
    for add in (set(), extra):
        P, Q = se(pos | add), se(neg | add)
        assert not any(g for V, _, g in P+Q)
        H = Counter(len(V) for V, _, _ in P)
        assert H == Counter(len(V) for V, _, _ in Q)
        answer.append(sorted(H.items()))
    def gain(i, j):
        return table[i-1, j-1][1] if i < j else gp.times(-1, table[j-1, i-1][1])
    def total(V):
        t = gp.ZERO
        for i, j in zip(V, V[1:]):
            t = gp.add(t, gain(i, j))
        return t
    assert total((13, 885, 1307, 13)) == total((245, 1513, 1905, 245)) == gp.ZERO
    assert total((13, 885, 1513, 245)) == total((13, 1307, 1905, 245))
    return T, answer


def max_fill(c, pos, extra, table, full, half, T):
    """Upper bounds allowing even nonperiodic completions of a fixed core."""
    V = set(range(3000))
    d = degree(pos)
    idle = V-set(d)
    cap = {i: (4 if c.ge[i] else 2+(i in T))-d[i] for i in V}
    eligible = {(i, j): h for (i, j), (sq, h) in table.items()
                if cap[i] and cap[j] and not (c.ge[i] and c.ge[j])
                and (i, j) not in pos}
    assert all(not cap[i] or not cap[j] for i, j in DEL | ADD)
    assert extra <= eligible.keys()
    adjacent = defaultdict(list)
    for i, j in eligible:
        adjacent[i].append(j)
        adjacent[j].append(i)
    missing = sum(not adjacent[i] for i in idle)
    sole = Counter(adjacent[i][0] for i in idle if len(adjacent[i]) == 1)
    defects = [(i+1, k, cap[i]) for i, k in sorted(sole.items()) if k > cap[i]]
    assert all(not c.ge[i] for i in idle if not adjacent[i])
    upper = 3000-missing-sum(k-w for _, k, w in defects)
    assert len(degree(pos | extra)) == upper
    zero = V-full-half
    u = sum(cap[i] for i in full)
    v = sum(i in zero and j in zero for i, j in eligible)
    vals = []
    for B, _, H in gp.connected(half, [(i, j, h) for (i, j), h in eligible.items()
                                          if i in half and j in half]):
        assert not H
        G = set(B)
        cost = sum(cap[i] for i in G)
        cost += sum((i in G and j in zero) or (j in G and i in zero) for i, j in eligible)
        vals.append(cost)
    assert u+v+sum(m//2 for m in vals) == len(extra)
    return dict(edges=len(eligible), forced_isolated=missing, overfull=defects,
                covered=upper, charge=[u, v, vals], added=len(extra))



def positive_support(exe, c, E, table, sheet):
    ids = sorted(degree(E))
    lookup = {i: k for k, i in enumerate(ids)}
    S = []
    for i, j in sorted(E):
        d, g = table[i, j]
        h = gp.lift(c.box, g)
        x = gp.add(gp.sub(c.x[j], c.x[i]), h)
        assert gp.dot(x, x) == d
        a, b = lookup[i], lookup[j]
        S.append((a, b, g, c.x[i], h, x, a, b))
    r, used = gp.stress(exe, S, len(ids))
    assert r == 6*len(ids) and len(used) == len(E)
    B, = list(gp.connected(range(len(ids)), [S[k][:3] for k in used]))
    _, lifts, G = B
    if sheet:
        assert all(v[2] == 0 for v in G)
        assert gp.spans_lattice(set(G) | {(0, 0, 1)})
        h = gp.ZERO
        for i, j in zip(PATH, PATH[1:]):
            i, j = i-1, j-1
            h = gp.add(h, table[i, j][1] if i < j else gp.times(-1, table[j, i][1]))
        z = lifts[lookup[PATH[0]-1]][2]+h[2]-lifts[lookup[PATH[-1]-1]][2]
        assert abs(z) == 1
    else:
        assert gp.spans_lattice(G)
    return dict(active=len(ids), rank=r, supported=len(used), gains=sorted(G))


def periodic(exe, c, rows, label):
    """Upper bounds from actual lifted rigid fields in a periodic motion."""
    st, bars = gp.stars_bars(c, rows)
    cert = gp.certify(exe, c, rows)
    if label == 'negative':
        assert not cert.pinned and not cert.locked
    r0, vec = vp.bar_rank(exe, c, bars, False)
    r6, _ = vp.bar_rank(exe, c, bars, True)
    omega = [gp.spin(i, [(j, gp.ZERO, d) for j, _, d in arms], vec)
             for i, arms in enumerate(st)]
    locked = [(i, j, g) for _, i, j, g in rows
              if omega[i] is not None and omega[i] == omega[j]]
    cross = len(rows)-len(locked)
    parts = list(gp.connected(range(len(st)), locked))
    freedom, strain, wrapped = 0, 0, []
    for B, _, cycles in parts:
        if not cycles:
            freedom += 6
            continue
        h = next(iter(cycles))
        normals = [gp.cross(h, k) for k in cycles if gp.cross(h, k) != gp.ZERO]
        dim = 1
        if normals:
            dim = 3 if any(gp.dot(normals[0], k) for k in cycles) else 2
        freedom += 4 if dim == 1 else 3
        strain += dim*(dim+1)//2
        wrapped.append((len(B), dim))
    gauge = sum((3, 1, 0)[min(2, len(s))] for s in st)
    assert r0 == 3*len(st) - freedom + 5*cross + gauge
    if label in ('negative', 'sheet'):
        assert r6 == r0+strain and strain == (1 if label == 'negative' else 3)
    report = degree_and_angles(c, rows)
    report.update(layer=label, r0=r0, r6=r6, gauge=gauge, wrapped=wrapped,
                  q=r6-r0, pinned=len(cert.pinned), locked=len(cert.locked),
                  laurent_rank=cert.rank, blocks=len(cert.blocks), cross=cert.cross)
    return report


def run(exe, image=False):
    pos, neg, extra, limit, full, half = cases()
    c = gp.antipas(image)
    table = {(i, j): (d, h) for d, i, j, h in gp.contacts(c, limit)}
    assert pos | neg | extra <= table.keys()
    T, hist = same_local_data(c, pos, neg, extra, table)
    sheet = pos-LINK
    result = dict(box=c.name, trico=sorted(i+1 for i in T), Se_components=hist,
                  maximum=max_fill(c, pos, extra, table, full, half, T),
                  positive=positive_support(exe, c, pos, table, False),
                  sheet=positive_support(exe, c, sheet, table, True), readings=[])
    for ext in (set(), extra):
        readings = {}
        for label, E in [('negative', neg), ('positive', pos), ('sheet', sheet)]:
            rows = sorted((table[i, j][0], i, j, table[i, j][1]) for i, j in E | ext)
            readings[label] = periodic(exe, c, rows, label)
        P, L = readings['positive'], readings['sheet']
        assert P['r6'] == L['r6']+5*len(LINK)+P['gauge']-L['gauge']
        assert P['q'] == 4
        result['readings'].append(readings)
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('solver', type=Path)
    args = ap.parse_args()
    for image in (False, True):
        print(json.dumps(run(args.solver.resolve(), image), sort_keys=True))


if __name__ == '__main__':
    main()
