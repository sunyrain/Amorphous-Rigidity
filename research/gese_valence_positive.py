"""Integer verification of a deliberately chosen partial Ge--Se graph.

No recovery of the experimental bonding pattern is claimed. The only input
positions are from the archived Antipas RMC table. Read GESE_VALENCE_POSITIVE.md
for the separate one-period and generic infinite-cover implications.
"""
import argparse
import json
from collections import Counter
from itertools import combinations
from math import acos, degrees, prod, sqrt
from pathlib import Path
if __package__:
    from . import gese_partition as gp
else:
    import gese_partition as gp

CHAINS = Path(__file__).with_suffix('.json')


def parse(path=CHAINS):
    data = json.loads(path.read_text())
    assert data['sha256'] == gp.CSV_HASH
    for item in data['graphs']:
        routes = [tuple(i-1 for i in seq) for seq in item['chains']]
        yield item['name'], routes, item['limit'], item['affine']


def build(routes, limit, image=False):
    """Read the archived atoms, validate the chemistry and obtain lift gains."""
    base = gp.antipas(image)
    used, ge_degree, endpoints = set(), Counter(), Counter()
    for p in routes:
        assert 3 <= len(p) <= 6 and len(set(p)) == len(p)
        assert all(type(i) is int and 0 <= i < len(base.x) for i in p)
        assert p[0] < p[-1] and base.ge[p[0]] and base.ge[p[-1]]
        assert all(not base.ge[i] and i not in used for i in p[1:-1])
        used.update(p[1:-1])
        ge_degree.update((p[0], p[-1]))
        endpoints[p[0], p[-1]] += 7-len(p)
    assert all(2 <= d <= 4 for d in ge_degree.values())
    types = sorted(used | set(ge_degree))
    index = {a: i for i, a in enumerate(types)}
    ids = gp.Cell(base.name, 1, base.unit, base.box, [base.x[a] for a in types],
                  [base.ge[a] for a in types])
    rows = []
    seen = set()
    for p in routes:
        for u, v in zip(p, p[1:]):
            i, j = sorted((u, v))
            assert (i, j) not in seen
            seen.add((i, j))
            d = gp.sub(base.x[j], base.x[i])
            g = tuple(-((2*t+L)//(2*L)) for t, L in zip(d, base.box))
            d = gp.add(d, gp.lift(base.box, g))
            sq = gp.dot(d, d)
            assert 0 < sq <= limit**2 and 4*limit < min(base.box)
            rows.append((sq, index[i], index[j], g))
    short = {(i, j) for _, i, j, _ in gp.contacts(base, 2750000)}
    rad = Counter(len(p)-2 for p in routes)
    info = dict(box=base.name, Ge=len(ge_degree), Se=len(used), active=len(types),
                Ge_degrees=[sum(v == d for v in ge_degree.values()) for d in (2, 3, 4)],
                chains=[rad[t] for t in range(1, 5)], distinct_pairs=len(endpoints),
                clipped_capacity=sum(min(6, c) for c in endpoints.values()),
                edges=len(rows), omitted_275=len(short-seen), extra_275=len(seen-short),
                above_300=sum(d > 3000000**2 for d, *_ in rows))
    rows.sort()
    d, i, j, _ = rows[-1]
    info.update(last_sq=d, last_id=[1+types[i], 1+types[j]])
    return ids, rows, types, info


def bar_rank(exe, cell, bars, affine=True):
    """The rank of the bar matrix augmented by six engineering strains."""
    n = len(cell.x)
    perm = gp.ordering(n, ((i, j) for i, j, _, _ in bars))
    rows = []
    for i, j, _, d in bars:
        a, b = 3*perm[i], 3*perm[j]
        r = [(a+t, -v % gp.P) for t, v in enumerate(d) if v % gp.P]
        r.extend((b+t, v % gp.P) for t, v in enumerate(d) if v % gp.P)
        E = [v*v for v in d]+[d[t]*d[(t+1) % 3] for t in range(3)]
        r.extend((3*n+t, v % gp.P) for t, v in enumerate(E) if v % gp.P)
        rows.append(r if affine else [v for v in r if v[0] < 3*n])
    rk, v = gp.solve(exe, 3*n+6*int(affine), rows)
    return rk, [tuple(v[3*t:3*t+3]) for t in perm]


def periodic_lower(exe, cell, bars):
    return bar_rank(exe, cell, bars)[0]


def certify(exe, routes, limit, affine, image=False):
    cell, rows, types, report = build(routes, limit, image)
    n = len(types)
    stars, bars = gp.stars_bars(cell, rows)
    for i, adj in enumerate(stars):
        assert len(adj) in ((2, 3, 4) if cell.ge[i] else (2,))
    report['angle_minmax'] = []
    for species in (True, False):
        angles = [degrees(acos(gp.dot(a, b)/sqrt(gp.dot(a, a)*gp.dot(b, b))))
                  for i, arms in enumerate(stars) if cell.ge[i] == species
                  for (_, _, a), (_, _, b) in combinations(arms, 2)]
        report['angle_minmax'].append([round(min(angles), 2), round(max(angles), 2)])
    S = []
    for d, i, j, g in rows:
        h = gp.lift(cell.box, g)
        x = gp.add(gp.sub(cell.x[j], cell.x[i]), h)
        assert gp.dot(x, x) == d
        S.append((i, j, g, cell.x[i], h, x, i, j))
    rank, support = gp.stress(exe, S, n)
    assert rank == 6*n
    links = [S[k][:3] for k in support]
    comps = list(gp.connected(range(n), links))
    span = [grp for grp in comps if gp.spans_lattice(grp[2])]
    assert span
    atoms, _, gains = max(span, key=lambda a: len(a[0]))
    report.update(hinge_rows=5*len(rows), rank=rank, stress_dim=5*len(rows)-rank,
                  support=len(support), spanning_atoms=len(atoms),
                  spanning_Ge=sum(cell.ge[i] for i in atoms),
                  cycles=sorted(map(list, gains)))
    aug = periodic_lower(exe, cell, bars)
    if affine:
        assert aug == 3*n+3
    report.update(bar_rows=len(bars), augmented_lower=aug, augmented_upper=3*n+3)
    return report



# Constants here and in the JSON use archive IDs. Only arrays use 0-based indices.
POS = ((68, 1640, 73), (154, 1038, 293))
NEG = ((68, 1640, 154), (73, 1038, 293))
REMOVE = {(73, 1640), (154, 1038)}
ADD = {(73, 1038), (154, 1640)}
TRIANGLE = {68, 73, 154, 293, 1038, 1640, 2400, 2735, 2385, 2160, 2504}
JOINT = {73, 293, 1038, 2735, 2385, 2160, 2504}
ARMS = {760, 2850, 874, 1073, 1700}
SAMPLES = [(2, 3, 5), (7, 11, 13), (17, 19, 23), (29, 31, 37),
           (41, 43, 47), (53, 59, 61), (67, 71, 73), (79, 83, 89), (97, 101, 103)]


def exchanged(routes):
    out = list(routes)
    for bridge in POS:
        out.remove(tuple(i-1 for i in bridge))
    for bridge in NEG:
        out.append(tuple(i-1 for i in bridge))
    return sorted(out)


def as_pairs(routes):
    return {tuple(sorted(e)) for r in routes for e in zip(r, r[1:])}


def extra_data():
    data = json.loads(CHAINS.read_text())
    add = {(i-1, j-1) for i, j in data['additional']}
    assert len(add) == len(data['additional'])
    A, B = ({i-1 for i in data[k]} for k in ('full', 'half'))
    assert not A & B and A | B <= set(range(3000))
    return add, A, B


def cover_bound(routes, limit, image=False):
    """Maximum participation and edge counts conditioned on a fixed core."""
    a = gp.antipas(image)
    core = as_pairs(routes)
    incidence = Counter(i for e in core for i in e)
    rem = {i: 2+2*int(a.ge[i])-incidence[i] for i in range(len(a.x))}
    all_ids = set(rem)
    assert min(rem.values()) >= 0
    idle = all_ids - set(incidence)
    add, A, B = extra_data()
    C = all_ids - A - B
    candidates = {(i, j): (d, g) for d, i, j, g in gp.contacts(a, limit)
                  if (i, j) not in core and not (a.ge[i] and a.ge[j])
                  and rem[i] and rem[j]}
    assert add <= candidates.keys()
    neighbors = {i: [] for i in idle}
    for i, j in candidates:
        if i in idle:
            neighbors[i].append(j)
        if j in idle:
            neighbors[j].append(i)
    missing = sum(not v for v in neighbors.values())
    sole = Counter(v[0] for v in neighbors.values() if len(v) == 1)
    forced = sorted((i+1, sole[i], rem[i]) for i in sole if sole[i] > rem[i])
    cap_vertices = len(a.x)-missing-sum(n-b for _, n, b in forced)
    u = sum(rem[i] for i in A)
    w = sum(i in C and j in C for i, j in candidates)
    internal = [(i, j, g) for (i, j), (_, g) in candidates.items() if i in B and j in B]
    odd = []
    for group, _, gains in gp.connected(B, internal):
        assert not gains
        vtx = set(group)
        rhs = sum(rem[i] for i in group)
        rhs += sum((i in vtx and j in C) or (i in C and j in vtx) for i, j in candidates)
        odd.append((len(group), rhs))
    cap_edges = u+w+sum(t//2 for _, t in odd)
    final = Counter(i for e in core | add for i in e)
    assert all(final[i] <= 2+2*int(a.ge[i]) for i in all_ids)
    assert len(final) == cap_vertices and len(add) == cap_edges
    assert not any(i+1 in TRIANGLE | ARMS and i+1 not in {68}
                   for e in add for i in e)
    return dict(candidates=len(candidates), isolated=missing, forced=forced,
                labels=[len(A), len(B), len(C)], full=u, zero_zero=w, half=odd,
                max_active=cap_vertices, max_add=cap_edges, max_total=len(core)+cap_edges)


def assemble(routes, limit, image=False, augmented=False):
    c, rows, H, info = build(routes, limit, image)
    if not augmented:
        return c, rows, H
    c = gp.antipas(image)
    add, _, _ = extra_data()
    E = as_pairs(routes) | add
    rows = [r for r in gp.contacts(c, limit) if r[1:3] in E]
    assert len(rows) == len(E)
    return c, rows, list(range(len(c.x)))


def fixed_upper(stars, rows, v):
    """A periodic motion only proposes the partition. Count real rigid fields."""
    dr = [gp.spin(i, [(j, gp.ZERO, d) for j, _, d in arms], v)
          for i, arms in enumerate(stars)]
    keep = [(i, j, g) for _, i, j, g in rows
            if dr[i] is not None and dr[i] == dr[j]]
    m = len(rows)-len(keep)
    comps = list(gp.connected(range(len(stars)), keep))
    saved, wrap = 0, []
    for members, _, gains in comps:
        if not gains:
            saved += 6
        else:
            a = next(iter(gains))
            freedom = 3 if any(gp.cross(a, b) != gp.ZERO for b in gains) else 4
            saved += freedom
            wrap.append((len(members), freedom))
    gauge = sum((3, 1, 0)[min(2, len(s))] for s in stars)
    upper = 3*len(stars)-saved+5*m+gauge
    return upper, dict(components=len(comps), wrapping=wrap, remainder=m, gauge=gauge)


def response(exe, routes, limit, image=False, augmented=False, hard=False):
    c, rows, H = assemble(routes, limit, image, augmented)
    stars, bars = gp.stars_bars(c, rows)
    cert = gp.certify(exe, c, rows)
    r0, v = bar_rank(exe, c, bars, False)
    r6, _ = bar_rank(exe, c, bars, True)
    up, blocks = fixed_upper(stars, rows, v)
    assert up == r0
    if hard:
        assert r6 == r0+6
    else:
        assert not cert.pinned and not cert.locked
        # The all-balanced partition bounds even the affine-augmented rank.
        assert r6 == cert.rank and r6-r0 == 1
    deg = Counter((c.ge[i], len(s)) for i, s in enumerate(stars))
    assert all(deg[g, d] == 0 for g in (False, True)
               for d in range(3+2*int(g), 1+max(map(len, stars))))
    angles = [(g, degrees(acos(gp.dot(x, y)/sqrt(gp.dot(x, x)*gp.dot(y, y)))))
              for i, s in enumerate(stars) for g in (c.ge[i],)
              for (_, _, x), (_, _, y) in combinations(s, 2)]
    spans = []
    for species in (True, False):
        a = [x for g, x in angles if g == species]
        spans.append([round(min(a), 2), round(max(a), 2)])
    labels = {(H[i], H[j]) for _, i, j, _ in rows}
    short = {(i, j) for _, i, j, _ in gp.contacts(gp.antipas(image), 2750000)}
    return dict(Ge=[deg[True, d] for d in range(5)], Se=[deg[False, d] for d in range(3)],
                n=len(H), bonds=len(rows), bars=len(bars), max_sq=rows[-1][0],
                max_id=[1+H[rows[-1][1]], 1+H[rows[-1][2]]], angles=spans,
                omitted_275=len(short-labels), extra_275=len(labels-short),
                above_300=sum(d>3000000**2 for d, *_ in rows),
                fixed=blocks, rank0=r0, rank6=r6, q=r6-r0,
                twist=cert.twist, rank=cert.rank, B=len(cert.blocks), m=cert.cross,
                pin=len(cert.pinned), locked=len(cert.locked))


def changed_rows(c, pairs, H):
    """Index the two deleted bonds and their lost angles in the original cell."""
    selected = []
    def touches(i, j):
        return tuple(sorted((1+H[i], 1+H[j]))) in REMOVE
    for k, (_, i, j, g) in enumerate(pairs):
        if touches(i, j):
            assert g == gp.ZERO
            selected.append(k)
    assert len(selected) == 2
    stars, bars = gp.stars_bars(c, pairs)
    k = len(pairs)
    for i, s in enumerate(stars):
        for (j, g, _), (l, h, _) in combinations(s, 2):
            if touches(i, j) or touches(i, l):
                assert g == h == gp.ZERO
                selected.append(k)
            k += 1
    assert k == len(bars) and len(selected) == 10
    return bars, selected


def bar_stress(exe, c, bars, z, power):
    """A left relation, undoing all modular row scalings and permutations."""
    n = len(c.x)
    order = gp.ordering(n, ((i, j) for i, j, _, _ in bars))
    key = [tuple(sorted((order[i], order[j]))) for i, j, _, _ in bars]
    perm = sorted(range(len(bars)), key=key.__getitem__)
    rows = [[] for _ in range(3*n)]
    factors = []
    for k, b in enumerate(perm):
        i, j, g, d = bars[b]
        ph = prod(pow(t, a, gp.P) for t, a in zip(z, g)) % gp.P
        scale = pow(k+2, power, gp.P)
        factors.append(scale)
        for a, value in enumerate(d):
            v = value*scale % gp.P
            if v:
                rows[3*i+a].append((k, -v % gp.P))
                rows[3*j+a].append((k, v*ph % gp.P))
    rk, w = gp.solve(exe, len(bars), rows)
    result = [0]*len(bars)
    for k, b in enumerate(perm):
        result[b] = w[k]*factors[k] % gp.P
    return rk, result


def nonzero_loads(exe, c, pairs, std):
    """An exact lower bound on all six separate load cases and dilation."""
    bars = gp.stars_bars(c, pairs)[1]
    rk, w = bar_stress(exe, c, bars, (1, 1, 1), 1)
    assert rk == std
    cols = [[v*v for v in d]+[d[j]*d[(j+1) % 3] for j in range(3)]
            for _, _, _, d in bars]
    loads = [sum(a*b for a, b in zip(w, col)) % gp.P for col in zip(*cols)]
    loads.append(sum(loads[:3]) % gp.P)
    assert all(loads)
    return loads


def local_check(exe, routes, limit, image=False):
    c, pairs, H = assemble(routes, limit, image)
    ids = {i: j for j, i in enumerate(sorted(TRIANGLE))}
    small, crossing = [], []
    for _, i, j, g in pairs:
        u, v = H[i]+1, H[j]+1
        if u in ids and v in ids:
            assert g == gp.ZERO
            small.append((ids[u], ids[v], g, c.x[i], gp.ZERO,
                          gp.sub(c.x[j], c.x[i]), i, j))
        if (u, v) in REMOVE:
            continue
        if {u, v} & (JOINT | ARMS) and not {u, v} <= JOINT:
            assert g == gp.ZERO
            crossing.append((u, v))
    assert len(small) == 12
    rank, _ = gp.stress(exe, small, len(ids))
    assert rank == 6*(len(ids)-1)
    assert len(crossing) == 7 and not ARMS & JOINT and len(ARMS) == 5
    assert 6*(1+len(ARMS))-5*len(crossing) == 1
    # The common graph has a compact mode, so projections have at most
    # dimension 9. Nine independent attainable projections give equality.
    bars, T = changed_rows(c, pairs, H)
    trials = []
    for k, z in enumerate(SAMPLES, 1):
        r, w = bar_stress(exe, c, bars, z, k)
        assert r == 3*len(H)
        trials.append([(pos, w[i]) for pos, i in enumerate(T) if w[i]])
    r, _ = gp.solve(exe, len(T), trials)
    assert r == len(T)-1 == 9
    return dict(triangle=rank, crossing=sorted(crossing), lost=len(T), projected=r)


def run_pair(exe, image=False):
    [(title, p, limit, affine)] = list(parse())
    n = exchanged(p)
    assert affine and limit == 3332402
    actual = lambda E: {(i+1, j+1) for i, j in E}
    assert actual(as_pairs(p)-as_pairs(n)) == REMOVE
    assert actual(as_pairs(n)-as_pairs(p)) == ADD
    report = certify(exe, p, limit, affine, image)
    assert report['support'] == report['edges']
    assert report['spanning_atoms'] == report['active']
    cov = cover_bound(p, limit, image)
    assert cov == cover_bound(n, limit, image)
    loc = local_check(exe, p, limit, image)
    info = {}
    for ext in (False, True):
        for routes, hard in ((p, True), (n, False)):
            name = ('plus' if hard else 'minus') + ('_extended' if ext else '')
            info[name] = response(exe, routes, limit, image, ext, hard)
    c, pairs, _ = assemble(n, limit, image)
    vals = nonzero_loads(exe, c, pairs, info['minus']['rank0'])
    a = gp.antipas(image)
    moved = {(i+1, j+1): d for d, i, j, _ in gp.contacts(a, limit)
             if (i+1, j+1) in REMOVE | ADD}
    assert len(moved) == 4 and max(moved.values()) <= 2750000**2
    return dict(core=report, coverage=cov, junction=loc, response=info,
                loads=vals, swap_sq=[[i, j, moved[i, j]] for i, j in sorted(moved)])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('solver', type=Path)
    a = parser.parse_args()
    for image in (False, True):
        print(json.dumps(run_pair(a.solver, image), ensure_ascii=False))


if __name__ == '__main__':
    main()
