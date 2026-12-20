"""Finite integer checks for GESE_VALENCE_POSITIVE_IID.md.

The fixed common geometry is read from the archived table. No optimizer is
used in verification. All identifiers in the certificate are 1-based.
"""
import argparse
import json
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path
if __package__:
    from . import gese_valence_positive as vp
else:
    import gese_valence_positive as vp

gp = vp.gp
DATA = Path(__file__).with_suffix('.json')
UNIT = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
NEIGHBORS = UNIT+tuple(gp.times(-1, g) for g in UNIT)
A_IDS = {68, 154, 1640, 2400}
B_IDS = vp.JOINT


def norm(g):
    return sum(map(abs, g))


def shifts(config):
    assert all(len(v) == 3 and all(type(k) is int for k in v) for v in config)
    return list(map(tuple, config))


def flow_at_least(n, arcs, s, sink, target):
    """Exact augmenting paths. Only two to six unit augmentations are needed."""
    out = [defaultdict(int) for _ in range(n)]
    for i, j, x in arcs:
        assert 0 <= i < n and 0 <= j < n and type(x) is int and x >= 0
        out[i][j] += x
    assert s != sink
    for k in range(target):
        parent = {s: s}
        q = [s]
        for i in q:
            for j, x in out[i].items():
                if x and j not in parent:
                    q.append(j)
                    parent[j] = i
            if sink in parent:
                break
        if sink not in parent:
            return k
        v = sink
        while v != s:
            u = parent[v]
            out[u][v] -= 1
            out[v][u] += 1
            v = u
    return target


def partition(exe, p, limit, image):
    """Recover the 743 balanced components and their translated supports."""
    c, edges, ids = vp.assemble(vp.exchanged(p), limit, image)
    cert = gp.certify(exe, c, edges)
    assert not cert.pinned and cert.twist == 7023
    V = [set(ids[i]+1 for i in block) for block in cert.blocks]
    k = {i: j for j, group in enumerate(V) for i in group}
    off = {ids[i]+1: g for i, g in cert.lift.items()}
    cross = []
    for _, i, j, g in edges:
        x, y = ids[i]+1, ids[j]+1
        u, v = k[x], k[y]
        h = gp.add(g, gp.sub(off[x], off[y]))
        if u != v or any(h):
            cross.append((x, y, u, v, h))
    assert len(V) == 743 and len(cross) == 891
    assert V[k[68]] == A_IDS and V[k[73]] == B_IDS
    assert all(V[k[i]] == {i} for i in vp.ARMS)
    assert all(off[i] == gp.ZERO for i in A_IDS | B_IDS | vp.ARMS)
    # Check that the seven hinges to be integrated out have the stated endpoints.
    bypass = {k[73]} | {k[i] for i in vp.ARMS}
    outer = {(73, 760), (293, 1073), (304, 1700), (438, 2850),
             (760, 2850), (874, 1073), (874, 1700)}
    assert {(x, y) for x, y, i, j, g in cross if i in bypass or j in bypass} == outer
    assert max(Counter(t for x, y, i, j, g in cross for t in (i, j)).values()) == 9
    keep = [i for i in range(len(V)) if i not in bypass]
    idx = {v: i for i, v in enumerate(keep)}
    main = [(x, y, idx[i], idx[j], g) for x, y, i, j, g in cross if i in idx and j in idx]
    assert len(main) == 884 and len(idx) == 737
    return main, idx[k[68]], [(idx[k[i]], off[i]) for i in (68, 438, 304)]


def extension(exe, p, limit, image):
    """All added hinges are solvable with arbitrary core-star data."""
    _, _, H = vp.assemble(p, limit, image)
    a, r, _ = vp.assemble(p, limit, image, True)
    extra = set(range(len(a.x)))-set(H)
    q = [(d, i, j, g) for d, i, j, g in r if i in extra or j in extra]
    group = list(gp.connected(extra, [(i, j, g) for _, i, j, g in q
                                      if i in extra and j in extra]))
    assert all(not g for v, a0, g in group)
    largest = max(len(v) for v, a0, g in group)
    assert (len(q), len(group), largest) == (1631, 368, 227)
    off = {i: h for _, a0, _ in group for i, h in a0.items()}
    J = {i: k for k, i in enumerate(sorted(extra))}
    n = len(J)
    S = []
    for d, i, j, g in q:
        h = off[i] if i in extra else gp.sub(off[j], g)
        t = gp.add(h, g)
        if j in extra:
            assert t == off[j]
        x = gp.add(a.x[i], gp.lift(a.box, h))
        y = gp.add(a.x[j], gp.lift(a.box, t))
        delta = gp.sub(y, x)
        assert gp.dot(delta, delta) == d
        S.append((J.get(i, n), J.get(j, n), gp.ZERO, x, gp.ZERO, delta, i, j))
    rows = [[(i, v) for i, v in row if i < 6*n] for row in gp.hinge_rows(S)]
    rank, _ = gp.solve(exe, 6*n, rows)
    cert = gp.certify(exe, a, r)
    assert cert.pinned == set(H)
    assert (len(cert.blocks), cert.cross) == (1623, 1346)
    assert rank == 6*(n-len(cert.blocks))+5*cert.cross == 7966
    return [len(group), largest, rank]


def deterministic_tolls(tolls):
    """Leave at least one fifth per occupied cell in the soft arrangement."""
    # An absent ordinary neighbor costs nothing to the occupied set.
    # Charge only from visited inactive neighbors, each incident to <=3 marks.
    fee = Fraction(3, 5)
    assert 2-3*fee >= Fraction(1, 5)
    residual = [tolls[b]-5+fee*(6-b) for b in range(7)]
    assert min(residual) >= Fraction(1, 5)
    return list(map(str, residual))


def outgoing(main, root, ports):
    data = json.loads(DATA.read_text())
    X = shifts(data['shifts'])
    costs = {(i, j): v for i, j, v in data['out']}
    assert len(X) == 737 and len(costs) == len(main)
    assert all(gp.add(X[i], off) == gp.ZERO for i, off in ports)
    load = Counter()
    inside, outside = [], []
    for a, b, i, j, g in main:
        h = gp.add(g, gp.sub(X[i], X[j]))
        w = costs[a, b]
        assert 0 <= w <= 5 and type(w) is int and i != j
        for u, v, p, t in ((i, j, h, w), (j, i, gp.times(-1, h), 5-w)):
            load[u] += t
            if any(p):
                assert p in NEIGHBORS
                outside.append((u, p, t))
            else:
                inside.append((u, v, t))
    assert all(load[i] == (4 if i == root else 6) for i in range(len(X)))
    assert len(outside) == 70
    return len(X), inside, outside


def cell_tolls(n, root, inside, outside):
    """A two-unit cut at every vertex, with stronger bounds at the switch."""
    sink = n
    arcs = inside+[(root, sink, 2)]
    for i in range(n):
        assert flow_at_least(n+1, arcs, i, sink, 2) == 2
    result = []
    for b in range(7):
        z = []
        for D in combinations(NEIGHBORS, b):
            a = arcs+[(i, sink, t) for i, g, t in outside if g in D]
            z.append(flow_at_least(n+1, a, root, sink, 6))
        result.append(min(z))
    assert result == [2, 4, 5, 5, 5, 6, 6]
    return result


def animals(tolls):
    p, q, t = Fraction(7, 2500), Fraction(7, 25), Fraction(108, 25)
    ratios = [(1-p+p*t**(7-v))/(t**2*q*(1-q)**b) for b, v in enumerate(tolls[:6])]
    assert max(ratios) < Fraction(999, 1000)
    return [str(a) for a in ratios]


def upper(exe, p, limit, image):
    pos = vp.certify(exe, p, limit, True, image)
    assert pos['support'] == pos['edges'] == 1422 and pos['rank'] == 7026
    c, edges, ids = vp.assemble(p, limit, image)
    X = shifts(json.loads(DATA.read_text())['core'])
    assert len(X) == len(ids) == 1171
    assert all(X[ids.index(i-1)] == gp.ZERO for i in vp.TRIANGLE)
    table = [(i, j, gp.add(g, gp.sub(X[i], X[j]))) for _, i, j, g in edges]
    cost = sum(norm(g) for _, _, g in table)
    big = max(norm(g) for _, _, g in table)
    assert (cost, big) == (34, 2)
    side = 5*(cost+big)+1
    # A chain between adjacent anchors need never leave the 3-by-3-by-3 box.
    adj = defaultdict(list)
    for i, j, h in table:
        adj[i].append((j, h))
        adj[j].append((i, gp.times(-1, h)))
    a = ids.index(67)
    visited = {(a, gp.ZERO): 0}
    q = list(visited)
    for i, h in q:
        for j, g in adj[i]:
            k = gp.add(h, g)
            if max(map(abs, k)) <= 1 and (j, k) not in visited:
                visited[j, k] = 1+visited[i, h]
                q.append((j, k))
    dist = [visited[a, h] for h in UNIT]
    step = 2*side+3
    # Each block bad probability <= step^3 * (1-p).
    assert step == 365 and 7*step**3*29 < 10**10
    return dict(total_gain=cost, largest_gain=big, witness=side, anchor_paths=dist, step=step)


def run(exe, image=False):
    [(_, p, limit, _)] = list(vp.parse())
    main, root, ports = partition(exe, p, limit, image)
    n, inside, outside = outgoing(main, root, ports)
    tolls = cell_tolls(n, root, inside, outside)
    ratios = animals(tolls)
    soft = deterministic_tolls(tolls)
    extra = extension(exe, p, limit, image)
    high = upper(exe, p, limit, image)
    return dict(variant='image' if image else 'header', vertices=n, hinges=len(main),
                port_indices=[i for i, g in ports], tolls=tolls, ratios=ratios, high=high, extra=extra, soft=soft)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('solver', type=Path)
    a = parser.parse_args()
    for im in (False, True):
        print(json.dumps(run(a.solver, im)))
