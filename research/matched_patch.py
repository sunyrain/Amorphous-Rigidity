"""Finite full-lift tests for the matched 20% Ge pair.

Each chain is reduced independently with its spatial hinge axes. Supports
are actual triples of cell indices. There are no periodic test velocities.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product

if __package__:
    from . import matched_radius as mr, threed_mix as t
else:
    import matched_radius as mr, threed_mix as t

m, pg, c = t.m, t.pg, t.c
lr = m.lr
Q, P = "000000", "000100"
MOVED = frozenset(map(int, pg.database(pg.MATCH)["changes"][P]))


@lru_cache(None)
def data(code, source="center"):
    assert code in (Q, P) and source in ("center", "rounded")
    coords = mr.center(code)[0] if source == "center" else pg.coordinates(code, pg.MATCH)
    ge, bonds = c.atom_graph(*pg.getrules(code))
    adj = c.adjacency(ge, bonds)
    return coords, ge, adj, tuple(tuple(x) for x in lr.chains(ge, adj))


def chain_ends(seq):
    u, a = m.body(seq[0][0])
    v, b = m.body(seq[-1][0])
    g = c.add(seq[-1][1], t.minus(a, b))
    return u, v, g, a, b


def axis_block(seq, coords, prime):
    """f*t + (h+f cross X)*omega at a body's reference point X."""
    pts = [lr.point(coords, q) for q in seq]
    rows = []
    for x, y in zip(pts, pts[1:]):
        d = t.minus(y, x)
        rows.append(dict(enumerate(m.cross(x, d)+d)))
    piv, extra = m.echelon(rows, 6, prime)
    assert not extra and len(piv) == min(6, len(seq)-1)
    u, v, g, a, b = chain_ends(seq)
    A = lr.point(coords, (u, c.neg(a)))
    B = lr.point(coords, (v, t.minus(seq[-1][1], b)))
    result = []
    for j in range(6):
        if j in piv:
            continue
        w = m.backsolve(piv, 6, free=j, p=prime)
        assert all(sum(x*w[k] for k, x in r.items()) % prime == 0 for r in rows)
        f, h = tuple(w[:3]), tuple(w[3:])
        z = {}
        for s, X, shift in ((-1, A, 0), (1, B, 6)):
            r = f+c.add(h, m.cross(f, X))
            z.update({k+shift: s*x % prime for k, x in enumerate(r) if x % prime})
        result.append(z)
    assert len(result) == max(0, 7-len(seq))
    return result


def local_check(code, source="center", prime=t.P):
    coords, ge, adj, seqs = data(code, source)
    all_stars = []
    assert len(m.CORE) == 39 and len({m.PORTS[i] for i in m.CORE}) == 30
    for i in sorted(ge):
        star = [(i, c.ZERO)]+adj[i]
        assert len(lr.lift_rank(coords, list(combinations(star, 2)), prime)) == 9
        if i in m.CORE:
            h = m.CORE[i]
            all_stars.extend(combinations([(j, c.add(h, k)) for j, k in star], 2))
    for i in range(64, 76):
        j = m.PORTS[i]
        common = sorted(set(adj[i]) & set(adj[j]))
        assert len(common) == 2
        pts = [(i, c.ZERO), (j, c.ZERO)]+common
        assert len(lr.lift_rank(coords, list(combinations(pts, 2)), prime)) == 6
    inside = Counter()
    external = []
    for seq in seqs:
        u, v, g, a, b = chain_ends(seq)
        block = axis_block(seq, coords, prime)
        if not block:
            continue
        if u != v or g != c.ZERO:
            external.append((u, v, g, block))
            continue
        i, j = seq[0][0], seq[-1][0]
        if u != 0:
            assert len(seq) == 3 and m.PORTS[i] == m.PORTS[j]
            continue
        if m.PORTS[i] != m.PORTS[j]:
            inside[len(seq)-2] += 1
        lifted = [(k, c.add(a, h)) for k, h in seq]
        all_stars.extend(zip(lifted, lifted[2:]))
        all_stars.extend(zip(lifted[1:-1], lifted[2:-1]))
    assert inside == ({1: 45} if code == Q else {1: 43, 4: 2})
    nodes = {x for edge in all_stars for x in edge}
    rk = len(lr.lift_rank(coords, all_stars, prime))
    assert rk == 3*len(nodes)-6
    return (len(nodes), rk, len(external), sum(len(r) for u, v, g, r in external)), external


def hard_set():
    result = set()
    for i in m.BODIES - {7, 50}:
        x, y, z = range(5), range(7), range(1, 6)
        if i == 0:
            x, y, z = range(6), range(8), range(6)
        if i in (3, 8, 9, 13, 28, 37, 42, 56, 60):
            y = range(8)
        if i in (6, 15, 24, 32, 33, 47):
            x, y = range(6), range(8)
        if i == 23:
            y = range(1, 8)
        if i == 57:
            x = range(-1, 4)
        if i == 58:
            x, y = range(-1, 5), range(8)
        for q in product(x, y, z):
            if (i == 47 and q[:2] == (0, 7)) or (i == 58 and q[:2] == (-1, 7)):
                continue
            if q[:2] == (4, 6) and i in (31, 35, 46, 54):
                continue
            if q[:2] == (4, 7) and i in (3, 8, 9, 13, 23, 28, 37, 42, 56, 58, 60):
                continue
            if q[:2] == (5, 7) and i in (0, 6, 15, 24, 32, 33, 47):
                continue
            if q == (4, 0, 5) and i in (8, 9, 13, 28, 42):
                continue
            if q == (5, 0, 5) and i in (0, 6, 15, 24, 32, 33):
                continue
            result.add((q, i))
    assert len(result) == 6436 and all((q, 0) in result for q in product((0, 1), repeat=3))
    return result


def patch_rank(code, source="center", prime=t.P):
    dims, links = local_check(code, source, prime)
    U = t.soft_set() if code == Q else hard_set()
    n, rows = t.assemble_patch(U, links, code == Q)
    return dims, (n, len(rows), t.sparse_rank(n, rows, prime))


def mixed_cores(source="center", prime=t.P):
    """Each S has two exchangeable internal bridges with distinct origins."""
    seqs = {code: data(code, source)[3] for code in (Q, P)}
    endpoints = ((22, 45), (30, 55))
    owners = ({151, 152, 153, 154, 242}, {286, 300, 301, 302, 303})
    assert MOVED == owners[0] | owners[1]
    records = []
    for choice in product((Q, P), repeat=2):
        side, p = data(Q, source)[0]
        points = list(p)
        arms = list(data(Q, source)[2])
        for k, mode in enumerate(choice):
            other, _, adj, _ = data(mode, source)
            for i in owners[k]:
                points[i] = other[1][i]
            for i in endpoints[k]:
                arms[i] = adj[i]
        patch = []
        for i, h in m.CORE.items():
            star = [(i, h)]+[(j, c.add(h, g)) for j, g in arms[i]]
            patch.extend(combinations(star, 2))
        for code in (Q, P):
            for seq in seqs[code]:
                pair = seq[0][0], seq[-1][0]
                mode = choice[endpoints.index(pair)] if pair in endpoints else Q
                if code != mode or len(seq) > 6:
                    continue
                u, v, g, a, b = chain_ends(seq)
                if u != 0 or v != 0 or g != c.ZERO:
                    continue
                path = [(k, c.add(a, h)) for k, h in seq]
                patch.extend(zip(path, path[2:]))
                patch.extend(zip(path[1:-1], path[2:-1]))
        nodes = {x for edge in patch for x in edge}
        rk = len(lr.lift_rank((side, points), patch, prime))
        assert rk == 3*len(nodes)-6
        records.append((len(nodes), rk))
    return tuple(records)


def changed_bodies():
    """Relative addresses of the exchanged bridges, from each slot event."""
    result = {}
    for code in (P, Q):
        cells = set()
        for seq in data(code)[3]:
            if not any(i in MOVED for i, h in seq):
                continue
            u, v, g, a, b = chain_ends(seq)
            assert all(i in MOVED and h == c.ZERO for i, h in seq[1:-1])
            cells.add((c.neg(a), u))
            cells.add((t.minus(g, a), v))
        assert cells == {((0, 1, 0), 0), ((1, 0, -1), 0)} | {
            (c.ZERO, i) for i in (6, 32, 56)}
        result[code] = cells
    return result[Q]


def soft_inputs():
    """The RHS stencil D, and a conservative h-plateau for a site in state P."""
    U = t.soft_set()
    D = t.initial_inputs(U)
    for u, v, g, block in local_check(Q)[1]:
        a = tuple(1+max(-x, 0) for x in g)
        b = c.add(a, g)
        assert (a, u) in U or (b, v) in U
        assert a in D and b in D
    H = set()
    for z, u in changed_bodies():
        H.add(z)
        for q, i in U:
            if i == u:
                H.update(c.add(t.minus(z, q), d) for d in D)
    return D, H


def atomic_inputs(code):
    """Atom slots read by the indicated test. The soft side includes endpoints
    outside U, which are held at zero velocity in the row certificate.
    """
    _, ge, adj, seqs = data(code)
    U = t.soft_set() if code == Q else hard_set()
    atoms = set()
    for i in ge:
        u, a = m.body(i)
        for q, j in U:
            if j == u:
                z = c.add(q, a)
                atoms.add((z, i))
                atoms.update((c.add(z, h), k) for k, h in adj[i])
    for seq in seqs:
        if len(seq) > 6:
            continue
        u, v, g, a, b = chain_ends(seq)
        starts = {z for z, i in U if i == u}
        ends = {t.minus(z, g) for z, j in U if j == v}
        for z in (starts | ends if code == Q else starts & ends):
            atoms.add((z, u))
            atoms.add((c.add(z, g), v))
            atoms.update((c.add(c.add(z, a), h), k) for k, h in seq)
    return atoms


def bounds(stencil):
    return tuple((min(x), max(x)) for x in zip(*stencil))


def read_sets():
    D, H = soft_inputs()
    QA = atomic_inputs(Q)
    PA = atomic_inputs(P)
    K = {z for z, i in PA if i in MOVED}
    return {name: (len(S), bounds(S)) for name, S in (
        ("D", D), ("H", H), ("K", K),
        ("Q", {z for z, i in QA}), ("P", {z for z, i in PA}))}
