"""Exact finite certificates for varying Ge content in the 3D cable model.

Usage from the project root: python3 -B research/composition_path.py
Only the final table of illustrations uses a simulated percolation threshold.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
import json

if __package__:
    from . import threed_mix as t
else:
    import threed_mix as t

m, c, pg = t.m, t.c, t.pg
R = (20, 34, 42, 50, 92, 110, 116, 125)
W, M = 8, 7                  # cells per small block and blocks per large block
V = W**3
J = M**3
ZERO = c.ZERO
NMR = F(347, 1000)
SAMPLES = (1, 2, 3, 6)
ARCHITECTURES = ("broad", "nmr")
BLOCKS = frozenset(product(range(M), repeat=3))
AXES = tuple(tuple(int(j == k) for j in range(3)) for k in range(3))


def times(n, x):
    return tuple(n*a for a in x)


RAILS = tuple(tuple(times(i, e) for i in range(1, M)) for e in AXES)
TUBES = frozenset(sum(RAILS, ()))
FRAME = TUBES | {ZERO}
CHAMBER_CANDIDATES = tuple(sorted(a for a in BLOCKS
                            if max(a) <= 5 and sum(x >= 2 for x in a) >= 2))
CHAMBER = frozenset(CHAMBER_CANDIDATES[:96])
FIXED = frozenset(CHAMBER_CANDIDATES[:6]) | {ZERO}


@lru_cache(None)
def templates():
    data = json.loads((c.DATA/"composition_reservoir.json").read_text())
    side, p = pg.coordinates(t.BASE)
    assert data["side"] == side and data["units"] == "1e-6 angstrom"
    assert data["interior_only"] is True
    assert set(R) == {k for k, row in enumerate(c.SPEC["edges"])
                      if row[-1] >= 5} - {j for q in c.SPEC["paired"] for j in q[:2]}
    result = {}
    for k in R:
        seq = m.CHAINS[k]
        assert not (set(seq) & set(m.OWNS))
        modes = [tuple(p[i] for i in seq[1:-1])]
        for name in ("short", "long"):
            xyz = tuple(map(tuple, data[name][str(k)]))
            assert all(len(v) == 3 and all(type(a) is int for a in v) for v in xyz)
            modes.append(xyz)
        result[k] = tuple(modes)
    return result


def chain_points(k, mode):
    side, p = pg.coordinates(t.BASE)
    _, _, x, y, z, a, b, ell = c.SPEC["edges"][k]
    seq = m.CHAINS[k]
    assert len(seq) == ell
    start, end = seq[0], seq[-1]
    return (p[a], p[start], *templates()[k][mode], p[end],
            c.add(p[b], times(side, (x, y, z))))


def chain_rank(points, prime):
    """All Se--Se bonds and opposite bars at Se, fixed two points at each end."""
    ell = len(points) - 2
    assert ell >= 5
    pairs = [(i, i+1) for i in range(1, ell)] + [(i, i+2) for i in range(ell)]
    rows = []
    for i, j in pairs:
        d = t.minus(points[j], points[i])
        rows.append({3*(s-2)+k: sign*f for s, sign in ((i, -1), (j, 1))
                     if 2 <= s < ell for k, f in enumerate(d)})
    n = 3*(ell-2)
    piv, rest = m.echelon(rows, n, prime)
    assert not rest and len(piv) == len(rows) == 2*ell-1
    assert n-len(piv) == ell-5
    return n, len(piv)


def reservoir_certificate(primes=(t.P,)):
    """Every chain can choose a separate mode at every actual 3D site."""
    side, base = pg.coordinates(t.BASE)
    inside = {z for k in R for z in m.CHAINS[k][1:-1]}
    fixed = set()
    bonds = m.bonds_by_pair(t.BASE)
    for code in (t.BASE, "111000", t.LONG):
        coords, ge, _, adj = m.atom_data(code)
        for i, pos in enumerate(coords[1]):
            if i not in inside:
                fixed.add((i, pos))
        for k in R:
            seq = m.CHAINS[k]
            assert all(coords[1][i] == base[i] for i in seq)
            _, _, x, y, z, a, b, ell = c.SPEC["edges"][k]
            chain = [a]+list(seq)+[b]
            for i, j in zip(chain, chain[1:]):
                g = ZERO if j != b else (x, y, z)
                assert (j, g) in adj[i]
                assert bonds[min(i, j), max(i, j)] == (g if i < j else c.neg(g))
            assert all(len(adj[i]) == 2 and i not in ge for i in seq)
    sites = []
    angles = []
    sizes = []
    for k in R:
        for mode, interior in enumerate(templates()[k]):
            points = chain_points(k, mode)
            for prime in primes:
                chain_rank(points, prime)
            sizes.append(len(interior)+2)
            for a, b, d in zip(points, points[1:], points[2:]):
                v, w = t.minus(a, b), t.minus(d, b)
                n = m.cross(v, w)
                angles.append(F(pg.dot(n, n), pg.dot(v, v)*pg.dot(w, w)))
            for r, pos in enumerate(interior):
                sites.append((k, mode, r, pos))
    assert min(angles) > F(1, 10)
    low, high, near = side**2, 0, side**2
    count = bonds_checked = 0

    def check(dd, g, edge):
        nonlocal low, high, near, count, bonds_checked
        count += 1
        if edge:
            assert g == ZERO
            bonds_checked += 1
            low, high = min(low, dd), max(high, dd)
        else:
            near = min(near, dd)

    for k, q, r, x in sites:
        nodes = m.CHAINS[k]
        first = r == 0
        last = r == len(templates()[k][q])-1
        for i, y in fixed:
            edge = (first and i == nodes[0]) or (last and i == nodes[-1])
            check(*pg.nearest(x, y, side), edge)
    for (k, q, r, x), (l, u, s, y) in combinations(sites, 2):
        dd, g = pg.nearest(x, y, side)
        if k == l and q != u and g == ZERO:
            continue  # two different states of the same chain in the same cell
        edge = k == l and q == u and abs(r-s) == 1
        check(dd, g, edge)
    # For x against itself nonzero translations are at least side away.
    # For every other pair all non-nearest images are at least side/2 away.
    assert bonds_checked == sum(ell-1 for ell in sizes)
    assert side > 20*pg.U and 2_300_000**2 <= low <= high <= 2_430_000**2
    assert near > 2_890_000**2
    return count, bonds_checked, low, high, near


@lru_cache(None)
def choices():
    """One lexicographically specified chain menu for every integer increment."""
    items = {}
    for mode in product(range(3), repeat=len(R)):
        extra = sum(len(templates()[k][a])-len(templates()[k][0]) for k, a in zip(R, mode))
        items.setdefault(extra, mode)
    assert set(items) == set(range(-14, 35))
    return items


def star_ranks(prime=t.P):
    result = {}
    for w, digit in product(m.W[:3], (1, 2)):
        code = m.single(w, digit)
        rows = []
        ends = []
        for link in m.links(code):
            u, v, g, a, b, path = link
            if v != w:
                continue
            assert len(path) == 3 and u in m.BODIES
            ends.append(path[0][0])
            for row in m.link_rows(code, link, -g[0], 0):
                rows.append({i: x for (node, i), x in row.items() if node == (0, w)})
        assert len(set(ends)) == 2 and len(rows) == 8
        piv, rest = m.echelon(rows, 6, prime)
        assert len(piv) == 6 and not rest
        result[w, digit] = len(piv)
    return result


def support_certificate():
    """Verify the H gap, the good-patch path and all chamber rank footprints."""
    H = t.low_free(t.LONG, t.soft_set())
    K = t.high_stencil(t.LONG)
    assert len(H) == 234 and len(K) == 221
    assert all(max(u)-min(u) <= 6 for u in zip(*H))
    assert [(min(u), max(u)) for u in zip(*K)] == [(0, 5), (0, 7), (1, 5)]
    U = t.rigid_set(t.LONG)
    centers = set(product(range(3), (0,), range(-1, 3)))
    for q, k in product(centers, K):
        assert all(0 <= x < W for x in c.add(q, k))
    interior = set(product(range(1, 6), range(1, 7), range(7)))
    body_locations = {u: set() for u in m.BODIES}
    for q in centers:
        for a, v in U:
            if v in body_locations:
                body_locations[v].add(c.add(q, a))
    assert set.intersection(*body_locations.values()) == interior
    assert all((q, 0) in U for q in product(range(2), repeat=3))
    anchor = (1, 0, 1)
    assert anchor in centers
    for e in AXES:
        cells = {times(j, e) for j in range(M+1)}
        for j, k in product(range(W*M+1), K):
            y = c.add(c.add(anchor, times(j, e)), k)
            assert tuple(x//W for x in y) in cells
    # Neighbouring blocks in the graph induced by H can differ by at most 1.
    # Every diagonal frame pair within this distance shares a present node.
    close = tuple(product(range(-1, 2), repeat=3))

    def frame(x):
        return sum(j % M == 0 for j in x) >= 2

    for a, d in product(FRAME, close):
        b = c.add(a, d)
        if not frame(b) or sum(map(abs, d)) <= 1:
            continue
        assert any(all(v % M == 0 for v in x)
                   and sum(abs(v-w) for v, w in zip(x, a)) == 1
                   and sum(abs(v-w) for v, w in zip(x, b)) == 1
                   for x in product(*zip(a, b)))
    for a, d in product(CHAMBER, close):
        b = c.add(a, d)
        assert not frame(b)
        if b not in BLOCKS:
            assert tuple(x % M for x in b) not in CHAMBER
    return len(H), len(K), len(interior), 3*len(interior)-6


def unit_count(path):
    assert path in ARCHITECTURES
    return 56 if path == "broad" else 26


def reservoir_pattern(path, active):
    """Se increments in the lexicographic order of the 8^3 sites of a block."""
    if path == "broad":
        return (-14 if active else 34,)*V
    assert path == "nmr"
    if active:
        return (-13,)*76 + (-12,)*(V-76)
    return (23,)*156 + (22,)*(V-156)


def grouping(path, stages):
    """One group per independent chemical label, of identical stoichiometric cost.

    For each label return the Ge blocks and all reservoir blocks it controls.
    Other blocks are given their fixed state by the caller.
    """
    assert len(stages) == 3 and all(s in SAMPLES for s in stages)
    count = unit_count(path)
    groups = []
    for line, s in zip(RAILS, stages):
        d = 6//s
        groups.extend([list(line[i:i+d]) for i in range(0, 6, d)])
    assert len(groups) <= count
    groups.extend([] for _ in range(count-len(groups)))
    selected = sorted(CHAMBER-FIXED)
    selected.extend(sorted(BLOCKS-FRAME-CHAMBER)[:6*count-len(TUBES)-len(selected)])
    slots = iter(selected)
    for g in groups:
        g.extend(next(slots) for _ in range(6-len(g)))
    assert not list(slots)
    ge_sites = frozenset(sum(groups, []))
    assert len(ge_sites) == 6*count
    assert ge_sites & FIXED == set() and CHAMBER <= ge_sites | FIXED
    if path == "broad":
        a = [(frozenset(g), frozenset(g)) for g in groups]
    else:
        other = iter(sorted(BLOCKS-ge_sites))
        a = [(frozenset(g), frozenset(g) | frozenset(next(other) for _ in range(7)))
             for g in groups]
    assert len(set.union(set(), *(set(h) for g, h in a))) == sum(len(h) for g, h in a)
    return a


def block_states(path, stages, labels, compensate=False):
    """Returns (digit 0/1/2 repeated at 117,252,366, reservoir flag) per block."""
    g = grouping(path, stages)
    assert len(labels) == len(g)
    ge, short = set(FIXED), set(FIXED if path == "broad" else ())
    for flag, (a, b) in zip(labels, g):
        if flag:
            ge.update(a)
            short.update(b)
    connected = FRAME | (CHAMBER if compensate else set())
    return {b: (0 if b not in ge else (2 if b in connected else 1), b in short)
            for b in BLOCKS}


def gate_law(path, stages):
    assert len(CHAMBER) == 96 and len(FIXED) == 7
    g = grouping(path, stages)
    hits = [[i for i, (ge, se) in enumerate(g) if set(line) & ge] for line in RAILS]
    assert tuple(map(len, hits)) == stages
    assert len(set(sum(hits, []))) == sum(stages)
    assert all(len(a) == 6 and len(b) == (6 if path == "broad" else 13)
               for a, b in g)
    assert set(TUBES) <= set.union(set(), *(set(a) for a, b in g))
    for active in (False, True):
        delta = reservoir_pattern(path, active)
        assert len(delta) == V and all(r in choices() for r in delta)
    return hits


def law(path, p):
    """Order: edited fraction, extra Se per microcell, Ge, atoms, x, NMR, ES, b*, f."""
    k = unit_count(path)
    u = (7+6*k*p)*F(1, J)
    v = u if path == "broad" else 13*k*p*F(1, J)
    ds0, ds1 = (F(sum(reservoir_pattern(path, z)), V) for z in (False, True))
    extra = ds0+(ds1-ds0)*v
    ge = 76+3*u
    n = 380+extra
    x = ge/n
    qnmr = (n-5*ge+105+6*u)/(n-ge)
    phi = 24/(n-ge)
    b = (6+108*p)*F(1, J)
    f = (30+extra-9*u-b)/n
    return u, extra, ge, n, x, qnmr, phi, b, f


def control(path, p, extra):
    """Same Ge labels and rank calibration, independently chosen passive Se excess."""
    u, _, g, _, _, _, _, b, _ = law(path, p)
    assert -14 <= extra <= 34
    n = F(380)+extra
    return g/n, (n-3*g-47)/(n-g), 24/(n-g), (30+extra-9*u-b)/n


def invert_control(path, x, phi):
    """Recover the two marginals under the specified model, not the segment count."""
    n = 24/((1-x)*phi)
    u = (x*n-76)/3
    p = (J*u-7)/(6*unit_count(path))
    return p, n-380


def fixed_count_scan(path):
    """At exactly one of 388 or 384 atoms per microcell only Ge/Se labels switch."""
    d = 8 if path == "broad" else 4
    k = unit_count(path)
    p = (J*F(d, 15)-7)/(6*k)
    assert F(1, 2) < p and p**3 < F(1, 5)
    x, q, phi, _ = control(path, p, d)
    assert x == F(1, 5) and invert_control(path, x, phi) == (p, d)
    return 380+d, p, control(path, 0, d)[0], control(path, 1, d)[0], q, phi


def solve_x(path, x=F(1, 5)):
    """Inverse of the strictly increasing Ge fraction."""
    lo = law(path, F(0))
    hi = law(path, F(1))
    return (x*lo[3]-lo[2])/(hi[2]-lo[2]-x*(hi[3]-lo[3]))


def histogram(path, p):
    """Expected counts of complete Se chains per original cell."""
    u = law(path, p)[0]
    v = u if path == "broad" else 13*unit_count(path)*p*F(1, J)
    hist = {1: 105+6*u, 2: F(8), 3: F(14), 4: F(11), 5: 3*u, 6: 3*u, 7: 6*(1-u)}
    for flag, prob in ((False, 1-v), (True, v)):
        for r, count in Counter(reservoir_pattern(path, flag)).items():
            for k, mode in zip(R, choices()[r]):
                ell = len(templates()[k][mode])+2
                hist[ell] = hist.get(ell, 0)+prob*F(count, V)
    return hist


def threshold_gaps(path):
    """Rigorous lower bounds for x_c(s) - x_c(1), without an estimate of pc."""
    zero, one = law(path, 0), law(path, 1)
    d = 1-one[3]/zero[3]
    assert 0 < d < F(1, 8)
    safe = (67, 96, 129) if path == "broad" else (44, 63, 85)
    result = {}
    for s, j in zip((2, 3, 6), safe):
        # The gap is concave in pc, hence minimized at one of these endpoints.
        for arg in (F(1, 5), F(1, 2)):
            lo, hi = F(0), F(1)
            for _ in range(24):
                mid = (lo+hi)/2
                if mid**s <= arg:
                    lo = mid
                else:
                    hi = mid
            assert lo**s <= arg < hi**s
            assert law(path, lo)[4]-law(path, arg)[4] > F(j, 10_000)
        result[s] = F(j, 10_000)
    return result


def exact_checks(path):
    p0 = solve_x(path)
    assert F(1, 2) < p0 and p0**3 < F(1, 5)
    assert len(CHAMBER & FIXED) == 6 and len(CHAMBER-FIXED) == 90
    for p in (F(0), F(1, 2), p0, F(29, 50), F(1)):
        h = histogram(path, p)
        u, d, g, n, x, qnmr, phi, b, f = law(path, p)
        assert n > 0 and solve_x(path, x) == p
        assert sum(h.values()) == 2*g and sum(j*a for j, a in h.items()) == n-g
        assert sum(max(0, j-2)*a for j, a in h.items()) == qnmr*(n-g)
        assert phi*(n-g) == 24
        assert qnmr+F(47, 24)*phi == (1-3*x)/(1-x)
        internal = sum(max(0, j-5)*a for j, a in h.items())
        assert internal == 27+d-9*u and n*f == internal+3-b
        assert F(624, V*J)*(6+90*p) > b
        assert 366 <= n <= 414
        if p == p0:
            assert x == F(1, 5)
            if path == "nmr":
                assert qnmr == NMR
    return p0


def main():
    print("geometry & S--S bonds:", reservoir_certificate())
    print("H, K, all-body cells and rank gain:", support_certificate())
    print("added-star ranks:", star_ranks())
    for path in ARCHITECTURES:
        for s in product(SAMPLES, repeat=3):
            gate_law(path, s)
        p0 = exact_checks(path)
        print(path, "p at x=1/5:", p0, "exact law:", *law(path, p0))
        print("fixed count N, p at 20%, x_min/max, NMR, ES:", *fixed_count_scan(path))
        print("certified gap lower bounds (fraction):", threshold_gaps(path))
        print("p, x%, q_NMR%, phi%, f per atom")
        for p in (0, F(1, 2), p0, F(29, 50), 1):
            a = law(path, p)
            print(f"{float(p):.9f}", *(f"{float(z)*100:.7f}" for z in a[4:7]),
                  f"{float(a[-1]):.9f}")
        # This is a simulation estimate by Wang et al., not a certified value.
        pc_estimate = 0.24881182
        print("stages, lower x%, illustrative x%, upper x%")
        for s in SAMPLES:
            print(s, *(f"{100*law(path, y**(1/s))[4]:.7f}" for y in
                       (0.2, pc_estimate, 0.5)))


if __name__ == "__main__":
    main()
